#pragma once
#include <zlib.h>
#include <algorithm>
#include <memory>
#include <string>
#include <kseq++/kseq++.hpp>

#ifdef MIINT_STATIC_BUILD
#include "duckdb/common/file_system.hpp"
#include "stream_md5.hpp"
#endif

namespace miint {

// Per-thread error channel for the kseq++ read callbacks (`duckdb_seq_read`,
// `aspera_seq_read`). We deliberately avoid throwing from inside those
// callbacks: they're invoked deep inside kseq++'s template machinery, and
// throwing across that boundary risked a recursive-terminate abort observed in
// the field. Instead, on error the callback writes a human-readable message
// here and returns -1 (which kseq++ tolerates cleanly via its err() flag), and
// `SequenceReader::read_stream` checks this string after kseq++ returns and
// raises `duckdb::IOException` from a frame we control.
//
// Lifetime: thread_local, so concurrent reads on different threads don't
// stomp each other. `read_stream` clears it before each kseq call and consumes
// it afterward.
extern thread_local std::string g_seq_read_error;

// Whether the `avail` bytes at `p` start with the gzip magic (0x1f 0x8b), which
// opens every gzip member.
inline bool IsGzipMagic(const char *p, int avail) {
	return avail >= 2 && static_cast<unsigned char>(p[0]) == 0x1f && static_cast<unsigned char>(p[1]) == 0x8b;
}

// Shared zlib inflate helper used by both DuckDBSeqStream and AsperaSeqStream.
// ReadRawFn signature: int(void *dst, size_t len) — returns bytes read (>0), 0=EOF, <0=error.
// Returns: decompressed bytes written to dst, or -1 on error (decompression error, upstream
// read error, or — critically — EOF reached before Z_STREAM_END, which means the gzip
// stream was truncated).
//
// `stream_end` tracks whether the FINAL gzip member has ended. gzip is a concatenation of
// members (BGZF/block-gzip emits one member per ~64 KiB block, and tools like `cat a.gz b.gz`
// produce multi-member files), so a single Z_STREAM_END is a member boundary, not necessarily
// end-of-file: this helper resets and continues into the next member, matching zlib's gzread.
// Only once no further gzip member follows is `stream_end` set; subsequent calls then return 0
// cleanly rather than treating the trailing "no input, no output" state as truncation. Caller
// initializes to false.
template <typename ReadRawFn>
int InflateFromSource(z_stream &zs, char *compressed_buf, size_t buf_size, int &compressed_avail,
                      char *&compressed_next, bool &input_eof, bool &stream_end, ReadRawFn read_raw, void *dst,
                      unsigned int len) {
	if (stream_end) {
		return 0;
	}

	zs.avail_out = len;
	zs.next_out = reinterpret_cast<Bytef *>(dst);

	while (zs.avail_out > 0) {
		if (compressed_avail == 0 && !input_eof) {
			auto n = read_raw(compressed_buf, buf_size);
			if (n < 0) {
				// Upstream read failure — propagate. Do NOT set input_eof; a
				// retried call would otherwise look like a clean EOF and
				// silently truncate (the bug this whole helper now guards
				// against).
				return -1;
			}
			if (n == 0) {
				input_eof = true;
			} else {
				compressed_avail = static_cast<int>(n);
				compressed_next = compressed_buf;
			}
		}

		zs.avail_in = static_cast<uInt>(compressed_avail);
		zs.next_in = reinterpret_cast<Bytef *>(compressed_next);

		int ret = inflate(&zs, Z_NO_FLUSH);

		int consumed = compressed_avail - static_cast<int>(zs.avail_in);
		compressed_avail -= consumed;
		compressed_next += consumed;

		if (ret == Z_STREAM_END) {
			// Member boundary, not necessarily EOF. gzip is concatenated members and BGZF emits
			// one per block, so continue into the next member instead of stopping at the first
			// boundary (the bug that silently truncated bgzf .gz to its first ~64 KiB block when
			// read through this path). A new member starts with the gzip magic 0x1f 0x8b; anything
			// else (or no more input) is the true end -- and trailing non-gzip padding is tolerated,
			// not treated as corruption, matching zlib's gzread.
			// The 2 magic bytes can straddle a read (and a read may return fewer bytes than asked),
			// so keep compacting the leftover to the front and topping up until we have both bytes
			// or hit EOF.
			while (compressed_avail < 2 && !input_eof) {
				for (int k = 0; k < compressed_avail; k++) {
					compressed_buf[k] = compressed_next[k];
				}
				compressed_next = compressed_buf;
				auto n = read_raw(compressed_buf + compressed_avail, buf_size - static_cast<size_t>(compressed_avail));
				if (n < 0) {
					return -1;
				}
				if (n == 0) {
					input_eof = true;
				} else {
					compressed_avail += static_cast<int>(n);
				}
			}
			bool next_is_gzip_member = IsGzipMagic(compressed_next, compressed_avail);
			if (next_is_gzip_member) {
				if (inflateReset(&zs) != Z_OK) {
					return -1;
				}
				continue; // decode the next member into the same output buffer
			}
			stream_end = true;
			break;
		}
		if (ret != Z_OK) {
			return -1;
		}
		if (input_eof && compressed_avail == 0) {
			// EOF reached before the gzip trailer (CRC32 + ISIZE) signaled
			// Z_STREAM_END. Stream was truncated mid-block. Return -1 so the
			// caller throws — silent acceptance here is exactly how
			// half-downloaded ENA runs used to slip through.
			return -1;
		}
	}

	return static_cast<int>(len - zs.avail_out);
}

static constexpr size_t NOT_GZIP_SHOWN_BYTES = 32;

// What a source that is not gzip held: "it is empty (0 bytes)", or "it starts
// with" up to its first NOT_GZIP_SHOWN_BYTES bytes, quoted, with non-printable
// ones, '\\' and '"' as \xNN, and "..." after when there is more. Written here
// rather than with duckdb::Blob::ToString so the header stays usable without
// DuckDB (the decoder's unit tests).
inline std::string DescribeNotGzip(const char *data, size_t size) {
	if (size == 0) {
		return "it is empty (0 bytes)";
	}
	std::string shown;
	for (size_t i = 0; i < size && i < NOT_GZIP_SHOWN_BYTES; i++) {
		const auto c = static_cast<unsigned char>(data[i]);
		if (c >= 0x20 && c < 0x7f && c != '\\' && c != '"') {
			shown += static_cast<char>(c);
		} else {
			static const char HEX[] = "0123456789abcdef";
			shown += "\\x";
			shown += HEX[c >> 4];
			shown += HEX[c & 0xf];
		}
	}
	return "it starts with \"" + shown + (size > NOT_GZIP_SHOWN_BYTES ? "\"..." : "\"");
}

// Run before a gzip stream's first InflateFromSource call (again on each read
// of a source found not to be gzip; see CheckStreamIsGzip): reads until
// the compressed buffer holds the 2 bytes of the gzip magic or the source ends,
// leaving what it read for InflateFromSource to decode. Returns -1 when a read of
// the magic fails, else 0, with `not_gzip` empty for a gzip stream and otherwise saying what came
// instead (see DescribeNotGzip). A transfer cut short later is InflateFromSource's
// truncation; this tells a response that was never gzip, such as an HTML page or
// an empty body, apart from it.
template <typename ReadRawFn>
int CheckGzipStart(char *compressed_buf, size_t buf_size, int &compressed_avail, char *&compressed_next,
                   bool &input_eof, ReadRawFn read_raw, std::string &not_gzip) {
	compressed_next = compressed_buf;
	auto fill_to = [&](size_t want) -> int {
		while (static_cast<size_t>(compressed_avail) < want && !input_eof) {
			auto n = read_raw(compressed_buf + compressed_avail, buf_size - static_cast<size_t>(compressed_avail));
			if (n < 0) {
				return -1;
			}
			if (n == 0) {
				input_eof = true;
			} else {
				compressed_avail += static_cast<int>(n);
			}
		}
		return 0;
	};
	if (fill_to(2) < 0) {
		return -1;
	}
	const bool is_gzip = IsGzipMagic(compressed_buf, compressed_avail);
	if (is_gzip) {
		not_gzip.clear();
		return 0;
	}
	// Enough of the body to show what it was; the read fails anyway. A read
	// that fails here leaves the bytes already read, which are not gzip either way.
	(void)fill_to(std::min(buf_size, NOT_GZIP_SHOWN_BYTES + 1));
	not_gzip = DescribeNotGzip(compressed_buf, static_cast<size_t>(compressed_avail));
	return 0;
}

// The error for a source CheckGzipStart found not to be gzip. `reader` is the
// callback's name (duckdb_seq_read, aspera_seq_read). "is not gzip data" is a
// published marker (docs/insdc_ena.md): a caller tells this failure from
// "gzip stream truncated before end marker" by it, so rewording it is breaking.
inline std::string BuildNotGzipMessage(const std::string &reader, const std::string &source,
                                       const std::string &not_gzip) {
	return reader + ": '" + source + "' is not gzip data: " + not_gzip;
}

// A gzip stream reader's first-read check (`Stream` is DuckDBSeqStream or
// AsperaSeqStream). True once CheckGzipStart finds the gzip magic, which it
// records in gzip_confirmed. Otherwise false with `error` set: `read_failed`
// when a read fails, else BuildNotGzipMessage. A source that is not gzip
// leaves gzip_confirmed false, so a later call fails the same way instead of
// inflating it.
template <typename Stream, typename ReadRawFn>
bool CheckStreamIsGzip(Stream &stream, size_t buf_size, ReadRawFn read_raw, const std::string &reader,
                       const std::string &source, const char *read_failed, std::string &error) {
	std::string not_gzip;
	if (CheckGzipStart(stream.compressed_buf, buf_size, stream.compressed_avail, stream.compressed_next,
	                   stream.input_eof, read_raw, not_gzip) < 0) {
		error = read_failed;
		return false;
	}
	if (!not_gzip.empty()) {
		error = BuildNotGzipMessage(reader, source, not_gzip);
		return false;
	}
	stream.gzip_confirmed = true;
	return true;
}

#ifdef MIINT_STATIC_BUILD

// Stream adapter that reads from DuckDB FileHandle with optional gzip decompression.
// Designed to be used as kseq++'s TFile parameter for streaming remote files.
// Ownership: allocated with `new`, freed by duckdb_seq_close (called from kseq++ destructor).
struct DuckDBSeqStream {
	std::shared_ptr<duckdb::FileHandle> handle;
	bool is_gzipped;

	// Gzip decompression state
	z_stream zs;
	bool zs_initialized;
	static constexpr size_t COMPRESSED_BUF_SIZE = 65536;
	char compressed_buf[COMPRESSED_BUF_SIZE];
	int compressed_avail;
	char *compressed_next;
	bool input_eof;
	bool stream_end;     // Z_STREAM_END observed → subsequent reads are legitimately EOF
	bool gzip_confirmed; // gzip magic confirmed (CheckStreamIsGzip)

	// Optional md5 verification tap over the raw (pre-decompression) bytes as
	// they arrive from `handle`. Null when verification isn't requested for
	// this stream (the common case — read_fastx callers never set it).
	// Shared (not owned) so the constructing caller (PerRunReader) can retain
	// its own reference and call VerifyOrThrow once the read loop reaches
	// true EOF; a fresh DuckDBSeqStream (e.g. the empty-R2 reopen) gets a
	// fresh StreamMd5 passed in, so there's nothing to "reset" here.
	std::shared_ptr<miint::StreamMd5> md5_tap;

	DuckDBSeqStream();
	~DuckDBSeqStream();

	DuckDBSeqStream(const DuckDBSeqStream &) = delete;
	DuckDBSeqStream &operator=(const DuckDBSeqStream &) = delete;
};

// kseq++ read callback: >0 bytes read, 0 = EOF, <0 = error
int duckdb_seq_read(DuckDBSeqStream *stream, void *dst, unsigned int len);

// kseq++ close callback: cleans up zlib state and deletes the stream
int duckdb_seq_close(DuckDBSeqStream *stream);

// kseq++ KStreamIn instantiation for DuckDB streams
using DuckDBSeqStreamIn = klibpp::KStreamIn<DuckDBSeqStream *, int (*)(DuckDBSeqStream *, void *, unsigned int)>;

// Owning handle for a raw DuckDBSeqStream until it is transferred into a kseq++
// KStreamIn (i.e., into a SequenceReader). The deleter is duckdb_seq_close,
// which does `delete stream` — the same operation kseq++'s close callback
// performs, so handing the handle off to the SequenceReader by value (which
// .release()s once the kstream wrapper has taken ownership) prevents the
// double-free that arose from raw-pointer + try/catch ownership dancing.
using DuckDBSeqStreamHandle = std::unique_ptr<DuckDBSeqStream, int (*)(DuckDBSeqStream *)>;

#endif // MIINT_STATIC_BUILD

} // namespace miint

#ifdef MIINT_STATIC_BUILD
namespace duckdb {
// Create a DuckDBSeqStream for reading a remote (or local) file through DuckDB's FileSystem.
// Handles gzip detection and decompression initialization.
// Caller takes ownership of the returned pointer (kseq++ close callback deletes it).
// `md5_tap`, when non-null, receives the raw (pre-decompression) bytes read from `handle` — see
// duckdb_seq_read. Optional; read_fastx and other callers that don't need verification omit it.
miint::DuckDBSeqStream *CreateDuckDBSeqStream(FileSystem &fs, const std::string &path,
                                              std::shared_ptr<miint::StreamMd5> md5_tap = nullptr);

// Overload that accepts an explicit gzip flag instead of inferring from path extension.
// Use when the file path does not reflect the actual compression (e.g., temp files).
miint::DuckDBSeqStream *CreateDuckDBSeqStream(FileSystem &fs, const std::string &path, bool is_gzipped,
                                              std::shared_ptr<miint::StreamMd5> md5_tap = nullptr);
} // namespace duckdb
#endif
