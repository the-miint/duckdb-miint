#pragma once

#include "SequenceRecord.hpp"
#include "SequenceReader.hpp"
#include "SFFReader.hpp"
#include "aspera_stream.hpp"
#include "aspera_utils.hpp"
#include "ena_run_info_extractor.hpp"
#include "stream_md5.hpp"
#include "duckdb/common/file_system.hpp"

#include <atomic>
#include <memory>
#include <mutex>
#include <string>

namespace duckdb {
class ClientContext;
} // namespace duckdb

namespace miint {

// Per-run streaming reader for ENA FASTX / SFF / Aspera runs.
// Owns the reader, ascp process, and any temp files for a SINGLE run.
// Destructor is responsible for all teardown (reader destroy, ascp kill, temp unlink).
//
// Usage (typical):
//   reader = std::make_unique<PerRunReader>(fs, run, use_aspera, trim, open_mutex, aspera_cfg);
//   reader->Open();                                       // throws on failure
//   while (!reader->Exhausted()) {
//       auto batch = reader->ReadBatch(STANDARD_VECTOR_SIZE);
//       if (batch.empty()) break;
//       // consume batch
//   }
//   reader->Finish();   // for Aspera: wait for ascp + throw on bad exit
//   reader.reset();     // destructor cleans up any remaining state
//
// Retry policy stays with the caller: destroy the reader on Open/Read failure,
// create a fresh one, call Open() again. Caller also resets any per-run
// sequence counter between attempts — the counter is not owned here.
class PerRunReader {
public:
	// `max_sequences == 0` means unlimited. For paired-end runs, `max_sequences`
	// counts pairs (one batch row per pair), not underlying FASTQ records.
	// `log_context` is optional; when non-null, user-facing warnings (e.g. the
	// SFF max_sequences caveat) route through miint_warnings() in addition to
	// stderr. A null context falls back to stderr only, keeping the reader
	// usable from non-DuckDB-linked C++ harnesses.
	// `verify_md5`: when true, HTTP FASTX runs with a non-empty fastq_md5
	// verify downloaded bytes against ENA's reported digest once the read
	// reaches true EOF (see Finish()). SFF and Aspera runs can't be verified
	// this way (SFF concatenates before hashing is possible in this path;
	// Aspera never wires a tap) and get a loud warning instead of silent
	// skip when verify_md5 is requested for them.
	// `aspera_fell_back`: optional, shared by every reader of one scan. A run
	// that cannot start ascp under fall_back_to_http sets it, and later runs
	// then go straight to HTTP instead of starting ascp and warning again.
	// `include_unpaired`: also read a paired run's unpaired FASTQ
	// (run.unpaired_fastq_urls) over HTTP, md5-checked like the mates, and
	// merge its reads in by spot number (see ReadMerged). Not with use_aspera,
	// which throws.
	PerRunReader(duckdb::FileSystem &fs, ENARunInfo run, bool use_aspera, bool trim, bool verify_md5,
	             std::mutex &open_mutex, const AsperaConfig *aspera_config, uint64_t max_sequences = 0,
	             duckdb::ClientContext *log_context = nullptr, std::atomic<bool> *aspera_fell_back = nullptr,
	             bool include_unpaired = false);
	~PerRunReader();

	PerRunReader(const PerRunReader &) = delete;
	PerRunReader &operator=(const PerRunReader &) = delete;

	// Open the reader for this run. Single attempt; throws on failure.
	// Safe to call only once; subsequent calls are a no-op.
	void Open();

	// Read up to max_size records. An empty batch signals EOF and marks the
	// reader Exhausted(). Calling ReadBatch again after EOF returns empty.
	SequenceRecordBatch ReadBatch(size_t max_size);

	// Call after a successful EOF (empty batch). For Aspera runs, waits for
	// ascp to exit and throws IOException on non-zero, non-killed exit code.
	// No-op for FASTX/SFF. Idempotent.
	void Finish();

	bool Exhausted() const {
		return exhausted_;
	}

	const ENARunInfo &Run() const {
		return run_;
	}

	// Whether this run's data comes over Aspera. After Open(), false when it
	// fell back to HTTP.
	bool UsesAspera() const {
		return use_aspera_;
	}

	// The unpaired FASTQ this reader merges in, or "" when it reads none.
	const std::string &UnpairedUrl() const {
		return unpaired_url_;
	}

private:
	duckdb::FileSystem &fs_;
	ENARunInfo run_;
	bool use_aspera_;
	bool trim_;
	bool verify_md5_;
	std::mutex &open_mutex_;
	const AsperaConfig *aspera_config_; // nullable; non-null when the scan uses Aspera, even after a fallback

	std::unique_ptr<SequenceReader> fastx_reader_;
	std::unique_ptr<SFFReader> sff_reader_;
	std::string sff_temp_path_;
#if MIINT_ASPERA_SUPPORTED
	// Single-end and paired-end Aspera both stream directly: one ascp process
	// per remote file, each in stdio:// (single-file) mode. Paired-end uses
	// both processes concurrently; R2 is nullptr for single-end.
	std::unique_ptr<AsperaProcess> aspera_process_;
	std::unique_ptr<AsperaProcess> aspera_process_paired_;
#endif
	bool exhausted_ = false;
	bool opened_ = false;
	bool finished_ = false;
	uint64_t max_sequences_ = 0; // 0 = unlimited
	uint64_t sequences_emitted_ = 0;
	duckdb::ClientContext *log_context_ = nullptr;
	std::atomic<bool> *aspera_fell_back_ = nullptr;

	// Set ONLY when ReadBatch's natural-EOF branch fires (the underlying
	// reader ran out of records on its own), never when max_sequences_ caps
	// the read early. md5 verification requires having seen every byte of the
	// file; a capped run stopped reading before EOF on purpose; verifying it
	// would always spuriously report a mismatch.
	bool reached_true_eof_ = false;

	// Per-file md5 taps, populated in OpenHTTP when verify_md5_ requests it
	// and the file is gzip-compressed with a known fastq_md5. Shared with the
	// DuckDBSeqStream instance so a fresh reopen (the empty-R2 retry) gets a
	// fresh, unpolluted hash context. Null when verification doesn't apply to
	// a given file (no fastq_md5, non-gzip, single-end R2, etc).
	std::shared_ptr<miint::StreamMd5> md5_r1_;
	std::shared_ptr<miint::StreamMd5> md5_r2_;
	// Per file (R1, R2, then the unpaired FASTQ): whether MakeMd5Tap has warned
	// that it is not verified, so the empty-R2 retry's reopen of R1 does not
	// warn a second time.
	static constexpr size_t UNPAIRED_FILE = 2;
	bool md5_skip_warned_[3] = {false, false, false};

	// include_unpaired: the unpaired FASTQ's reader and md5 tap, each stream's
	// buffered batch with the index of its next unread record, and the last
	// spot ReadMerged emitted.
	bool include_unpaired_ = false;
	std::string unpaired_url_;
	std::unique_ptr<SequenceReader> unpaired_reader_;
	std::shared_ptr<miint::StreamMd5> md5_unpaired_;
	SequenceRecordBatch pending_mates_;
	size_t mates_pos_ = 0;
	SequenceRecordBatch pending_unpaired_;
	size_t unpaired_pos_ = 0;
	bool mates_done_ = false;
	bool unpaired_done_ = false;
	bool has_last_spot_ = false;
	uint64_t last_spot_ = 0;

	void OpenHTTP();
	// Opens the unpaired FASTQ (include_unpaired). Throws, before any request,
	// when the run lists more than one or md5 verification cannot cover it.
	void OpenUnpaired();
	// The next batch of mates and unpaired reads, in ascending spot order.
	SequenceRecordBatch ReadMerged(size_t max_size);
	// The spot number of `batch`'s record `i`; throws unless it is named
	// `<run>.<spot>`.
	uint64_t SpotOf(const SequenceRecordBatch &batch, size_t i, const std::string &url) const;
	void OpenSFF();
	// A user-facing warning: to miint_warnings() when log_context_ is set, else
	// to stderr.
	void Warn(const std::string &msg);
	// Emits a loud (never silent) warning that md5 verification was requested
	// but is not being performed for this run's transport.
	void WarnMd5Skipped(const std::string &reason);
	// See definition (per_run_reader.cpp) for the conditions under which this
	// returns non-null.
	std::shared_ptr<miint::StreamMd5> MakeMd5Tap(const std::string &url, const std::string &md5, size_t file_idx,
	                                             std::shared_ptr<miint::StreamMd5> *slot);
	// MakeMd5Tap for mate `mate` (0 or 1) of fastq_urls.
	std::shared_ptr<miint::StreamMd5> MakeMateMd5Tap(size_t mate, std::shared_ptr<miint::StreamMd5> *slot);
#if MIINT_ASPERA_SUPPORTED
	// Returns a non-empty message, and opens nothing, when ascp exits before
	// sending any data; throws on every other failure.
	std::string OpenAspera();
#endif
};

} // namespace miint
