#include "per_run_reader.hpp"
#include "duckdb_seq_stream.hpp"
#include "miint_log.hpp"
#include "read_ena_sequences_policy.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/file_open_flags.hpp"
#include "duckdb/common/printer.hpp"
#include "duckdb/common/string_util.hpp"

#include <cerrno>
#include <cstdio>
#include <cstring>
#include <unistd.h>

namespace miint {

PerRunReader::PerRunReader(duckdb::FileSystem &fs, ENARunInfo run, bool use_aspera, bool trim, bool verify_md5,
                           std::mutex &open_mutex, const AsperaConfig *aspera_config, uint64_t max_sequences,
                           duckdb::ClientContext *log_context, std::atomic<bool> *aspera_fell_back,
                           bool include_unpaired)
    : fs_(fs), run_(std::move(run)), use_aspera_(use_aspera), trim_(trim), verify_md5_(verify_md5),
      open_mutex_(open_mutex), aspera_config_(aspera_config), max_sequences_(max_sequences), log_context_(log_context),
      aspera_fell_back_(aspera_fell_back), include_unpaired_(include_unpaired) {
	// The Aspera path reads the mates only, so it would drop the unpaired file
	// without a word. Bind keeps include_unpaired off Aspera.
	D_ASSERT(!(use_aspera_ && include_unpaired_));
}

PerRunReader::~PerRunReader() {
	// Readers / processes are auto-released by their unique_ptrs.
	// Temp files: best-effort cleanup on the way out.
	// (Aspera: AsperaProcess dtor handles SIGTERM → SIGKILL → waitpid for
	// both aspera_process_ and aspera_process_paired_, no explicit work here.)
	if (!sff_temp_path_.empty()) {
		std::remove(sff_temp_path_.c_str());
		sff_temp_path_.clear();
	}
}

void PerRunReader::Open() {
	if (opened_) {
		return;
	}
	if (run_.format == ENASequenceFormat::SFF) {
		if (verify_md5_) {
			WarnMd5Skipped("SFF runs are downloaded whole and reassembled from multiple files; md5 verification is "
			               "not supported for this path");
		}
		OpenSFF();
	} else {
#if MIINT_ASPERA_SUPPORTED
		if (use_aspera_ && aspera_fell_back_ && aspera_fell_back_->load()) {
			use_aspera_ = false; // an earlier run of this scan already fell back
		}
		if (use_aspera_) {
			auto failure = OpenAspera();
			if (failure.empty()) {
				if (verify_md5_) {
					WarnMd5Skipped("Aspera downloads do not go through the md5-verification tap; use "
					               "download_method='http' to verify");
				}
			} else if (aspera_config_ && aspera_config_->fall_back_to_http) {
				Warn("read_ena_sequences: WARNING: " + failure + "; falling back to HTTP for the rest of this scan");
				if (aspera_fell_back_) {
					aspera_fell_back_->store(true);
				}
				aspera_process_.reset();
				aspera_process_paired_.reset();
				use_aspera_ = false;
				OpenHTTP();
			} else {
				throw duckdb::IOException("read_ena_sequences: %s", failure);
			}
		} else {
			OpenHTTP();
		}
#else
		OpenHTTP();
#endif
	}
	opened_ = true;
}

void PerRunReader::Warn(const std::string &msg) {
	if (log_context_) {
		miint::EmitWarning(*log_context_, msg);
	} else {
		duckdb::Printer::Print(msg);
	}
}

void PerRunReader::WarnMd5Skipped(const std::string &reason) {
	Warn(duckdb::StringUtil::Format("read_ena_sequences: WARNING: md5 verification skipped for run '%s' — %s",
	                                run_.run_accession, reason));
}

SequenceRecordBatch PerRunReader::ReadBatch(size_t max_size) {
	if (exhausted_) {
		return SequenceRecordBatch {};
	}
	if (max_sequences_ > 0) {
		if (sequences_emitted_ >= max_sequences_) {
			exhausted_ = true;
			return SequenceRecordBatch {};
		}
		// Clamp this call so the cap fires on an exact boundary instead of
		// spilling into the next batch. batch.size() counts pairs as 1, which
		// matches the contract documented on the ctor.
		uint64_t remaining = max_sequences_ - sequences_emitted_;
		if (remaining < max_size) {
			max_size = static_cast<size_t>(remaining);
		}
	}
	SequenceRecordBatch batch;
	if (run_.format == ENASequenceFormat::SFF) {
		batch = sff_reader_->read(max_size);
	} else if (unpaired_reader_) {
		batch = ReadMerged(max_size);
	} else {
		batch = fastx_reader_->read(max_size);
	}
	sequences_emitted_ += batch.size();
	if (batch.empty()) {
		exhausted_ = true;
		// Reached naturally (not via the max_sequences_ cap above, which
		// returns early and never reaches this line) — every byte of the
		// underlying file(s) has been consumed, so md5 verification (if
		// requested) is meaningful. See reached_true_eof_ docs in the header.
		reached_true_eof_ = true;
	}
	return batch;
}

void PerRunReader::Finish() {
	if (finished_) {
		return;
	}
	finished_ = true;
	// Verify before the Aspera wait below: a bad transfer's process exit code
	// isn't more or less important than a digest mismatch, but checking the
	// digest first means a corrupted-but-cleanly-exited ascp still surfaces as
	// the more specific "md5 mismatch" error rather than being masked by
	// falling through silently.
	if (reached_true_eof_ && verify_md5_) {
		if (md5_r1_) {
			md5_r1_->VerifyOrThrow(run_.run_accession + " " + run_.fastq_urls[0]);
		}
		if (md5_r2_ && run_.fastq_urls.size() > 1) {
			md5_r2_->VerifyOrThrow(run_.run_accession + " " + run_.fastq_urls[1]);
		}
		if (md5_unpaired_) {
			md5_unpaired_->VerifyOrThrow(run_.run_accession + " " + unpaired_url_);
		}
	}
#if MIINT_ASPERA_SUPPORTED
	if (!use_aspera_) {
		return;
	}
	// Wait on both processes. If the first throws, still wait on the second to
	// avoid leaving an orphan ascp around; re-throw after both are reaped.
	auto wait_one = [this](std::unique_ptr<AsperaProcess> &proc, const char *tag) -> std::string {
		if (!proc) {
			return {};
		}
		int exit_code = proc->WaitForExit();
		auto detail = proc->StderrText();
		proc.reset();
		if (exit_code != 0 && exit_code != -1) {
			return duckdb::StringUtil::Format("read_ena_sequences: %s ascp exited with code %d for run '%s'%s", tag,
			                                  exit_code, run_.run_accession,
			                                  detail.empty() ? std::string() : ": " + detail);
		}
		return {};
	};
	std::string err_r1 = wait_one(aspera_process_, "R1");
	std::string err_r2 = wait_one(aspera_process_paired_, "R2");
	// When both processes errored we surface R1 via the thrown exception;
	// log R2's message first so the user doesn't lose half the story.
	if (!err_r1.empty() && !err_r2.empty()) {
		Warn(err_r2);
	}
	if (!err_r1.empty()) {
		throw duckdb::IOException(err_r1);
	}
	if (!err_r2.empty()) {
		throw duckdb::IOException(err_r2);
	}
#endif
}

// Builds (or clears) the md5 tap for the file at `url`, whose reported digest
// is `md5` ("" when ENA reported none), storing it into `*slot` so Finish()
// can verify it later. `file_idx` picks the mate's md5_skip_warned_ flag.
// Returns nullptr (and empties `*slot`) whenever verification doesn't apply
// to this file: verify_md5_ is off, ENA reported no md5 for this file, or the
// file isn't gzip-compressed (verification only supports the gzip transport
// basis — see duckdb_seq_read, which hashes raw pre-decompression bytes).
// Only the first is the caller's choice, so the other two warn.
std::shared_ptr<miint::StreamMd5> PerRunReader::MakeMd5Tap(const std::string &url, const std::string &md5,
                                                           size_t file_idx, std::shared_ptr<miint::StreamMd5> *slot) {
	slot->reset();
	if (!verify_md5_) {
		return nullptr;
	}
	std::string skip_reason;
	if (md5.empty()) {
		skip_reason = "no fastq_md5 for file '" + url + "' (ENA reported none, or not one per file)";
	} else if (!duckdb::IsGzipped(url)) {
		skip_reason =
		    "file '" + url + "' is not gzip-compressed; md5 verification only supports the gzip transport basis";
	}
	if (!skip_reason.empty()) {
		if (!md5_skip_warned_[file_idx]) {
			md5_skip_warned_[file_idx] = true;
			WarnMd5Skipped(skip_reason);
		}
		return nullptr;
	}
	*slot = std::make_shared<miint::StreamMd5>(md5);
	return *slot;
}

std::shared_ptr<miint::StreamMd5> PerRunReader::MakeMateMd5Tap(size_t mate, std::shared_ptr<miint::StreamMd5> *slot) {
	static const std::string none;
	return MakeMd5Tap(run_.fastq_urls[mate], mate < run_.fastq_md5.size() ? run_.fastq_md5[mate] : none, mate, slot);
}

void PerRunReader::OpenHTTP() {
	if (run_.fastq_urls.empty()) {
		throw duckdb::IOException("read_ena_sequences: no FASTQ URLs available for run '%s'", run_.run_accession);
	}

	// Serialize file opens to avoid overwhelming remote servers with simultaneous
	// HTTP HEAD requests. Reads still proceed in parallel.
	std::lock_guard<std::mutex> open_guard(open_mutex_);

	// First, so a run whose unpaired FASTQ cannot be verified is refused before
	// its mates are requested.
	if (include_unpaired_ && !run_.unpaired_fastq_urls.empty()) {
		OpenUnpaired();
	}

	// DuckDBSeqStreamHandle owns the raw stream until SequenceReader's ctor
	// transfers ownership into its kseq++ wrapper via .release(). If
	// SequenceReader throws, the handles passed by value are destructed during
	// stack unwind; if the kstream wrapper had already taken over, its
	// destructor frees the stream — no double-free.
	const bool is_paired_open = run_.is_paired && run_.fastq_urls.size() >= 2;
	DuckDBSeqStreamHandle s1(duckdb::CreateDuckDBSeqStream(fs_, run_.fastq_urls[0], MakeMateMd5Tap(0, &md5_r1_)),
	                         duckdb_seq_close);
	DuckDBSeqStreamHandle s2(
	    is_paired_open ? duckdb::CreateDuckDBSeqStream(fs_, run_.fastq_urls[1], MakeMateMd5Tap(1, &md5_r2_)) : nullptr,
	    duckdb_seq_close);

	try {
		fastx_reader_ = std::make_unique<SequenceReader>(std::move(s1), std::move(s2), true);
	} catch (const std::runtime_error &e) {
		if (is_paired_open && std::string(e.what()) == "Empty stream (sequence2)") {
			// ENA metadata may report PAIRED layout but the second FASTQ file
			// is actually empty (single-end deposited with PAIRED metadata).
			// The previous SequenceReader took (and freed) the original streams
			// on throw; reopen R1 fresh and retry as single-end. No R2 stream
			// will exist for the rest of this run, so drop its tap — verifying
			// it against ENA's non-empty R2 digest would always mismatch.
			md5_r2_.reset();
			DuckDBSeqStreamHandle s1_retry(
			    duckdb::CreateDuckDBSeqStream(fs_, run_.fastq_urls[0], MakeMateMd5Tap(0, &md5_r1_)), duckdb_seq_close);
			fastx_reader_ = std::make_unique<SequenceReader>(std::move(s1_retry),
			                                                 DuckDBSeqStreamHandle(nullptr, duckdb_seq_close), true);
		} else {
			throw;
		}
	}
	// Other exception types (e.g., IOException) propagate; the handles still
	// own anything not yet released and clean up on stack unwind.
}

void PerRunReader::OpenUnpaired() {
	const auto &urls = run_.unpaired_fastq_urls;
	if (urls.size() != 1) {
		throw duckdb::IOException("read_ena_sequences: run '%s' lists %llu FASTQs besides its _1/_2 mates; "
		                          "include_unpaired reads a run with exactly one",
		                          run_.run_accession, static_cast<unsigned long long>(urls.size()));
	}
	const auto &url = urls[0];
	// Only ENA's name for the unpaired spots is read: another extra file (a
	// _3, an index read) is not known to hold them. Being .gz, it is also a file
	// the md5 tap can check.
	const std::string expected = run_.run_accession + ".fastq.gz";
	if (url.size() < expected.size() + 1 || url.compare(url.size() - expected.size(), expected.size(), expected) != 0 ||
	    url[url.size() - expected.size() - 1] != '/') {
		throw duckdb::IOException("read_ena_sequences: run '%s' lists '%s' besides its _1/_2 mates; include_unpaired "
		                          "reads only an unpaired FASTQ named '%s'",
		                          run_.run_accession, url, expected);
	}
	const std::string md5 = run_.unpaired_fastq_md5.empty() ? "" : run_.unpaired_fastq_md5[0];
	// Unlike a mate's, a missing digest refuses the run rather than warning:
	// the option exists to return the whole run, so it does not return a part
	// it cannot check.
	if (verify_md5_ && md5.empty()) {
		throw duckdb::IOException("read_ena_sequences: no fastq_md5 for the unpaired FASTQ '%s' of run '%s' "
		                          "(ENA reported none, or not one per file), so include_unpaired cannot verify "
		                          "it; pass verify_md5 => false to read it unchecked",
		                          url, run_.run_accession);
	}
	if (verify_md5_) {
		md5_unpaired_ = std::make_shared<miint::StreamMd5>(md5);
	}
	DuckDBSeqStreamHandle stream(duckdb::CreateDuckDBSeqStream(fs_, url, md5_unpaired_), duckdb_seq_close);
	// allow_empty: a file with no reads merges in nothing.
	unpaired_reader_ = std::make_unique<SequenceReader>(
	    std::move(stream), DuckDBSeqStreamHandle(nullptr, duckdb_seq_close), true, /*allow_empty=*/true);
	unpaired_url_ = url;
}

uint64_t PerRunReader::SpotOf(const SequenceRecordBatch &batch, size_t i, const std::string &url) const {
	uint64_t spot = 0;
	if (!ParseSpotNumber(batch.read_ids[i], run_.run_accession, spot)) {
		throw duckdb::IOException("read_ena_sequences: cannot merge the unpaired reads of run '%s' in spot order: read "
		                          "'%s' in '%s' is not named %s.<spot>",
		                          run_.run_accession, batch.read_ids[i], url, run_.run_accession);
	}
	return spot;
}

// Interleaves the two streams by spot number into one paired batch; a row with
// no second read (an unpaired spot, or a mate after the empty-R2 reopen as
// single-end) is flagged in mate2_absent. Both files list their spots in
// ascending order, as ENA writes them; a stream that does not, or a spot in
// both, cannot be merged in one pass and is refused.
SequenceRecordBatch PerRunReader::ReadMerged(size_t max_size) {
	SequenceRecordBatch out(true);
	out.reserve(max_size);
	out.mate2_absent.reserve(max_size);
	const auto &mates_url = run_.fastq_urls[0];
	while (out.size() < max_size) {
		if (!mates_done_ && mates_pos_ >= pending_mates_.size()) {
			pending_mates_ = fastx_reader_->read(static_cast<int>(max_size));
			mates_pos_ = 0;
			mates_done_ = pending_mates_.empty();
		}
		if (!unpaired_done_ && unpaired_pos_ >= pending_unpaired_.size()) {
			pending_unpaired_ = unpaired_reader_->read(static_cast<int>(max_size));
			unpaired_pos_ = 0;
			unpaired_done_ = pending_unpaired_.empty();
		}
		if (mates_done_ && unpaired_done_) {
			break;
		}
		bool take_mates = unpaired_done_;
		uint64_t spot = 0;
		if (mates_done_ || unpaired_done_) {
			spot = take_mates ? SpotOf(pending_mates_, mates_pos_, mates_url)
			                  : SpotOf(pending_unpaired_, unpaired_pos_, unpaired_url_);
		} else {
			auto mate_spot = SpotOf(pending_mates_, mates_pos_, mates_url);
			auto unpaired_spot = SpotOf(pending_unpaired_, unpaired_pos_, unpaired_url_);
			if (mate_spot == unpaired_spot) {
				throw duckdb::IOException("read_ena_sequences: cannot merge the unpaired reads of run '%s' in spot "
				                          "order: spot %llu is in both '%s' and '%s'",
				                          run_.run_accession, static_cast<unsigned long long>(mate_spot), mates_url,
				                          unpaired_url_);
			}
			take_mates = mate_spot < unpaired_spot;
			spot = take_mates ? mate_spot : unpaired_spot;
		}
		auto &src = take_mates ? pending_mates_ : pending_unpaired_;
		auto &pos = take_mates ? mates_pos_ : unpaired_pos_;
		if (has_last_spot_ && spot <= last_spot_) {
			throw duckdb::IOException("read_ena_sequences: cannot merge the unpaired reads of run '%s' in spot order: "
			                          "spot %llu follows spot %llu in '%s'",
			                          run_.run_accession, static_cast<unsigned long long>(spot),
			                          static_cast<unsigned long long>(last_spot_),
			                          take_mates ? mates_url : unpaired_url_);
		}
		has_last_spot_ = true;
		last_spot_ = spot;
		out.read_ids.push_back(std::move(src.read_ids[pos]));
		out.comments.push_back(std::move(src.comments[pos]));
		out.sequences1.push_back(std::move(src.sequences1[pos]));
		out.quals1.push_back(std::move(src.quals1[pos]));
		if (src.is_paired) {
			out.sequences2.push_back(std::move(src.sequences2[pos]));
			out.quals2.push_back(std::move(src.quals2[pos]));
		} else {
			out.sequences2.emplace_back();
			out.quals2.emplace_back(std::string());
		}
		out.mate2_absent.push_back(!src.is_paired);
		pos++;
	}
	return out;
}

void PerRunReader::OpenSFF() {
	if (run_.sff_url.empty()) {
		throw duckdb::IOException("read_ena_sequences: no SFF URL available for run '%s'", run_.run_accession);
	}

	// SFF format requires the entire file on disk before any record can be
	// parsed — we download-then-read rather than stream. `max_sequences` still
	// caps emitted rows downstream, but the bandwidth has already been spent
	// by the time ReadBatch() starts enforcing the cap. Warn loudly once per
	// SFF run so users don't silently assume the cap saved them a download.
	if (max_sequences_ > 0) {
		auto msg =
		    duckdb::StringUtil::Format("read_ena_sequences: WARNING: max_sequences=%llu on SFF run '%s' — SFF requires "
		                               "downloading the full file before any record can be parsed; the row cap applies "
		                               "but bandwidth savings do not",
		                               static_cast<unsigned long long>(max_sequences_), run_.run_accession);
		Warn(msg);
	}

	auto temp_dir = GetTempDir();
	auto temp_path = temp_dir + "/miint_ena_sff_XXXXXX";
	std::vector<char> tmpl_buf(temp_path.begin(), temp_path.end());
	tmpl_buf.push_back('\0');
	int fd = mkstemp(tmpl_buf.data());
	if (fd == -1) {
		throw duckdb::IOException("read_ena_sequences: failed to create temp file for SFF download");
	}
	temp_path = std::string(tmpl_buf.data());
	sff_temp_path_ = temp_path;

	bool fd_closed = false;
	auto cleanup_on_error = [&]() {
		if (!fd_closed) {
			close(fd);
			fd_closed = true;
		}
		std::remove(temp_path.c_str());
		sff_temp_path_.clear();
	};

	try {
		duckdb::unique_ptr<duckdb::FileHandle> source;
		{
			// Serialize only the HTTP connection setup, not the full download.
			std::lock_guard<std::mutex> open_guard(open_mutex_);
			source = fs_.OpenFile(run_.sff_url, duckdb::FileOpenFlags(duckdb::FileOpenFlags::FILE_FLAGS_READ));
		}

		static constexpr size_t DOWNLOAD_BUF_SIZE = 1048576; // 1 MB
		std::vector<char> buf(DOWNLOAD_BUF_SIZE);
		while (true) {
			auto bytes_read = source->Read(buf.data(), DOWNLOAD_BUF_SIZE);
			if (bytes_read == 0) {
				break;
			}
			size_t written = 0;
			while (written < bytes_read) {
				ssize_t w = write(fd, buf.data() + written, bytes_read - written);
				if (w < 0) {
					if (errno == EINTR) {
						continue;
					}
					int saved_errno = errno;
					cleanup_on_error();
					throw duckdb::IOException(
					    "read_ena_sequences: failed writing SFF temp file for run '%s' (errno=%d: %s)",
					    run_.run_accession, saved_errno, strerror(saved_errno));
				}
				written += static_cast<size_t>(w);
			}
		}
		close(fd);
		fd_closed = true;
	} catch (...) {
		cleanup_on_error();
		throw;
	}

	sff_reader_ = std::make_unique<SFFReader>(temp_path, trim_);
}

#if MIINT_ASPERA_SUPPORTED

// An ascp that cannot start a transfer (a rejected key, an unreachable host)
// closes its stdout and exits non-zero before sending a byte. Returns that
// failure as a message, or "" once data is flowing. Exiting 0 without a byte
// counts too: there is nothing to read, and over HTTP, where 'auto' falls back,
// a paired run's empty second file is read as single-end.
static std::string AsperaStartFailure(AsperaProcess &proc, const std::string &run_accession) {
	if (proc.AwaitData()) {
		return "";
	}
	int exit_code = proc.WaitForExit();
	auto detail = proc.StderrText();
	auto how = exit_code >= 0 ? duckdb::StringUtil::Format("exited with code %d", exit_code)
	                          : std::string("ended without an exit code (killed by a signal, or its status was lost)");
	return duckdb::StringUtil::Format("ascp %s before sending any data for run '%s'%s", how, run_accession,
	                                  detail.empty() ? std::string() : ": " + detail);
}

std::string PerRunReader::OpenAspera() {
	if (run_.aspera_paths.empty()) {
		throw duckdb::IOException("read_ena_sequences: no Aspera paths available for run '%s'", run_.run_accession);
	}

	AsperaConfig config = aspera_config_ ? *aspera_config_ : AsperaConfig {};
	config.host = run_.aspera_paths[0].host;

	// Single-end: one ascp process in stdio:// (single-file) mode.
	if (!run_.is_paired) {
		{
			std::lock_guard<std::mutex> open_guard(open_mutex_);
			aspera_process_ =
			    std::make_unique<AsperaProcess>(config, std::vector<std::string> {run_.aspera_paths[0].remote_path});
		}
		auto failure = AsperaStartFailure(*aspera_process_, run_.run_accession);
		if (!failure.empty()) {
			return failure;
		}
		std::string filename;
		size_t file_size;
		if (!aspera_process_->NextFile(filename, file_size)) {
			throw duckdb::IOException(
			    "read_ena_sequences: Aspera stream ended unexpectedly (expected files for run '%s')",
			    run_.run_accession);
		}
		std::string gz_hint = filename.empty() ? run_.aspera_paths[0].remote_path : filename;
		bool is_gz = duckdb::IsGzipped(gz_hint);

		AsperaSeqStreamHandle s1(CreateAsperaSeqStream(aspera_process_.get(), is_gz, run_.aspera_paths[0].HostPath()),
		                         aspera_seq_close);
		fastx_reader_ =
		    std::make_unique<SequenceReader>(std::move(s1), AsperaSeqStreamHandle(nullptr, aspera_seq_close), true);
		return "";
	}

	// Paired-end: two ascp processes, one per remote path, each in stdio://
	// mode. Both pipes feed the SequenceReader concurrently — no R1 temp file.
	// Early termination (e.g., max_sequences, LIMIT-inside-LATERAL) tears both
	// down via AsperaProcess destructors, so the cap saves real bandwidth.
	if (run_.aspera_paths.size() < 2) {
		throw duckdb::IOException("read_ena_sequences: paired-end run '%s' is missing its second Aspera path",
		                          run_.run_accession);
	}
	{
		std::lock_guard<std::mutex> open_guard(open_mutex_);
		aspera_process_ =
		    std::make_unique<AsperaProcess>(config, std::vector<std::string> {run_.aspera_paths[0].remote_path});
		aspera_process_paired_ =
		    std::make_unique<AsperaProcess>(config, std::vector<std::string> {run_.aspera_paths[1].remote_path});
	}

	for (auto *proc : {aspera_process_.get(), aspera_process_paired_.get()}) {
		auto failure = AsperaStartFailure(*proc, run_.run_accession);
		if (!failure.empty()) {
			return failure;
		}
	}

	std::string f1;
	size_t sz1;
	std::string f2;
	size_t sz2;
	if (!aspera_process_->NextFile(f1, sz1)) {
		throw duckdb::IOException(
		    "read_ena_sequences: Aspera R1 stream ended unexpectedly (expected files for run '%s')",
		    run_.run_accession);
	}
	if (!aspera_process_paired_->NextFile(f2, sz2)) {
		throw duckdb::IOException(
		    "read_ena_sequences: Aspera R2 stream ended unexpectedly (expected files for run '%s')",
		    run_.run_accession);
	}

	bool is_gz1 = duckdb::IsGzipped(f1.empty() ? run_.aspera_paths[0].remote_path : f1);
	bool is_gz2 = duckdb::IsGzipped(f2.empty() ? run_.aspera_paths[1].remote_path : f2);

	AsperaSeqStreamHandle s1(CreateAsperaSeqStream(aspera_process_.get(), is_gz1, run_.aspera_paths[0].HostPath()),
	                         aspera_seq_close);
	AsperaSeqStreamHandle s2(
	    CreateAsperaSeqStream(aspera_process_paired_.get(), is_gz2, run_.aspera_paths[1].HostPath()), aspera_seq_close);
	fastx_reader_ = std::make_unique<SequenceReader>(std::move(s1), std::move(s2), true);
	return "";
}

#endif // MIINT_ASPERA_SUPPORTED

} // namespace miint
