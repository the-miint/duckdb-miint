#include "SortMeRNAAligner.hpp"

#include "Minimap2Aligner.hpp"
#include "smr_api.h"

#include <cstring>
#include <filesystem>
#include <memory>
#include <regex>
#include <stdexcept>
#include <vector>

namespace miint {

namespace {

void apply_config(const SortMeRNAConfig &in, smr_config_t &out) {
	smr_config_init(&out);
	if (in.num_threads > 0)
		out.num_threads = in.num_threads;
	out.match = in.match;
	out.mismatch = in.mismatch;
	out.gap_open = in.gap_open;
	out.gap_ext = in.gap_ext;
	out.score_N = in.score_N;
	out.evalue = in.evalue;
	out.seed_win_len = in.seed_win_len;
	out.num_alignments = in.num_alignments;
	out.best = in.best ? 1 : 0;
	out.paired = in.paired ? 1 : 0;
	out.forward_only = in.forward_only ? 1 : 0;
	out.reverse_only = in.reverse_only ? 1 : 0;
	out.full_search = in.full_search ? 1 : 0;
}

struct SmrOutputDeleter {
	void operator()(smr_output_t *p) const noexcept {
		if (p)
			smr_output_free(p);
	}
};

using SmrOutputPtr = std::unique_ptr<smr_output_t, SmrOutputDeleter>;

// SortMeRNA's index files: <hash of the reference's file name>.<suffix>.
bool is_index_file(const std::string &name) {
	static const std::regex re(R"(^[0-9]+\.((kmer|bursttrie|pos)_[0-9]+\.dat|stats|idx_stats\.yaml)$)");
	return std::regex_match(name, re);
}

} // namespace

std::string SortMeRNAAligner::index_reference(const std::string &index_dir) {
	namespace fs = std::filesystem;
	std::error_code ec;
	if (!fs::is_directory(index_dir, ec)) {
		if (ec && ec != std::errc::no_such_file_or_directory) {
			throw std::runtime_error("SortMeRNAAligner: cannot read index " + index_dir + ": " + ec.message());
		}
		throw std::runtime_error("SortMeRNAAligner: index " + index_dir +
		                         " is not a directory; build one with save_sortmerna_index");
	}
	std::vector<std::string> refs;
	for (const auto &e : fs::directory_iterator(index_dir, ec)) {
		// Hidden entries (.DS_Store, NFS .nfsXXXX) and subdirectories are not ours.
		const auto name = e.path().filename().string();
		std::error_code type_ec;
		if (name.empty() || name[0] == '.' || !e.is_regular_file(type_ec) || is_index_file(name)) {
			continue;
		}
		refs.push_back(e.path().generic_string());
	}
	if (ec) {
		throw std::runtime_error("SortMeRNAAligner: failed to list " + index_dir + ": " + ec.message());
	}
	if (refs.size() != 1) {
		throw std::runtime_error("SortMeRNAAligner: index " + index_dir + " holds " + std::to_string(refs.size()) +
		                         " files other than index files, not one reference FASTA; build it with "
		                         "save_sortmerna_index");
	}
	return refs[0];
}

SortMeRNAAligner::SortMeRNAAligner(const SortMeRNAConfig &cfg, const std::vector<std::string> &ref_paths)
    : paired_(cfg.paired), evalue_(cfg.evalue) {
	if (ref_paths.empty()) {
		throw std::invalid_argument("SortMeRNAAligner: ref_paths is empty");
	}
	if (!cfg.index_dir.empty()) {
		throw std::invalid_argument("SortMeRNAAligner: an index directory holds its own reference; "
		                            "pass no ref_paths with index_dir");
	}
	create_context(cfg);

	std::vector<const char *> ref_ptrs;
	ref_ptrs.reserve(ref_paths.size());
	for (const auto &p : ref_paths) {
		ref_ptrs.push_back(p.c_str());
	}
	adopt_index(smr_index_load(ctx_.get(), ref_ptrs.data(), static_cast<int32_t>(ref_ptrs.size())), "smr_index_load");
}

SortMeRNAAligner::SortMeRNAAligner(const SortMeRNAConfig &cfg) : paired_(cfg.paired), evalue_(cfg.evalue) {
	if (cfg.index_dir.empty()) {
		throw std::invalid_argument("SortMeRNAAligner: no index_dir");
	}
	const auto ref = index_reference(cfg.index_dir);
	create_context(cfg);
	const char *ref_ptr = ref.c_str();
	adopt_index(smr_index_load(ctx_.get(), &ref_ptr, 1), "smr_index_load");
}

SortMeRNAAligner::SortMeRNAAligner(const SortMeRNAConfig &cfg, const std::vector<AlignmentSubject> &refs)
    : paired_(cfg.paired), evalue_(cfg.evalue) {
	if (refs.empty()) {
		throw std::invalid_argument("SortMeRNAAligner: refs is empty");
	}
	create_context(cfg);

	std::vector<smr_seq_t> seqs(refs.size());
	for (size_t i = 0; i < refs.size(); ++i) {
		seqs[i].id = refs[i].read_id.c_str();
		seqs[i].sequence = refs[i].sequence.c_str();
		seqs[i].quality = nullptr;
	}
	adopt_index(smr_index_load_seqs(ctx_.get(), seqs.data(), static_cast<int32_t>(seqs.size())), "smr_index_load_seqs");
}

void SortMeRNAAligner::create_context(const SortMeRNAConfig &cfg) {
	smr_config_t c_cfg;
	apply_config(cfg, c_cfg);
	index_dir_ = cfg.index_dir;
	c_cfg.index_dir = index_dir_.empty() ? nullptr : index_dir_.c_str();

	ctx_.reset(smr_ctx_create(&c_cfg));
	if (!ctx_) {
		throw std::runtime_error("SortMeRNAAligner: smr_ctx_create returned NULL");
	}
}

std::string SortMeRNAAligner::build_index(const SortMeRNAConfig &cfg, const std::string &ref_path,
                                          const std::string &index_dir) {
	smr_config_t c_cfg;
	apply_config(cfg, c_cfg);
	std::unique_ptr<smr_context, ContextDeleter> ctx(smr_ctx_create(&c_cfg));
	if (!ctx) {
		throw std::runtime_error("SortMeRNAAligner: smr_ctx_create returned NULL");
	}
	namespace fs = std::filesystem;
	std::error_code ec;
	if (!fs::is_regular_file(ref_path, ec)) {
		throw std::runtime_error("reference file not found: " + ref_path);
	}
	const bool created = fs::create_directories(index_dir, ec);
	if (ec) {
		throw std::runtime_error("failed to create " + index_dir + ": " + ec.message());
	}
	if (!fs::is_empty(index_dir, ec) || ec) {
		throw std::runtime_error(index_dir + " is not empty: an index directory holds one reference and its "
		                                     "index, and is never overwritten; remove it to rebuild");
	}
	// The index is built from the copy, so it is keyed by the copy's file name,
	// which is ref_path's.
	const auto copy = (fs::path(index_dir) / fs::path(ref_path).filename()).generic_string();
	auto clean = [&]() {
		std::error_code ignored;
		if (created) {
			fs::remove_all(index_dir, ignored);
			return;
		}
		for (const auto &e : fs::directory_iterator(index_dir, ignored)) {
			fs::remove_all(e.path(), ignored);
		}
	};
	fs::copy_file(ref_path, copy, ec);
	if (ec) {
		clean();
		throw std::runtime_error("failed to copy " + ref_path + " into " + index_dir + ": " + ec.message());
	}
	std::vector<char> prefix(index_dir.size() + 4096);
	int rc = smr_index_build(ctx.get(), copy.c_str(), index_dir.c_str(), prefix.data(), prefix.size());
	if (rc != SMR_OK) {
		std::string msg = std::string("smr_index_build: ") + smr_strerror(rc);
		const char *last = smr_last_error(ctx.get());
		if (last && *last) {
			msg += ": ";
			msg += last;
		}
		clean();
		throw std::runtime_error(msg);
	}
	return std::string(prefix.data());
}

void SortMeRNAAligner::adopt_index(smr_index *idx, const char *loader) {
	idx_.reset(idx);
	if (idx_) {
		return;
	}
	int rc = smr_last_error_code(ctx_.get());
	const char *last = smr_last_error(ctx_.get());
	std::string msg = std::string(loader) + ": ";
	msg += smr_strerror(rc ? rc : SMR_ERR_IO);
	if (last && *last) {
		msg += ": ";
		msg += last;
	}
	throw std::runtime_error(msg);
}

void SortMeRNAAligner::ContextDeleter::operator()(smr_context *ctx) const noexcept {
	smr_ctx_destroy(ctx);
}

void SortMeRNAAligner::IndexDeleter::operator()(smr_index *idx) const noexcept {
	smr_index_free(idx);
}

SortMeRNAAligner::~SortMeRNAAligner() = default;

void SortMeRNAAligner::align(const SortMeRNAQueryBatch &queries, SortMeRNAResultBatch &out) {
	if (queries.empty()) {
		throw std::invalid_argument("SortMeRNAAligner::align: empty query batch");
	}
	if (queries.read_ids.size() != queries.sequences.size()) {
		throw std::invalid_argument("SortMeRNAAligner::align: read_ids.size() != sequences.size()");
	}
	if (!queries.sequences2.empty() && queries.sequences2.size() != queries.sequences.size()) {
		throw std::invalid_argument("SortMeRNAAligner::align: sequences2 size does not match sequences");
	}
	if (queries.is_paired() != paired_) {
		throw std::invalid_argument("SortMeRNAAligner::align: query batch paired-ness does not match aligner config");
	}

	const size_t n_in = queries.size();
	const int32_t segments = paired_ ? 2 : 1;
	const size_t n_seqs = n_in * static_cast<size_t>(segments);

	// Synthetic IDs "0".."n_seqs-1" avoid the upstream uniqueness contract.
	// Keep the std::strings alive for the duration of the smr_run call.
	std::vector<std::string> syn_ids;
	syn_ids.reserve(n_seqs);
	for (size_t i = 0; i < n_seqs; ++i) {
		syn_ids.emplace_back(std::to_string(i));
	}

	std::vector<smr_seq_t> smr_seqs(n_seqs);
	if (paired_) {
		for (size_t i = 0; i < n_in; ++i) {
			smr_seqs[2 * i].id = syn_ids[2 * i].c_str();
			smr_seqs[2 * i].sequence = queries.sequences[i].c_str();
			smr_seqs[2 * i].quality = nullptr;
			smr_seqs[2 * i + 1].id = syn_ids[2 * i + 1].c_str();
			smr_seqs[2 * i + 1].sequence = queries.sequences2[i].c_str();
			smr_seqs[2 * i + 1].quality = nullptr;
		}
	} else {
		for (size_t i = 0; i < n_in; ++i) {
			smr_seqs[i].id = syn_ids[i].c_str();
			smr_seqs[i].sequence = queries.sequences[i].c_str();
			smr_seqs[i].quality = nullptr;
		}
	}

	smr_output_t *raw = nullptr;
	smr_stats_t stats = {};
	int rc = smr_run_seqs_with_index(idx_.get(), smr_seqs.data(), static_cast<int32_t>(n_seqs), &raw, &stats);
	if (rc != SMR_OK) {
		const char *last = smr_last_error(ctx_.get());
		std::string msg = "smr_run_seqs_with_index: ";
		msg += smr_strerror(rc);
		if (last && *last) {
			msg += ": ";
			msg += last;
		}
		throw std::runtime_error(msg);
	}
	// Ownership of raw transfers to us on SMR_OK; guard it immediately so any
	// exception from the reserve/push_back loop below still frees it.
	SmrOutputPtr raw_out(raw);

	// The library contract is one output row per input seq (aligned=0 for
	// reads without a hit). If that ever changes upstream, the positional
	// ID check below would index past syn_ids — fail loudly instead.
	if (raw_out->num_reads != static_cast<uint64_t>(n_seqs)) {
		throw std::runtime_error("SortMeRNAAligner::align: library returned " + std::to_string(raw_out->num_reads) +
		                         " rows for " + std::to_string(n_seqs) + " input seqs (expected 1:1)");
	}

	out.reserve(out.size() + raw_out->num_reads);
	for (size_t i = 0; i < raw_out->num_reads; ++i) {
		// Verify the library returned rows in the same order we submitted them.
		// We rely on this positional mapping for paired-end input_row math and
		// for mapping output back to caller-supplied read_ids. The upstream
		// traversal guarantee isn't in the public API contract, so fail loud if
		// it ever changes.
		const char *out_id = raw_out->read_ids[i];
		if (!out_id || syn_ids[i] != out_id) {
			throw std::runtime_error("SortMeRNAAligner::align: library returned rows out of order "
			                         "(row " +
			                         std::to_string(i) + " id='" + (out_id ? out_id : "(null)") + "' expected '" +
			                         syn_ids[i] + "')");
		}

		const size_t input_row = paired_ ? (i / 2) : i;
		const int32_t segment_idx = paired_ ? static_cast<int32_t>(i % 2) : 0;

		out.read_ids.push_back(queries.read_ids[input_row]);
		out.segment_indices.push_back(segment_idx);
		// The library reports every hit and leaves the e-value threshold to its
		// caller. A hit above it is reported as the library reports a read with
		// no hit.
		if (raw_out->aligned[i] && evalue_ >= 0.0 && raw_out->e_value[i] > evalue_) {
			out.aligned.push_back(0);
			out.strands.push_back(-1);
			out.ref_names.emplace_back();
			out.ref_starts.push_back(0);
			out.ref_ends.push_back(0);
			out.cigars.emplace_back();
			out.scores.push_back(-1);
			out.e_values.push_back(0.0);
			out.identities.push_back(0.0);
			out.coverages.push_back(0.0);
			out.edit_distances.push_back(-1);
			continue;
		}
		out.aligned.push_back(raw_out->aligned[i]);
		out.strands.push_back(raw_out->strand[i]);
		out.ref_names.emplace_back(raw_out->ref_name[i] ? raw_out->ref_name[i] : "");
		out.ref_starts.push_back(raw_out->ref_start[i]);
		out.ref_ends.push_back(raw_out->ref_end[i]);
		out.cigars.emplace_back(raw_out->cigar[i] ? raw_out->cigar[i] : "");
		out.scores.push_back(raw_out->score[i]);
		out.e_values.push_back(raw_out->e_value[i]);
		out.identities.push_back(raw_out->identity[i]);
		out.coverages.push_back(raw_out->coverage[i]);
		out.edit_distances.push_back(raw_out->edit_distance[i]);
	}
}

void SortMeRNAResultBatch::clear() {
	read_ids.clear();
	aligned.clear();
	strands.clear();
	ref_names.clear();
	ref_starts.clear();
	ref_ends.clear();
	cigars.clear();
	scores.clear();
	e_values.clear();
	identities.clear();
	coverages.clear();
	edit_distances.clear();
	segment_indices.clear();
}

void SortMeRNAResultBatch::reserve(size_t n) {
	read_ids.reserve(n);
	aligned.reserve(n);
	strands.reserve(n);
	ref_names.reserve(n);
	ref_starts.reserve(n);
	ref_ends.reserve(n);
	cigars.reserve(n);
	scores.reserve(n);
	e_values.reserve(n);
	identities.reserve(n);
	coverages.reserve(n);
	edit_distances.reserve(n);
	segment_indices.reserve(n);
}

std::string SortMeRNAAligner::version() {
	const char *v = smr_version();
	return v ? std::string(v) : std::string("unknown");
}

} // namespace miint
