#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

struct smr_context;
struct smr_index;

namespace miint {

struct AlignmentSubject; // Minimap2Aligner.hpp

struct SortMeRNAConfig {
	int32_t num_threads = 0;
	int32_t match = 2;
	int32_t mismatch = -3;
	int32_t gap_open = 5;
	int32_t gap_ext = 2;
	int32_t score_N = -3;
	// A hit with a larger e-value is reported unaligned; negative keeps every
	// hit.
	double evalue = -1.0;
	uint32_t seed_win_len = 18;
	uint32_t num_alignments = 1;
	bool best = true;
	bool paired = false;
	bool forward_only = false;
	bool reverse_only = false;
	bool full_search = false;
	// A directory built by build_index, holding a reference FASTA and its
	// index, or empty to build the index per call. The directory is only read
	// and the call writes nothing anywhere (smr_config_t.index_dir).
	std::string index_dir;
};

// Minimal SoA query container. Phase 3 adapters map SequenceRecordBatch → this.
// For paired-end, sequences2 must be the same length as sequences.
struct SortMeRNAQueryBatch {
	std::vector<std::string> read_ids;
	std::vector<std::string> sequences;
	std::vector<std::string> sequences2;

	size_t size() const {
		return read_ids.size();
	}
	bool empty() const {
		return read_ids.empty();
	}
	bool is_paired() const {
		return !sequences2.empty();
	}
};

// SoA result container. Parallel to SmrOutput but with C++ strings and the
// caller-supplied read_id written back by position (no library strdup kept).
// For paired-end, each input row produces two result rows with segment_idx
// 0 (fwd) and 1 (rev).
struct SortMeRNAResultBatch {
	std::vector<std::string> read_ids;
	std::vector<int32_t> aligned;       // 1 or 0
	std::vector<int32_t> strands;       // 1=fwd, 0=rc, -1=unaligned
	std::vector<std::string> ref_names; // "" if unaligned
	std::vector<int32_t> ref_starts;    // 1-based, 0 if unaligned
	std::vector<int32_t> ref_ends;      // 1-based, 0 if unaligned
	std::vector<std::string> cigars;    // "" if unaligned
	std::vector<int32_t> scores;        // -1 if unaligned
	std::vector<double> e_values;
	std::vector<double> identities;       // 0-100
	std::vector<double> coverages;        // 0-100
	std::vector<int32_t> edit_distances;  // -1 if unaligned
	std::vector<int32_t> segment_indices; // 0=single/fwd, 1=rev

	size_t size() const {
		return read_ids.size();
	}
	bool empty() const {
		return read_ids.empty();
	}
	void clear();
	void reserve(size_t n);
};

class SortMeRNAAligner {
public:
	// Index one FASTA file. The library refuses more than one: a handle holds a
	// single index. cfg.index_dir must be empty.
	SortMeRNAAligner(const SortMeRNAConfig &cfg, const std::vector<std::string> &ref_paths);
	// Load the index in cfg.index_dir, against the reference it holds.
	explicit SortMeRNAAligner(const SortMeRNAConfig &cfg);
	// Index reference sequences held in memory; each read_id is reported as the
	// ref_name of its hits. The library copies them during the call.
	SortMeRNAAligner(const SortMeRNAConfig &cfg, const std::vector<AlignmentSubject> &refs);
	~SortMeRNAAligner();

	SortMeRNAAligner(const SortMeRNAAligner &) = delete;
	SortMeRNAAligner &operator=(const SortMeRNAAligner &) = delete;

	// Align a sub-batch of queries and append results to `out`. Thread-safety:
	// sortmerna's g_run_mutex serialises concurrent callers; the wrapper adds
	// no additional synchronisation.
	void align(const SortMeRNAQueryBatch &queries, SortMeRNAResultBatch &out);

	static std::string version();

	// Copy ref_path into index_dir (created if missing; it must be empty) and
	// build its index there, with cfg.seed_win_len, for
	// SortMeRNAConfig::index_dir. Writes only there, and on failure removes
	// what it wrote, index_dir included if it created it. Returns the path prefix of the index files.
	static std::string build_index(const SortMeRNAConfig &cfg, const std::string &ref_path,
	                               const std::string &index_dir);

	// The reference FASTA in an index directory: its one regular, non-hidden
	// file that is not an index file. Throws if there is none or more than one.
	static std::string index_reference(const std::string &index_dir);

private:
	// Create ctx_ from cfg; throws if the library returns no context.
	void create_context(const SortMeRNAConfig &cfg);
	// Keep the handle an smr_index_load* call returned, or, if it is NULL,
	// throw with the library's error. `loader` names the call.
	void adopt_index(smr_index *idx, const char *loader);

	struct ContextDeleter {
		void operator()(smr_context *ctx) const noexcept;
	};
	struct IndexDeleter {
		void operator()(smr_index *idx) const noexcept;
	};
	// The context points into this; declared first so it outlives ctx_.
	std::string index_dir_;
	// Owned from the moment they are set, so a constructor that throws still
	// frees them. idx_ is declared after ctx_ so it is freed first: the
	// context must outlive the index (smr_api.h).
	std::unique_ptr<smr_context, ContextDeleter> ctx_;
	std::unique_ptr<smr_index, IndexDeleter> idx_;
	bool paired_ = false;
	double evalue_ = -1.0;
};

} // namespace miint
