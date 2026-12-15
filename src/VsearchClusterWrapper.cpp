// VsearchClusterWrapper: bridges vsearch's greedy clustering library API
// to the miint DuckDB extension.
//
// vsearch (BSD-2-Clause) provides incremental greedy clustering with
// SIMD-optimized Needleman-Wunsch alignment and k-mer candidate search.
// This wrapper owns one vsearch configuration, database and index, and
// converts results to miint's ClusterResult format.
//
// Lifecycle; every vsearch call runs inside a VsearchSession
// (RunInVsearchSession):
//   1. Parameters: set the overrides (id, strand, wordlength, threads)
//   2. db.init / db.add / dust_all          — load sequences
//   3. dbindex.prepare                      — allocate index (empty)
//   4. cluster_session_alloc + init         — allocate clustering state
//   5. cluster_assign_batch                 — assignment in input order
//   6. cluster_session_cleanup + free       — teardown clustering
//   7. Database and Dbindex free themselves with the wrapper
//
// Centroids are indexed incrementally by vsearch during step 5 — do NOT
// call dbindex.add_all_sequences().

#include "VsearchClusterWrapper.hpp"
#include "vsearch_utils.hpp"

#include "vsearch_internal.hpp"
#include "vsearch_serial.hpp"

namespace miint {

// ============================================================================
// VsearchState — the wrapper's vsearch configuration, database and index
// ============================================================================

// Never moved (the wrapper holds it by pointer): a clustering session holds
// references to the first three members.
struct VsearchClusterWrapper::VsearchState {
	Parameters params;
	Database db;
	Dbindex dbindex;
	int sequence_count = 0;

	// Stored labels for mapping seqno -> read_id in results.
	std::vector<std::string> labels;
};

// ============================================================================
// VsearchClusterWrapper — public API
// ============================================================================

VsearchClusterWrapper::VsearchClusterWrapper(const ClusterParams &params) : params_(params) {
}

VsearchClusterWrapper::~VsearchClusterWrapper() = default;

VsearchClusterWrapper::VsearchClusterWrapper(VsearchClusterWrapper &&other) noexcept
    : params_(other.params_), state_(std::move(other.state_)) {
}

VsearchClusterWrapper &VsearchClusterWrapper::operator=(VsearchClusterWrapper &&other) noexcept {
	if (this != &other) {
		state_.reset();
		params_ = other.params_;
		state_ = std::move(other.state_);
	}
	return *this;
}

void VsearchClusterWrapper::set_sequences(const std::vector<std::string> &labels,
                                          const std::vector<std::string> &sequences) {
	if (labels.empty()) {
		throw std::runtime_error("Input sequence set is empty");
	}
	if (labels.size() != sequences.size()) {
		throw std::runtime_error("Labels and sequences must have the same size");
	}

	// Release previous state if re-initializing.
	state_.reset();

	auto state = std::make_unique<VsearchState>();
	auto &p = state->params;

	p.opt_wordlength = 8;
	p.opt_id = params_.id;
	// A bool now (true = both strands); assigning the 1/2 int would make 'plus' search both.
	p.opt_strand = params_.strand == 2;
	p.opt_maxaccepts = 1;
	p.opt_maxrejects = 32;
	// 0 lets the fixups pick the available cores.
	if (params_.threads > 0) {
		p.opt_threads = params_.threads;
	}

	RunInVsearchSession(p, [&] {
		state->db.init();
		state->labels.reserve(labels.size());
		for (size_t i = 0; i < labels.size(); i++) {
			auto seq = normalize_rna(sequences[i]);
			state->db.add(false,
			              SeqRecord {View<char>(labels[i].data(), labels[i].size()), View<char>(seq.data(), seq.size()),
			                         View<char>()},
			              1);
			state->labels.push_back(labels[i]);
		}

		// DUST masking
		(params_.serial ? DustAllSerial : dust_all)(state->db, p);

		// Prepare k-mer index (empty — centroids indexed incrementally)
		state->dbindex.prepare(p.opt_dbmask, state->db, p);
	});

	state->sequence_count = static_cast<int>(labels.size());
	state_ = std::move(state);
}

std::vector<ClusterResult> VsearchClusterWrapper::cluster_all() {
	if (!state_) {
		throw std::runtime_error("cluster_all called before set_sequences");
	}

	std::vector<cluster_result_s> raw_results(state_->sequence_count);
	RunInVsearchSession(state_->params, [&] {
		// cluster_session_cleanup() is safe on a session that a fatal() left half set up.
		auto teardown = [](cluster_session_s *cs) {
			cluster_session_cleanup(cs);
			cluster_session_free(cs);
		};
		std::unique_ptr<cluster_session_s, decltype(teardown)> cs(cluster_session_alloc(), teardown);
		cluster_session_init(cs.get(), state_->params, state_->dbindex, state_->db);

		// Assign sequences to clusters using batch API
		// (internally parallelizes search across opt_threads)
		(params_.serial ? ClusterAssignBatchSerial : cluster_assign_batch)(
		    cs.get(), 0, Span<cluster_result_s>(raw_results.data(), raw_results.size()));
	});

	std::vector<ClusterResult> results;
	results.reserve(state_->sequence_count);
	for (int i = 0; i < state_->sequence_count; i++) {
		auto &raw = raw_results[i];
		ClusterResult cr;
		cr.read_id = state_->labels[i];
		cr.is_centroid = raw.is_centroid;
		cr.cluster_id = raw.cluster_id;
		// By index: centroid_label is cut at 1023 characters.
		cr.centroid_id = state_->labels[raw.centroid_seqno];
		cr.identity = raw.identity;
		cr.cigar = raw.cigar.data();
		cr.cigar_truncated = raw.cigar_truncated;
		results.push_back(std::move(cr));
	}

	return results;
}

} // namespace miint
