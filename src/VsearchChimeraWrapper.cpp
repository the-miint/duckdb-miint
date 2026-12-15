// VsearchChimeraWrapper: bridges vsearch's chimera detection library API
// to the miint DuckDB extension's table function interface.
//
// vsearch (BSD-2-Clause) provides the UCHIME algorithm with SIMD-optimized
// Needleman-Wunsch alignment, DUST masking, k-mer candidate search, and
// parent selection. This wrapper owns one vsearch configuration, database
// and index, and converts results to miint's UchimeResult format.
//
// Lifecycle (from vsearch_api.h); every vsearch call runs inside a
// VsearchSession (RunInVsearchSession):
//   1. Parameters: set the overrides
//   2. db.init / db.add / dust_all          — load the sequences
//   3. dbindex.prepare (+ add_all_sequences in reference mode)
//   4. reference mode: chimera_detect_batch, or per handle
//      chimera_detect_thread_init / chimera_detect_single;
//      de novo: one chimera_info_s, chimera_detect_single and
//      dbindex.add_sequence per query
//   5. chimera_detect_thread_cleanup / chimera_info_free; Database and
//      Dbindex free themselves with the wrapper

#include "VsearchChimeraWrapper.hpp"
#include "vsearch_utils.hpp"

#include "vsearch_internal.hpp"
#include "vsearch_serial.hpp"

#include <stdexcept>

namespace miint {

// The teardown chimera_detect_batch() uses: safe on a ci that was allocated but
// only partly initialized.
static void FreeChimeraInfo(chimera_info_s *ci) {
	if (ci) {
		chimera_detect_thread_cleanup(ci);
		chimera_info_free(ci);
	}
}

// The row of a query that vsearch is not asked about: no parents, score 0, 'N'.
static UchimeResult NonChimericRow(const std::string &query_label) {
	UchimeResult result;
	result.query_label = query_label;
	return result;
}

// ============================================================================
// DetectHandle — per-thread chimera detection state
// ============================================================================

struct VsearchChimeraWrapper::DetectHandle::Impl {
	// This handle's own copy of the wrapper's Parameters: its session is opened
	// on it and ci refers to it, so handles on different threads share nothing
	// that a session writes.
	Parameters params;
	chimera_info_s *ci = nullptr;
	bool initialized = false;

	Impl() = default;

	~Impl() {
		FreeChimeraInfo(ci);
	}
	Impl(const Impl &) = delete;
	Impl &operator=(const Impl &) = delete;
};

VsearchChimeraWrapper::DetectHandle::DetectHandle() : impl_(std::make_unique<Impl>()) {
}

VsearchChimeraWrapper::DetectHandle::~DetectHandle() = default;
VsearchChimeraWrapper::DetectHandle::DetectHandle(DetectHandle &&) noexcept = default;
VsearchChimeraWrapper::DetectHandle &VsearchChimeraWrapper::DetectHandle::operator=(DetectHandle &&) noexcept = default;

UchimeResult VsearchChimeraWrapper::DetectHandle::detect(const std::string &query_label,
                                                         const std::string &query_sequence) {
	if (!impl_ || !impl_->initialized) {
		throw std::logic_error("DetectHandle::detect called on uninitialized handle");
	}

	validate_label_length(query_label, "detect");

	// vsearch fatals on an empty query.
	if (query_sequence.empty()) {
		return NonChimericRow(query_label);
	}

	auto seq = normalize_rna(query_sequence);

	chimera_result_s vsearch_result {};
	RunInVsearchSession(impl_->params, [&] {
		chimera_detect_single(impl_->ci,
		                      query_record_s {View<char>(query_label.data(), query_label.size()),
		                                      View<char>(seq.data(), seq.size()), 1}, // abundance = 1 for uchime_ref
		                      &vsearch_result);
	});

	return convert_result(&vsearch_result, query_label);
}

// ============================================================================
// VsearchState — the wrapper's vsearch configuration, database and index
// ============================================================================

// Never moved (the wrapper holds it by pointer): the chimera_info_s, here and in
// the handles, holds references to the first three members.
struct VsearchChimeraWrapper::VsearchState {
	Parameters params;
	Database db;
	Dbindex dbindex;
	ChimeraMode mode = ChimeraMode::uchime_ref;
	// De novo only: the one chimera_info_s, set up by prepare_denovo.
	chimera_info_s *ci = nullptr;

	VsearchState() = default;

	~VsearchState() {
		FreeChimeraInfo(ci);
	}

	VsearchState(const VsearchState &) = delete;
	VsearchState &operator=(const VsearchState &) = delete;
};

// ============================================================================
// VsearchChimeraWrapper — public API
// ============================================================================

VsearchChimeraWrapper::VsearchChimeraWrapper(const UchimeParams &params) : params_(params) {
	// No vsearch state allocated here; set_reference() / prepare_denovo() build it.
}

VsearchChimeraWrapper::~VsearchChimeraWrapper() {
	// VsearchState destructor handles all cleanup in correct order.
	// If state_ is null (never initialized, or moved-from), this is a no-op.
}

VsearchChimeraWrapper::VsearchChimeraWrapper(VsearchChimeraWrapper &&other) noexcept
    : params_(other.params_), ref_labels_(std::move(other.ref_labels_)),
      ref_sequences_(std::move(other.ref_sequences_)), ref_abundances_(std::move(other.ref_abundances_)),
      state_(std::move(other.state_)) {
	// other.state_ is now nullptr — its destructor is a no-op.
}

VsearchChimeraWrapper &VsearchChimeraWrapper::operator=(VsearchChimeraWrapper &&other) noexcept {
	if (this != &other) {
		state_.reset();

		params_ = other.params_;
		ref_labels_ = std::move(other.ref_labels_);
		ref_sequences_ = std::move(other.ref_sequences_);
		ref_abundances_ = std::move(other.ref_abundances_);
		state_ = std::move(other.state_);
	}
	return *this;
}

std::unique_ptr<VsearchChimeraWrapper::VsearchState> VsearchChimeraWrapper::new_state(bool denovo) const {
	auto state = std::make_unique<VsearchState>();
	state->mode = denovo ? ChimeraMode::uchime_denovo : ChimeraMode::uchime_ref;

	auto &p = state->params;
	// opt_wordlength MUST be set explicitly: the session's fixups resolve
	// opt_minwordmatches from it before they default it.
	p.opt_wordlength = 8;
	p.opt_minh = params_.minh;
	p.opt_xn = params_.xn;
	p.opt_dn = params_.dn;
	p.opt_mindiv = params_.mindiv;
	p.opt_mindiffs = params_.mindiffs;
	// De novo is sequential by construction in our caller (one detect_denovo
	// per query, then index_sequence) — clamp to 1 so vsearch internals don't
	// over-allocate. Reference mode passes the user/DuckDB thread count through
	// to chimera_detect_batch's internal pool; 0 lets the fixups pick the
	// available cores. abskew is read in de novo mode only.
	if (denovo) {
		p.opt_abskew = params_.abskew;
		p.opt_threads = 1;
	} else if (params_.threads > 0) {
		p.opt_threads = params_.threads;
	}
	return state;
}

static void LoadSequencesIntoDb(Database &db, const std::vector<std::string> &labels,
                                const std::vector<std::string> &sequences, const std::vector<int64_t> &abundances) {
	db.init();
	for (size_t i = 0; i < labels.size(); i++) {
		validate_label_length(labels[i], "chimera detection");
		auto seq = normalize_rna(sequences[i]);
		int64_t abund = i < abundances.size() ? abundances[i] : 1;
		db.add(false,
		       SeqRecord {View<char>(labels[i].data(), labels[i].size()), View<char>(seq.data(), seq.size()),
		                  View<char>()},
		       abund);
	}
}

void VsearchChimeraWrapper::set_reference(const std::vector<std::string> &labels,
                                          const std::vector<std::string> &sequences) {
	ref_labels_ = labels;
	ref_sequences_ = sequences;
	ref_abundances_.assign(sequences.size(), 1);

	// Release previous state if re-initializing.
	state_.reset();

	auto state = new_state(false);
	auto &p = state->params;
	RunInVsearchSession(p, [&] {
		LoadSequencesIntoDb(state->db, labels, sequences, ref_abundances_);
		(params_.serial ? DustAllSerial : dust_all)(state->db, p);
		state->dbindex.prepare(p.opt_dbmask, state->db, p);
		state->dbindex.add_all_sequences(p.opt_dbmask, state->db, p);
	});
	state_ = std::move(state);

	// Callers use ONE of detect_batch() (one chimera_info_s per worker, set up
	// and torn down by each call) or create_detect_handle() (one per handle).
}

void VsearchChimeraWrapper::prepare_denovo(const std::vector<std::string> &labels,
                                           const std::vector<std::string> &sequences,
                                           const std::vector<int64_t> &abundances) {
	ref_labels_ = labels;
	ref_sequences_ = sequences;
	ref_abundances_ = abundances;

	state_.reset();

	auto state = new_state(true);
	auto &p = state->params;
	RunInVsearchSession(p, [&] {
		LoadSequencesIntoDb(state->db, labels, sequences, abundances);
		(params_.serial ? DustAllSerial : dust_all)(state->db, p);
		state->dbindex.prepare(p.opt_dbmask, state->db, p);
		// De novo: do NOT index all sequences — caller indexes incrementally.

		state->ci = chimera_info_alloc();
		chimera_detect_thread_init(state->ci, p, state->dbindex, state->db, state->mode);
	});
	state_ = std::move(state);
}

VsearchChimeraWrapper::DetectHandle VsearchChimeraWrapper::create_detect_handle() {
	if (!state_) {
		throw std::logic_error("create_detect_handle called before set_reference/prepare_denovo");
	}

	DetectHandle handle;
	auto &impl = *handle.impl_;
	impl.params = state_->params;
	impl.ci = chimera_info_alloc();
	RunInVsearchSession(impl.params, [&] {
		chimera_detect_thread_init(impl.ci, impl.params, state_->dbindex, state_->db, state_->mode);
	});
	impl.initialized = true;
	return handle;
}

void VsearchChimeraWrapper::index_sequence(uint64_t seqno) {
	if (!state_) {
		throw std::logic_error("index_sequence called before prepare_denovo");
	}
	RunInVsearchSession(state_->params, [&] {
		state_->dbindex.add_sequence(static_cast<unsigned int>(seqno), state_->params.opt_dbmask, state_->db);
	});
}

UchimeResult VsearchChimeraWrapper::convert_result(const void *vsearch_result_ptr, const std::string &fallback_label) {
	const auto *r = static_cast<const chimera_result_s *>(vsearch_result_ptr);

	// STOPGAP for upstream vsearch bug: chimera_detect_single only writes the
	// result struct on Status::no_parents / low_score / suspicious / chimeric.
	// On Status::no_alignment (eval_parents finds best_h < 0) it leaves the
	// zeroed state intact, so flag is '\0' and query_label is empty. Treat
	// that case as a non-chimeric ('N') row using the input label. Remove this
	// fallback once vsearch fixes chimera_detect_single — see
	// localdocs/BUG-vsearch-chimera-detect-single-no-alignment.md.
	const bool unfilled = (r->flag == '\0');
	const char effective_flag = unfilled ? 'N' : r->flag;

	UchimeResult result;
	result.score = r->score;
	result.query_label = unfilled ? fallback_label : std::string(r->query_label.data());
	result.flag = std::string(1, effective_flag);

	if (effective_flag == 'N') {
		return result;
	}

	result.parent_a_label = r->parent_a_label.data();
	result.parent_b_label = r->parent_b_label.data();
	result.closest_parent_label = r->closest_parent_label.data();
	result.id_query_model = r->id_query_model;
	result.id_query_a = r->id_query_a;
	result.id_query_b = r->id_query_b;
	result.id_a_b = r->id_a_b;
	result.id_query_top = r->id_query_top;
	result.left_yes = r->left_yes;
	result.left_no = r->left_no;
	result.left_abstain = r->left_abstain;
	result.right_yes = r->right_yes;
	result.right_no = r->right_no;
	result.right_abstain = r->right_abstain;
	result.divergence = r->divergence;

	return result;
}

void VsearchChimeraWrapper::detect_batch(const std::vector<std::string> &query_labels,
                                         const std::vector<std::string> &query_sequences,
                                         std::vector<UchimeResult> &output) {
	if (!state_) {
		throw std::logic_error("detect_batch called before set_reference");
	}

	// The batch leaves out empty queries, which vsearch fatals on.
	VsearchQueryBatch batch(query_labels, query_sequences);
	std::vector<chimera_result_s> raw_results(batch.records.size());

	if (!batch.records.empty()) {
		RunInVsearchSession(state_->params, [&] {
			(params_.serial ? ChimeraDetectBatchSerial : chimera_detect_batch)(
			    state_->params, state_->dbindex, state_->db, batch.view(),
			    Span<chimera_result_s>(raw_results.data(), raw_results.size()), state_->mode);
		});
	}

	size_t k = 0;
	for (size_t i = 0; i < query_labels.size(); i++) {
		if (k < batch.input_index.size() && batch.input_index[k] == i) {
			output.push_back(convert_result(&raw_results[k], query_labels[i]));
			k++;
		} else {
			output.push_back(NonChimericRow(query_labels[i]));
		}
	}
}

UchimeResult VsearchChimeraWrapper::detect_denovo(const std::string &query_label, const std::string &query_sequence,
                                                  int64_t query_abundance) {
	if (!state_ || !state_->ci) {
		throw std::logic_error("detect_denovo called before prepare_denovo");
	}

	validate_label_length(query_label, "detect_denovo");

	auto seq = normalize_rna(query_sequence);

	chimera_result_s vsearch_result {};
	RunInVsearchSession(state_->params, [&] {
		chimera_detect_single(state_->ci,
		                      query_record_s {View<char>(query_label.data(), query_label.size()),
		                                      View<char>(seq.data(), seq.size()), query_abundance},
		                      &vsearch_result);
	});

	return convert_result(&vsearch_result, query_label);
}

} // namespace miint
