// VsearchSearchWrapper: bridges vsearch's global search library API
// to the miint DuckDB extension's table function interface.
//
// vsearch (BSD-2-Clause) provides usearch_global with SIMD-optimized
// Needleman-Wunsch alignment, DUST masking, and k-mer candidate search.
// This wrapper owns one vsearch configuration, database and index, and
// converts results to miint's SearchResult format.
//
// Lifecycle (from vsearch_api.h); every vsearch call runs inside a
// VsearchSession (RunInVsearchSession):
//   1. Parameters: set the overrides (wordlength, id, maxaccepts, maxrejects, threads)
//   2. db.init / db.add / dust_all          — load reference DB
//   3. dbindex.prepare / add_all_sequences  — build k-mer index
//   4. search_batch, or per handle:
//      search_session_init / search_session_single / search_session_free
//   5. Database and Dbindex free themselves with the wrapper
//
// Session serialization: vsearch uses ~200 global opt_* variables.
// vsearch_init_defaults() acquires a process-wide session mutex that
// blocks until vsearch_session_end() releases it. This means only one
// vsearch-backed operation (search, chimera, cluster) can be active at
// a time across all DuckDB queries. A second search_sequences_vsearch() call
// will block until the first completes.

#include "VsearchSearchWrapper.hpp"
#include "vsearch_utils.hpp"

#include "vsearch_internal.hpp"
#include "vsearch_serial.hpp"

namespace miint {

// ============================================================================
// SearchHandle — per-thread search state
// ============================================================================

struct VsearchSearchWrapper::SearchHandle::Impl {
	// This handle's own copy of the wrapper's Parameters: its session is opened
	// on it and ss refers to it, so handles on different threads share nothing
	// that a session writes.
	Parameters params;
	const Database *db = nullptr;
	search_session_s *ss = nullptr;
	bool initialized = false;
	int maxaccepts = 1;
	std::vector<search_result_s> result_buf;

	Impl(int max_accepts) : maxaccepts(max_accepts), result_buf(max_accepts) {
	}

	~Impl() {
		// search_session_free() also runs search_session_cleanup().
		search_session_free(ss);
	}
	Impl(const Impl &) = delete;
	Impl &operator=(const Impl &) = delete;
};

VsearchSearchWrapper::SearchHandle::SearchHandle(int maxaccepts) : impl_(std::make_unique<Impl>(maxaccepts)) {
}

VsearchSearchWrapper::SearchHandle::~SearchHandle() = default;
VsearchSearchWrapper::SearchHandle::SearchHandle(SearchHandle &&) noexcept = default;
VsearchSearchWrapper::SearchHandle &VsearchSearchWrapper::SearchHandle::operator=(SearchHandle &&) noexcept = default;

static SearchResult ToSearchResult(const std::string &query_label, const search_result_s &r, const Database &db) {
	SearchResult sr;
	sr.query_id = query_label;
	sr.target_id = db.getheader(r.target);
	sr.identity = r.id;
	sr.matches = r.matches;
	sr.mismatches = r.mismatches;
	sr.gaps = r.gaps;
	sr.alignment_length = r.alignment_length;
	sr.query_length = r.query_length;
	sr.target_length = r.target_length;
	sr.accepted = r.accepted;
	return sr;
}

std::vector<SearchResult> VsearchSearchWrapper::SearchHandle::search(const std::string &query_label,
                                                                     const std::string &query_sequence,
                                                                     int query_size) {
	if (!impl_ || !impl_->initialized) {
		throw std::runtime_error("SearchHandle::search called on uninitialized handle");
	}

	validate_label_length(query_label, "search");

	if (query_sequence.empty()) {
		return {};
	}

	auto seq = normalize_rna(query_sequence);
	query_record_s const query {View<char>(query_label.data(), query_label.size()), View<char>(seq.data(), seq.size()),
	                            query_size};

	int const result_count = RunInVsearchSession(impl_->params, [&] {
		return search_session_single(impl_->ss, query,
		                             Span<search_result_s>(impl_->result_buf.data(), impl_->result_buf.size()));
	});

	std::vector<SearchResult> results;
	results.reserve(result_count);
	for (int i = 0; i < result_count; i++) {
		results.push_back(ToSearchResult(query_label, impl_->result_buf[i], *impl_->db));
	}

	return results;
}

// ============================================================================
// VsearchState — the wrapper's vsearch configuration, database and index
// ============================================================================

// Never moved (the wrapper holds it by pointer): the search sessions hold
// references to all three members.
struct VsearchSearchWrapper::VsearchState {
	Parameters params;
	Database db;
	Dbindex dbindex;
};

// ============================================================================
// VsearchSearchWrapper — public API
// ============================================================================

VsearchSearchWrapper::VsearchSearchWrapper(const SearchParams &params) : params_(params) {
}

VsearchSearchWrapper::~VsearchSearchWrapper() = default;

VsearchSearchWrapper::VsearchSearchWrapper(VsearchSearchWrapper &&other) noexcept
    : params_(other.params_), state_(std::move(other.state_)) {
}

VsearchSearchWrapper &VsearchSearchWrapper::operator=(VsearchSearchWrapper &&other) noexcept {
	if (this != &other) {
		state_.reset();
		params_ = other.params_;
		state_ = std::move(other.state_);
	}
	return *this;
}

void VsearchSearchWrapper::set_database(const std::vector<std::string> &labels,
                                        const std::vector<std::string> &sequences) {
	if (labels.empty()) {
		throw std::runtime_error("Reference database is empty");
	}
	if (labels.size() != sequences.size()) {
		throw std::runtime_error("Labels and sequences must have the same size");
	}

	// Release previous state if re-initializing.
	state_.reset();

	auto state = std::make_unique<VsearchState>();
	auto &p = state->params;

	// opt_wordlength MUST be set explicitly: the session's fixups resolve
	// opt_minwordmatches from it before they default it.
	p.opt_wordlength = 8;
	p.opt_id = params_.id;
	p.opt_maxaccepts = params_.maxaccepts;
	p.opt_maxrejects = params_.maxrejects;
	// 0 lets the fixups pick the available cores.
	if (params_.threads > 0) {
		p.opt_threads = params_.threads;
	}

	RunInVsearchSession(p, [&] {
		state->db.init();
		for (size_t i = 0; i < labels.size(); i++) {
			validate_label_length(labels[i], "set_database");
			auto seq = normalize_rna(sequences[i]);
			state->db.add(false,
			              SeqRecord {View<char>(labels[i].data(), labels[i].size()), View<char>(seq.data(), seq.size()),
			                         View<char>()},
			              1);
		}

		// DUST masking + k-mer index
		(params_.serial ? DustAllSerial : dust_all)(state->db, p);
		state->dbindex.prepare(p.opt_dbmask, state->db, p);
		state->dbindex.add_all_sequences(p.opt_dbmask, state->db, p);
	});

	state_ = std::move(state);
}

VsearchSearchWrapper::SearchHandle VsearchSearchWrapper::create_search_handle() {
	if (!state_) {
		throw std::runtime_error("create_search_handle called before set_database");
	}

	SearchHandle handle(params_.maxaccepts);
	auto &impl = *handle.impl_;
	impl.params = state_->params;
	impl.db = &state_->db;
	impl.ss = search_session_alloc();
	RunInVsearchSession(impl.params, [&] { search_session_init(impl.ss, impl.params, state_->dbindex, state_->db); });
	impl.initialized = true;
	return handle;
}

void VsearchSearchWrapper::search_batch(const std::vector<std::string> &query_labels,
                                        const std::vector<std::string> &query_sequences,
                                        std::vector<SearchResult> &output) {
	if (!state_) {
		throw std::runtime_error("search_batch called before set_database");
	}

	VsearchQueryBatch batch(query_labels, query_sequences);
	auto const count = batch.records.size();
	if (count == 0) {
		return;
	}
	int max_results = params_.maxaccepts;

	std::vector<search_result_s> raw_results(count * max_results);
	std::vector<int> result_counts(count);

	RunInVsearchSession(state_->params, [&] {
		(params_.serial ? SearchBatchSerial
		                : ::search_batch)(state_->params, state_->dbindex, state_->db, batch.view(),
		                                  Span<search_result_s>(raw_results.data(), raw_results.size()), max_results,
		                                  Span<int>(result_counts.data(), result_counts.size()));
	});

	for (size_t qi = 0; qi < count; qi++) {
		const auto &query_label = query_labels[batch.input_index[qi]];
		for (int hi = 0; hi < result_counts[qi]; hi++) {
			output.push_back(ToSearchResult(query_label, raw_results[qi * max_results + hi], state_->db));
		}
	}
}

} // namespace miint
