#pragma once

#include "vsearch_utils.hpp"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace miint {

// Parameters for global search.
struct SearchParams {
	double id = 0.0;     // minimum identity threshold (0.0-1.0)
	int maxaccepts = 1;  // max accepted hits per query
	int maxrejects = 32; // max rejected targets before stopping
	// vsearch's internal thread pool for search_batch. 0 means "use vsearch's
	// auto-detect" (= all physical cores). Callers normally pass DuckDB's
	// configured thread count so that `SET threads=N` is honored.
	int threads = 0;
	// Run on the calling thread via vsearch_serial.hpp rather than vsearch's
	// thread-pool entry points. Same results; on by default in every wasm build
	// (kVsearchSerialByDefault).
	bool serial = kVsearchSerialByDefault;
};

// Single search hit result.
struct SearchResult {
	std::string query_id;
	std::string target_id;
	double identity = 0.0; // percent identity (0-100)
	int matches = 0;
	int mismatches = 0;
	int gaps = 0;
	int alignment_length = 0;
	int query_length = 0;
	int target_length = 0;
	bool accepted = false;
};

// Wrapper around vsearch's global search library API.
// Delegates all computation to vsearch's battle-tested implementation.
//
// Thread safety:
// - set_database(), create_search_handle(), search_batch(): one thread at a
//   time per wrapper (each opens a session on the wrapper's Parameters, which
//   the session writes)
// - SearchHandle::search(): handles may run on separate threads; do not share
//   one handle across threads
// - separate wrappers share no vsearch state
class VsearchSearchWrapper {
public:
	// Search handle. Wraps a search_session_s, opened on the handle's own copy
	// of the wrapper's Parameters, for per-query search against the wrapper's
	// read-only reference DB. search_batch() instead parallelizes one batch
	// across opt_threads vsearch workers.
	//
	// LIFETIME: Must not outlive the VsearchSearchWrapper that created it.
	class SearchHandle {
	public:
		~SearchHandle();
		SearchHandle(SearchHandle &&) noexcept;
		SearchHandle &operator=(SearchHandle &&) noexcept;

		SearchHandle(const SearchHandle &) = delete;
		SearchHandle &operator=(const SearchHandle &) = delete;

		// Search a single query against the database.
		// Returns 0..maxaccepts results ordered by identity (descending).
		std::vector<SearchResult> search(const std::string &query_label, const std::string &query_sequence,
		                                 int query_size = 1);

	private:
		friend class VsearchSearchWrapper;
		SearchHandle(int maxaccepts);
		struct Impl;
		std::unique_ptr<Impl> impl_;
	};

	explicit VsearchSearchWrapper(const SearchParams &params = SearchParams {});
	~VsearchSearchWrapper();

	VsearchSearchWrapper(const VsearchSearchWrapper &) = delete;
	VsearchSearchWrapper &operator=(const VsearchSearchWrapper &) = delete;
	VsearchSearchWrapper(VsearchSearchWrapper &&) noexcept;
	VsearchSearchWrapper &operator=(VsearchSearchWrapper &&) noexcept;

	// Load reference sequences into the wrapper's DB, apply DUST masking and
	// build the full k-mer index. After this, call search_batch(), or create a
	// SearchHandle for per-query search.
	void set_database(const std::vector<std::string> &labels, const std::vector<std::string> &sequences);

	// Create a search handle. Must be called AFTER set_database().
	SearchHandle create_search_handle();

	// Search a batch of queries using vsearch's internal thread pool.
	// Internally parallelizes across opt_threads. Results are appended to output.
	// Must be called AFTER set_database(). Not thread-safe — call from one thread.
	void search_batch(const std::vector<std::string> &query_labels, const std::vector<std::string> &query_sequences,
	                  std::vector<SearchResult> &output);

private:
	SearchParams params_;

	struct VsearchState;
	std::unique_ptr<VsearchState> state_;
};

} // namespace miint
