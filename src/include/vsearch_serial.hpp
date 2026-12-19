#pragma once

// Single-threaded stand-ins for the vsearch entry points that always start threads,
// and FreeChimeraInfo, the chimera teardown both paths use.
//
// dust_all(), search_batch(), chimera_detect_batch() and cluster_assign_batch()
// each start opt_threads worker threads, even when opt_threads is 1. Where no
// thread can be started (a wasm build without -pthread) that is fatal; in a wasm
// build with -pthread they would start threads, which miint does not do in wasm
// (see kVsearchSerialByDefault in vsearch_utils.hpp). Each stand-in takes the same
// arguments as the function it replaces and does the same work on the calling
// thread, in input order, calling the per-item function each worker calls.
// Wrappers select them through their params' `serial` flag (default:
// kVsearchSerialByDefault in vsearch_utils.hpp). They are built everywhere so the
// native C++ tests (test_VsearchSerial.cpp) can require that they return exactly
// what the threaded functions return.

#include "vsearch_api.h"

#include <cstddef>
#include <cstdint>
#include <memory>

namespace miint {

// The teardown chimera_detect_batch() uses: safe on a ci that was allocated but
// only partly initialized.
inline void FreeChimeraInfo(chimera_info_s *ci) {
	if (ci) {
		chimera_detect_thread_cleanup(ci);
		chimera_info_free(ci);
	}
}

// dust_all(): its workers dust one database sequence at a time.
inline void DustAllSerial(Database &db, Parameters const &parameters) {
	for (uint64_t seqno = 0; seqno < db.getsequencecount(); seqno++) {
		dust(db.mutable_sequence(seqno), parameters);
	}
}

// search_batch(): its workers run each query through their own search session;
// here one session serves every query in turn.
inline void SearchBatchSerial(Parameters const &parameters, Dbindex const &dbindex, Database const &db,
                              View<query_record_s> queries, Span<search_result_s> results, int max_results_per_query,
                              Span<int> result_counts) {
	// search_session_free() also cleans up, so it frees a session that a fatal() left half set up.
	std::unique_ptr<search_session_s, void (*)(search_session_s *)> ss(search_session_alloc(), search_session_free);
	search_session_init(ss.get(), parameters, dbindex, db);
	auto const width = static_cast<size_t>(max_results_per_query);
	for (size_t qi = 0; qi < queries.size(); qi++) {
		result_counts[qi] = search_session_single(ss.get(), queries[qi], results.subspan(qi * width, width));
	}
}

// chimera_detect_batch(): its workers each hold one chimera_info_s and call
// chimera_detect_single() per query; here one serves every query in turn.
inline void ChimeraDetectBatchSerial(Parameters const &parameters, Dbindex const &dbindex, Database const &db,
                                     View<query_record_s> queries, Span<chimera_result_s> results, ChimeraMode mode) {
	if (queries.empty()) {
		return;
	}
	std::unique_ptr<chimera_info_s, void (*)(chimera_info_s *)> ci(chimera_info_alloc(), FreeChimeraInfo);
	chimera_detect_thread_init(ci.get(), parameters, dbindex, db, mode);
	for (size_t qi = 0; qi < queries.size(); qi++) {
		chimera_detect_single(ci.get(), queries[qi], &results[qi]);
	}
}

// cluster_assign_batch(): assigns sequences start_seqno .. start_seqno+results.size()-1
// one at a time, in order, as cluster_assign_single() requires.
inline void ClusterAssignBatchSerial(cluster_session_s *cs, int start_seqno, Span<cluster_result_s> results) {
	for (size_t i = 0; i < results.size(); i++) {
		cluster_assign_single(cs, start_seqno + static_cast<int>(i), &results[i]);
	}
}

} // namespace miint
