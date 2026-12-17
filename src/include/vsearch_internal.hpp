#pragma once

// What the vsearch wrappers share that needs vsearch's own headers. The public
// wrapper headers, which the DuckDB layer includes, stay free of them.

#include "vsearch_api.h"
#include "vsearch_serial.hpp"
#include "vsearch_utils.hpp"

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace miint {

// Runs fn inside a VsearchSession opened on params, and rethrows a VsearchError
// as std::runtime_error carrying vsearch's message.
//
// A VsearchSession makes vsearch's fatal() throw VsearchError on the thread that
// opened it, instead of ending the process. VsearchError does not derive from
// std::exception, so DuckDB would report it without its message; the DuckDB layer
// turns the std::runtime_error into an InvalidInputException.
//
// The session lives on the stack for one call and is never stored: its mode is
// per thread, and DuckDB may run one query's calls on different threads. Opening
// it runs vsearch's parameter fixups on params, which are idempotent, so the same
// Parameters can be opened again for every call; it writes params, so a
// Parameters must not be opened on one thread while another reads it. Only
// fatal() on this thread throws: a fatal() in a worker thread that a *_batch call
// starts still ends the process.
template <class FN>
auto RunInVsearchSession(Parameters &params, FN &&fn) -> decltype(fn()) {
	try {
		// vsearch 2.32.0's VsearchSession switches the thread to throwing before it
		// checks params, and a constructor that throws never runs the destructor that
		// switches it back. The outer session, on parameters whose check cannot fail,
		// switches it back on the way out (torognes/vsearch fixed the constructor in
		// v2.33.0, 5dd9bf9a). opt_threads = 1 spares its fixups counting the
		// available cores on every call.
		Parameters outer_params;
		outer_params.opt_threads = 1;
		VsearchSession const outer(outer_params);
		VsearchSession const session(params);
		return fn();
	} catch (const VsearchError &e) {
		throw std::runtime_error(e.message);
	}
}

// Fills db with the sequences, RNA-normalized, each with its abundance from
// abundances, or 1 past its end. labels and sequences have the same length. Run
// inside a session: db.add can fatal().
inline void LoadVsearchDatabase(Database &db, const std::vector<std::string> &labels,
                                const std::vector<std::string> &sequences,
                                const std::vector<int64_t> &abundances = {}) {
	db.init();
	for (size_t i = 0; i < labels.size(); i++) {
		auto seq = normalize_rna(sequences[i]);
		int64_t const abundance = i < abundances.size() ? abundances[i] : 1;
		db.add(false,
		       SeqRecord {View<char>(labels[i].data(), labels[i].size()), View<char>(seq.data(), seq.size()),
		                  View<char>()},
		       abundance);
	}
}

// DUST-masks every sequence of db, then puts every sequence in dbindex: what
// search and reference-mode chimera detection search against.
inline void MaskAndIndexDatabase(Database &db, Dbindex &dbindex, Parameters const &params, bool serial) {
	(serial ? DustAllSerial : dust_all)(db, params);
	dbindex.prepare(params.opt_dbmask, db, params);
	dbindex.add_all_sequences(params.opt_dbmask, db, params);
}

// One chunk's queries as vsearch's batch functions take them, without the empty
// sequences: chimera_detect_single fatals on one, and an empty query has nothing
// to search. input_index[k] is the position in the chunk of records[k]. Owns the
// RNA-normalized sequences the records point into; the records point into the
// caller's labels too, which must outlive the batch.
struct VsearchQueryBatch {
	std::vector<std::string> sequences;
	std::vector<query_record_s> records;
	std::vector<size_t> input_index;

	VsearchQueryBatch(const std::vector<std::string> &labels, const std::vector<std::string> &seqs) {
		input_index.reserve(seqs.size());
		sequences.reserve(seqs.size());
		for (size_t i = 0; i < seqs.size(); i++) {
			if (!seqs[i].empty()) {
				input_index.push_back(i);
				sequences.push_back(normalize_rna(seqs[i]));
			}
		}
		// Built after sequences is complete, so no reallocation moves what they point at.
		records.reserve(sequences.size());
		for (size_t k = 0; k < sequences.size(); k++) {
			const auto &label = labels[input_index[k]];
			records.push_back(query_record_s {View<char>(label.data(), label.size()),
			                                  View<char>(sequences[k].data(), sequences[k].size()), 1});
		}
	}

	View<query_record_s> view() const {
		return View<query_record_s>(records.data(), records.size());
	}
};

} // namespace miint
