#pragma once

#include "duckdb.hpp"
#include "duckdb/function/table_function.hpp"

#include <atomic>

namespace duckdb {

// ── Per-sample table-function coordination ──────────────────────────────────
// Shared machinery for table functions that accept a `sample_id` named
// parameter and run their pipeline once per distinct sample value.
//
// Bind time: BindSampleColumn() validates the column, rejects empty names
// and output-column collisions, and captures the type with a LIMIT 0 probe;
// it reads no rows.
// InitGlobal: InitPerSampleGlobal() collects the distinct non-NULL values
// (single DISTINCT … NULLS FIRST query + first-row NULL reject), so a prepared
// statement sees the rows present when it runs; refuses a column whose type
// changed since bind; and caps thread count.
// Exec time: ClaimNextSample() hands out sample indices via an atomic counter
// so each thread processes a different sample.
//
// Out of scope: per-sample data loading, result buffering, and the
// non-sample branch. Callers own those; they dispatch on `has_sample_id`
// themselves and use a per-thread Connection in LocalState.

struct PerSampleBindInfo {
	string sample_id_col;
	LogicalType sample_id_type;
	string source_relation;
	string fn_label;
};

// reserved_lowercase_output_names: output column names (already lowercased)
// that the sample column must not match case-insensitively. Pass {} to skip.
// Accepts std::vector so callers with existing std::vector<std::string> fields
// (uchime's `names`) don't need to round-trip through duckdb::vector.
// fn_label: short function name prepended to error messages, e.g. "deblur".
void BindSampleColumn(Connection &conn, const string &source_relation, const string &sample_id_col,
                      const std::vector<std::string> &reserved_lowercase_output_names, const string &fn_label,
                      PerSampleBindInfo &out);

struct PerSampleGlobalState : public GlobalTableFunctionState {
	// Written only by InitPerSampleGlobal, before any Execute; read-only after.
	vector<Value> sample_values;
	atomic<idx_t> next_sample_idx {0};
	idx_t max_threads = 1;

	idx_t MaxThreads() const override {
		return max_threads;
	}
};

// max_threads_hint: 0 → use DuckDB scheduler threads (clamped to the number of
// samples found). N>0 → cap to min(N, that number). Pass 1 when samples must not run at once,
// such as when the backend is not thread-safe (MAFFT's mutex) or one backend instance serves every
// sample (detect_chimera_uchime's reference wrapper, whose detect_batch must be called from one
// thread at a time).
void InitPerSampleGlobal(ClientContext &context, Connection &conn, const PerSampleBindInfo &info,
                         PerSampleGlobalState &gstate, idx_t max_threads_hint = 0);

// Returns false once every sample has been claimed.
bool ClaimNextSample(PerSampleGlobalState &gstate, idx_t &out_idx);

} // namespace duckdb
