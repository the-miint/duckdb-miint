#include "unifrac_function_common.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <string_view>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>

#include "catalog_utils.hpp"
#include "unifrac_dense_distance.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/numeric_utils.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/common/types/data_chunk.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"
#include "duckdb/main/query_result.hpp"
#include "duckdb/parallel/task_scheduler.hpp"
#include "duckdb/storage/buffer_manager.hpp"
#include "miint_streaming_query.hpp"

namespace duckdb::unifrac_internal {

namespace {

// The projection every feature-table reader casts through, in one place so the
// probe and the read can never disagree about what they accept.
const char *const kFeatureTableProjection = "SELECT sample_id::VARCHAR, feature_id::VARCHAR, value::DOUBLE FROM ";

// Schema probe via LIMIT 0 — surfaces missing columns or unsafe casts as a
// binder-time error before anything is materialized.
void ProbeFeatureTableShape(Connection &conn, const std::string &qname, const std::string &table_name,
                            const std::string &caller_name) {
	auto probe = conn.Query(kFeatureTableProjection + qname + " LIMIT 0");
	if (probe->HasError()) {
		throw InvalidInputException(
		    "%s: feature-table '%s' must expose (sample_id VARCHAR, feature_id VARCHAR, value DOUBLE): %s", caller_name,
		    table_name, probe->GetError());
	}
}

} // namespace

LogicalType ProbeFeatureTableIdType(ClientContext &context, const std::string &table_name,
                                    const std::string &caller_name, LogicalType *sample_id_type,
                                    LogicalType *feature_id_type) {
	auto conn = MakeReadOnlyHelperConnection(context);
	ProbeFeatureTableShape(conn, SQLIdentifier::ToString(table_name), table_name, caller_name);
	// The probe proved both columns exist, so the lookup finds them.
	LogicalType sample_id = LogicalType::VARCHAR;
	auto cols = GetTableOrViewColumns(context, table_name, "feature-table");
	for (idx_t i = 0; i < cols.names.size(); ++i) {
		const auto lname = StringUtil::Lower(cols.names[i]);
		if (lname == "sample_id") {
			sample_id = cols.types[i];
		} else if (lname == "feature_id" && feature_id_type != nullptr) {
			*feature_id_type = cols.types[i];
		}
	}
	if (sample_id_type != nullptr) {
		*sample_id_type = sample_id;
	}
	return ResolveSampleIdOutputType(sample_id);
}

namespace {

// One pass over a feature table: calls `row(sample_id, feature_id, value)` for every cell that is not NULL in
// any column and not zero, and throws on a NaN value naming its cell. The string_t arguments are valid only
// during the call. With `stream`, the query's result is streamed rather than materialized first, so the
// reader's memory is what `row` keeps; without, it is materialized. ReadFeatureTable keeps the materialized read
// its callers have always had, as it keeps every row's text anyway; only the coded read, which keeps ids once,
// gains from streaming.
template <class Row>
void ScanFeatureTable(ClientContext &context, const std::string &table_name, const std::string &caller_name,
                      LogicalType *sample_id_type, LogicalType *feature_id_type, bool stream, Row &&row) {
	auto conn = MakeReadOnlyHelperConnection(context);
	const auto qname = SQLIdentifier::ToString(table_name);

	ProbeFeatureTableShape(conn, qname, table_name, caller_name);

	// Capture the id columns' original SQL types (before the ::VARCHAR cast) for callers that mirror them
	// onto their output. A catalog metadata lookup — the same mechanism sequence_table_reader /
	// tree_table_reader use — rather than a second query; the probe above already proved both columns
	// exist and are VARCHAR-castable, so the lookup here always finds them.
	if (sample_id_type != nullptr || feature_id_type != nullptr) {
		auto cols = GetTableOrViewColumns(context, table_name, "feature-table");
		for (idx_t i = 0; i < cols.names.size(); ++i) {
			const auto lname = StringUtil::Lower(cols.names[i]);
			if (sample_id_type != nullptr && lname == "sample_id") {
				*sample_id_type = cols.types[i];
			} else if (feature_id_type != nullptr && lname == "feature_id") {
				*feature_id_type = cols.types[i];
			}
		}
	}

	// `result` is a materialized or a streaming result: both fail at submission or, streaming, during Fetch
	const auto scan = [&](auto &result) {
		if (result.HasError()) {
			throw InvalidInputException("%s: failed to read feature-table '%s': %s", caller_name, table_name,
			                            result.GetError());
		}
		while (auto chunk = result.Fetch()) {
			const idx_t n = chunk->size();
			if (n == 0) {
				break;
			}
			UnifiedVectorFormat sid_u, fid_u, val_u;
			chunk->data[0].ToUnifiedFormat(sid_u);
			chunk->data[1].ToUnifiedFormat(fid_u);
			chunk->data[2].ToUnifiedFormat(val_u);
			auto sid_data = UnifiedVectorFormat::GetData<string_t>(sid_u);
			auto fid_data = UnifiedVectorFormat::GetData<string_t>(fid_u);
			auto val_data = UnifiedVectorFormat::GetData<double>(val_u);
			for (idx_t i = 0; i < n; ++i) {
				const auto si = sid_u.sel->get_index(i);
				const auto fi = fid_u.sel->get_index(i);
				const auto vi = val_u.sel->get_index(i);
				if (!sid_u.validity.RowIsValid(si) || !fid_u.validity.RowIsValid(fi) ||
				    !val_u.validity.RowIsValid(vi)) {
					continue;
				}
				const double v = val_data[vi];
				if (std::isnan(v)) {
					// Not a count. A missing cell is NULL or an absent row; NaN is a
					// broken upstream computation (0/0, a failed normalisation), and
					// dropping it would remove the cell without a trace.
					throw InvalidInputException(
					    "%s: feature-table '%s' cell (sample '%s', feature '%s') is NaN; a missing count is NULL or an "
					    "absent row",
					    caller_name, table_name, sid_data[si].GetString(), fid_data[fi].GetString());
				}
				if (v == 0.0) {
					continue; // sparse-storage invariant; UnifracSupportBiomView would drop these anyway
				}
				row(sid_data[si], fid_data[fi], v);
			}
		}
		if (result.HasError()) {
			throw InvalidInputException("%s: failed to read feature-table '%s': %s", caller_name, table_name,
			                            result.GetError());
		}
	};
	const auto query = kFeatureTableProjection + qname;
	if (stream) {
		scan(*SubmitStream(conn, query));
	} else {
		scan(*conn.Query(query));
	}
}

// Distinct ids in first-seen order, each id's text kept once
class IdCoder {
public:
	//! `axis` ("sample" or "feature") names the column in the error for too many ids
	IdCoder(const std::string &caller_name, const std::string &table_name, const char *axis)
	    : caller_name(caller_name), table_name(table_name), axis(axis) {
	}
	uint32_t Code(const string_t &id) {
		const std::string_view text(id.GetData(), id.GetSize());
		auto it = codes.find(text);
		if (it != codes.end()) {
			return it->second;
		}
		// codes are uint32_t, so UINT32_MAX ids is the most: 0 to UINT32_MAX - 1
		if (ids.size() == UINT32_MAX) {
			throw InvalidInputException("%s: feature-table '%s' has more than %u distinct %s ids", caller_name,
			                            table_name, UINT32_MAX, axis);
		}
		const auto code = static_cast<uint32_t>(ids.size());
		ids.emplace_back(text);
		codes.emplace(ids.back(), code);
		return code;
	}
	//! The ids, by code. Ends the coding: the map's views would not survive the ids' move.
	std::vector<std::string> TakeIds() {
		std::unordered_map<std::string_view, uint32_t>().swap(codes);
		std::vector<std::string> out;
		out.reserve(ids.size());
		for (auto &id : ids) {
			out.push_back(std::move(id));
		}
		ids.clear();
		return out;
	}

private:
	const std::string &caller_name;
	const std::string &table_name;
	const char *axis;
	std::deque<std::string> ids; // by code; a deque, so the map's views stay valid as it grows
	std::unordered_map<std::string_view, uint32_t> codes;
};

} // namespace

std::vector<miint::unifrac::CooRow> ReadFeatureTable(ClientContext &context, const std::string &table_name,
                                                     const std::string &caller_name, LogicalType *sample_id_type,
                                                     LogicalType *feature_id_type) {
	std::vector<miint::unifrac::CooRow> rows;
	ScanFeatureTable(context, table_name, caller_name, sample_id_type, feature_id_type, /*stream=*/false,
	                 [&](const string_t &sid, const string_t &fid, double v) {
		                 rows.push_back({sid.GetString(), fid.GetString(), v});
	                 });
	return rows;
}

CodedFeatureTable ReadCodedFeatureTable(ClientContext &context, const std::string &table_name,
                                        const std::string &caller_name, LogicalType *sample_id_type,
                                        LogicalType *feature_id_type) {
	CodedFeatureTable table;
	IdCoder samples(caller_name, table_name, "sample");
	IdCoder features(caller_name, table_name, "feature");
	// streamed: a materialized result would hold every row's id text, the memory the coding saves
	ScanFeatureTable(context, table_name, caller_name, sample_id_type, feature_id_type, /*stream=*/true,
	                 [&](const string_t &sid, const string_t &fid, double v) {
		                 table.sample.push_back(samples.Code(sid));
		                 table.feature.push_back(features.Code(fid));
		                 table.value.push_back(v);
	                 });
	table.sample_ids = samples.TakeIds();
	table.feature_ids = features.TakeIds();
	return table;
}

LogicalType NativeIdPredicateType(const LogicalType &column_type) {
	// WHY this exists: `WHERE sample_id::VARCHAR IN (...)` against a non-VARCHAR
	// column is a filter over an EXPRESSION, so DuckDB cannot push it into the scan.
	// It evaluates the whole IN list per row instead of pruning row groups, and
	// EXPLAIN shows the difference plainly -- `optional: sample_id IN (...)` (a table
	// filter) versus `(CAST(sample_id AS VARCHAR) IN (...))`. Measured on a 5.2M-row
	// BIGINT-keyed feature table, one 1000-id batch slice, threads=1: 11.65 G
	// instructions cast against 0.136 G native, i.e. 86x, or ~2,240 instructions per
	// scanned row. On a VARCHAR column the cast is a no-op and is elided, which is
	// why this never hurt before ids became integers.
	//
	// Only the integer types and UUID qualify, and the restriction is the point. Ids
	// are carried through these readers as the STRINGS the enumeration produced
	// (`sample_id::VARCHAR`), so comparing natively means casting those strings back
	// -- safe only where the round-trip is exact and order-preserving. It is for
	// integers and UUID. It is not for FLOAT/DOUBLE/DECIMAL, whose text rendering is
	// lossy, nor for types whose VARCHAR collation and native collation could
	// disagree; those keep the cast and lose only speed, never rows.
	switch (column_type.id()) {
	case LogicalTypeId::TINYINT:
	case LogicalTypeId::SMALLINT:
	case LogicalTypeId::INTEGER:
	case LogicalTypeId::BIGINT:
	case LogicalTypeId::HUGEINT:
	case LogicalTypeId::UTINYINT:
	case LogicalTypeId::USMALLINT:
	case LogicalTypeId::UINTEGER:
	case LogicalTypeId::UBIGINT:
	case LogicalTypeId::UHUGEINT:
	case LogicalTypeId::UUID:
		return column_type;
	default:
		return LogicalType::VARCHAR;
	}
}

std::string IdInPredicate(const std::string &column, const std::vector<std::string> &ids,
                          const LogicalType &predicate_type) {
	const bool native = predicate_type.id() != LogicalTypeId::VARCHAR;
	std::string out = column;
	if (!native) {
		out += "::VARCHAR";
	}
	out += " IN (";
	// Value::ToSQLString escapes quotes; an id containing an embedded NUL would be
	// truncated in the SQL text and fail to match. That degrades to the caller's own
	// completeness check (a "missing pair"/empty-slice error), never to silent wrong
	// output.
	for (size_t i = 0; i < ids.size(); ++i) {
		if (i != 0) {
			out += ',';
		}
		// The strings came OUT of this column via ::VARCHAR, so the cast back cannot
		// fail for a native-eligible type. If it somehow does, let it throw here
		// rather than emit a literal that quietly matches nothing.
		out += native ? Value(ids[i]).DefaultCastAs(predicate_type).ToSQLString() : Value(ids[i]).ToSQLString();
	}
	out += ')';
	return out;
}

LogicalType ProbeDistanceTableIdType(ClientContext &context, const std::string &table_name,
                                     const std::string &caller_name, LogicalType *predicate_type,
                                     LogicalType *sample_a_type_out, LogicalType *sample_b_type_out) {
	auto conn = MakeReadOnlyHelperConnection(context);
	const auto qname = SQLIdentifier::ToString(table_name);

	// Schema probe via LIMIT 0 — surfaces missing columns or unsafe casts as a
	// binder-time error before any scan (mirrors ReadFeatureTable).
	auto probe = conn.Query("SELECT sample_a::VARCHAR, sample_b::VARCHAR, distance::DOUBLE FROM " + qname + " LIMIT 0");
	if (probe->HasError()) {
		throw InvalidInputException("%s: distance-table '%s' must expose (sample_a, sample_b, distance DOUBLE): %s",
		                            caller_name, table_name, probe->GetError());
	}

	// Capture sample_a's and sample_b's original SQL types (before the ::VARCHAR
	// cast) so the caller can mirror BIGINT/UUID ids onto its output. The probe
	// above already proved both columns exist and are VARCHAR-castable.
	LogicalType sample_a_type = LogicalType::VARCHAR;
	LogicalType sample_b_type = LogicalType::VARCHAR;
	{
		auto cols = GetTableOrViewColumns(context, table_name, "distance-table");
		for (idx_t i = 0; i < cols.names.size(); ++i) {
			const auto lname = StringUtil::Lower(cols.names[i]);
			if (lname == "sample_a") {
				sample_a_type = cols.types[i];
			} else if (lname == "sample_b") {
				sample_b_type = cols.types[i];
			}
		}
	}
	// sample_a and sample_b are merged into ONE id dictionary emitted under a
	// single output type. If they resolve to different output types (e.g. a
	// BIGINT sample_a but a VARCHAR sample_b), the mirror would emit sample_b's
	// ids under sample_a's type — a silent wrong-namespace merge if they happen
	// to parse, or a confusing deferred EmitIdCell failure if they don't. Reject
	// at bind instead (fail loud).
	if (ResolveSampleIdOutputType(sample_a_type) != ResolveSampleIdOutputType(sample_b_type)) {
		throw BinderException("%s: distance-table '%s' has mismatched sample_a (%s) and sample_b (%s) id types; "
		                      "both must map to the same output type (BIGINT, UUID, or VARCHAR)",
		                      caller_name, table_name, sample_a_type.ToString(), sample_b_type.ToString());
	}
	// Native comparison needs the two columns to be the SAME native type, not merely
	// to resolve to the same output type: an INTEGER sample_a beside a BIGINT
	// sample_b both resolve to BIGINT, but BIGINT literals would make DuckDB cast the
	// INTEGER column and forfeit exactly the pushdown this buys.
	if (predicate_type != nullptr) {
		*predicate_type =
		    (sample_a_type == sample_b_type) ? NativeIdPredicateType(sample_a_type) : LogicalType::VARCHAR;
	}
	if (sample_a_type_out != nullptr) {
		*sample_a_type_out = sample_a_type;
	}
	if (sample_b_type_out != nullptr) {
		*sample_b_type_out = sample_b_type;
	}
	return ResolveSampleIdOutputType(sample_a_type);
}

DistanceRelationIds EnumerateDistanceIds(ClientContext &context, const std::string &table_name,
                                         const std::string &caller_name) {
	DistanceRelationIds out;
	out.sample_id_type = ProbeDistanceTableIdType(context, table_name, caller_name, &out.sample_id_predicate_type);

	auto conn = MakeReadOnlyHelperConnection(context);
	const auto qname = SQLIdentifier::ToString(table_name);

	// Ordered by the id columns' OWN order where that is native (see
	// NativeIdPredicateType), because this list is what fixes the anchor set and the
	// batch cuts for progressive_pcoa_from_distances -- and the FEATURE-table
	// enumeration orders the same way. They have to agree: the two paths are asserted
	// to produce bit-identical ordinations of the same samples, which they cannot do
	// if one cuts batches in text order and the other numerically.
	//
	// `raw` rides along only to sort by. VARCHAR ids keep the original query, where
	// the two orders are the same one.
	const bool native_ids = out.sample_id_predicate_type.id() != LogicalTypeId::VARCHAR;
	const std::string id_query =
	    native_ids
	        ? "SELECT id FROM (SELECT sample_a::VARCHAR AS id, sample_a AS raw FROM " + qname +
	              " UNION SELECT sample_b::VARCHAR, sample_b FROM " + qname + ") WHERE id IS NOT NULL ORDER BY raw"
	        : "SELECT id FROM (SELECT sample_a::VARCHAR AS id FROM " + qname + " UNION SELECT sample_b::VARCHAR FROM " +
	              qname + ") WHERE id IS NOT NULL ORDER BY id";
	auto res = conn.Query(id_query);
	if (res->HasError()) {
		throw InvalidInputException("%s: failed to enumerate ids of distance-table '%s': %s", caller_name, table_name,
		                            res->GetError());
	}
	auto &mat = *res;
	while (auto chunk = mat.Fetch()) {
		const idx_t rn = chunk->size();
		if (rn == 0) {
			break;
		}
		UnifiedVectorFormat id_u;
		chunk->data[0].ToUnifiedFormat(id_u);
		auto id_data = UnifiedVectorFormat::GetData<string_t>(id_u);
		for (idx_t i = 0; i < rn; ++i) {
			const auto ii = id_u.sel->get_index(i);
			if (id_u.validity.RowIsValid(ii)) {
				out.sorted_ids.emplace_back(id_data[ii].GetString());
			}
		}
	}
	return out;
}

DenseDistanceMatrix ReadDistanceTable(ClientContext &context, const std::string &table_name,
                                      const std::string &caller_name) {
	// ── Pass 1: the id dictionary (schema probe + id-type check + sorted ids) ──
	// Learning N before reading any distance is what keeps this bounded. The
	// previous single-pass design had to park every row somewhere first (N was
	// unknown until the scan ended, so the matrix could not be allocated yet):
	// a fully materialized query result (~40 B/row) PLUS an entries vector
	// (16 B/row) — together ~28·N² bytes of pure intermediate, on top of the
	// matrix. That is what drove the 25k-sample EMP matrix into an OOM SIGKILL.
	// DuckDB does the DISTINCT + ORDER BY here, which it can spill; we hold only
	// the N-bounded dictionary.
	auto ids = EnumerateDistanceIds(context, table_name, caller_name);
	auto sample_ids = std::move(ids.sorted_ids);
	const auto n = static_cast<uint32_t>(sample_ids.size());
	if (n < 2) {
		throw InvalidInputException(
		    "%s: distance-table '%s' has %u distinct sample(s) after dropping NULL rows; at least 2 are required",
		    caller_name, table_name, n);
	}

	// ── Fail-loud size guard, before a single N² byte is allocated ──
	// A full dense analysis needs an N×N fp32 matrix plus a fill bitmap (~5·N²
	// bytes); with the in-place fsvd that is also the process peak. Refuse rather
	// than let a large N drive the process into an OOM SIGKILL. The budget is what
	// DuckDB's own memory_limit leaves unused: the matrix and skbb's workspace are
	// plain extension heap and therefore NOT buffer-manager tracked, so
	// memory_limit cannot stop them by itself — this check is what brings them
	// under the user's declared limit. Placing it after pass 1 (which holds only
	// the dictionary) means the estimate is compared against a budget that the
	// reader has not already eaten into.
	{
		const auto est_bytes = static_cast<idx_t>(5.0 * static_cast<double>(n) * static_cast<double>(n));
		auto &buffer_manager = BufferManager::GetBufferManager(context);
		const auto max_memory = buffer_manager.GetMaxMemory();
		const auto used_memory = buffer_manager.GetUsedMemory();
		const idx_t budget_bytes = max_memory > used_memory ? max_memory - used_memory : 0;
		if (est_bytes > budget_bytes) {
			throw InvalidInputException(
			    "%s: distance-table '%s' has %u distinct samples; a full dense analysis needs ~%s, exceeding the %s "
			    "left of the %s memory_limit. Raise memory_limit, or use progressive_pcoa_from_distances (or "
			    "progressive_pcoa_from_unifrac) for large sample counts.",
			    caller_name, table_name, n, StringUtil::BytesToHumanReadableString(est_bytes),
			    StringUtil::BytesToHumanReadableString(budget_bytes),
			    StringUtil::BytesToHumanReadableString(max_memory));
		}
	}

	// id → sorted index. The dictionary is already in the sorted order that is the
	// contract shared with build_dictionary / FromCoo, so cells can be written at
	// their final positions during the scan — no insertion-order remap step.
	std::unordered_map<std::string, uint32_t> index;
	index.reserve(n * 2);
	for (uint32_t k = 0; k < n; ++k) {
		index.emplace(sample_ids[k], k);
	}

	// ── Pass 2: stream the distances straight into the matrix ──
	// SubmitStream (not Query) so chunks arrive lazily instead of the whole relation
	// being materialized: nothing per-row is retained.
	//
	// NULL sample ids or NULL/NaN distances are dropped ("not provided"); an
	// unfilled pair is caught by the builder's completeness check with a named
	// message. Pass 1 enumerated ids independently of the distance value, so a
	// sample whose every distance is NULL/NaN is in the dictionary and surfaces as
	// a completeness error rather than silently vanishing.
	// Inherits the caller's TEMP catalog, like pass 1's EnumerateDistanceIds. Both
	// passes must, or a TEMP distance table binds and enumerates its ids here and
	// then fails on the very next query.
	auto conn = MakeReadOnlyHelperConnection(context);
	const auto qname = SQLIdentifier::ToString(table_name);
	auto result = SubmitStream(conn, "SELECT sample_a::VARCHAR, sample_b::VARCHAR, distance::DOUBLE FROM " + qname);
	if (result->HasError()) {
		throw InvalidInputException("%s: failed to read distance-table '%s': %s", caller_name, table_name,
		                            result->GetError());
	}

	DenseDistanceMatrix out;
	try {
		miint::unifrac::DenseDistanceMatrixBuilder builder(n, sample_ids);
		while (auto chunk = result->Fetch()) {
			const idx_t rn = chunk->size();
			if (rn == 0) {
				break;
			}
			UnifiedVectorFormat a_u, b_u, d_u;
			chunk->data[0].ToUnifiedFormat(a_u);
			chunk->data[1].ToUnifiedFormat(b_u);
			chunk->data[2].ToUnifiedFormat(d_u);
			auto a_data = UnifiedVectorFormat::GetData<string_t>(a_u);
			auto b_data = UnifiedVectorFormat::GetData<string_t>(b_u);
			auto d_data = UnifiedVectorFormat::GetData<double>(d_u);
			for (idx_t i = 0; i < rn; ++i) {
				const auto ai = a_u.sel->get_index(i);
				const auto bi = b_u.sel->get_index(i);
				const auto di = d_u.sel->get_index(i);
				// A NULL sample id has no identity — skip the row entirely.
				if (!a_u.validity.RowIsValid(ai) || !b_u.validity.RowIsValid(bi)) {
					continue;
				}
				if (!d_u.validity.RowIsValid(di)) {
					continue; // NULL distance → "not provided"
				}
				const double dv = d_data[di];
				if (std::isnan(dv)) {
					continue; // NaN distance → "not provided"
				}
				// Both ids came from this same relation in pass 1, so a miss means
				// the relation did not return the same rows twice — a volatile or
				// concurrently-changing source (e.g. a view over random()/nextval,
				// or a file rewritten between passes). Fail loud: silently dropping
				// the row would report an incomplete matrix and blame the data.
				const auto ia = index.find(a_data[ai].GetString());
				const auto ib = index.find(b_data[bi].GetString());
				if (ia == index.end() || ib == index.end()) {
					throw InvalidInputException(
					    "%s: distance-table '%s' returned different rows on a second scan (sample id '%s' was not in "
					    "the enumerated id set); it must be stable across scans — materialize it into a table first",
					    caller_name, table_name, ia == index.end() ? a_data[ai].GetString() : b_data[bi].GetString());
				}
				builder.Add(ia->second, ib->second, dv);
			}
		}
		out.matrix = builder.Finish();
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: %s", caller_name, e.what());
	}
	// A streaming result surfaces execution errors during Fetch, not at SubmitStream.
	if (result->HasError()) {
		throw InvalidInputException("%s: failed to read distance-table '%s': %s", caller_name, table_name,
		                            result->GetError());
	}
	out.sample_ids = std::move(sample_ids);
	out.n_samples = n;
	out.sample_id_type = ids.sample_id_type;
	return out;
}

CoordinateTable ReadCoordinateTable(ClientContext &context, const std::string &table_name,
                                    const std::string &caller_name, int32_t n_dims) {
	auto conn = MakeReadOnlyHelperConnection(context);
	const auto qname = SQLIdentifier::ToString(table_name);

	// Schema probe via LIMIT 0 — surfaces missing columns or unsafe casts before
	// any scan (mirrors ReadFeatureTable / EnumerateDistanceIds).
	const std::string projection = "SELECT sample_id::VARCHAR, axis::INTEGER, coordinate::DOUBLE FROM " + qname;
	auto probe = conn.Query(projection + " LIMIT 0");
	if (probe->HasError()) {
		throw InvalidInputException(
		    "%s: coordinate-table '%s' must expose (sample_id, axis INTEGER, coordinate DOUBLE): %s", caller_name,
		    table_name, probe->GetError());
	}

	CoordinateTable out;
	{
		auto cols = GetTableOrViewColumns(context, table_name, "coordinate-table");
		for (idx_t i = 0; i < cols.names.size(); ++i) {
			if (StringUtil::Lower(cols.names[i]) == "sample_id") {
				out.sample_id_type = ResolveSampleIdOutputType(cols.types[i]);
				break;
			}
		}
	}

	auto result = conn.Query(projection);
	if (result->HasError()) {
		throw InvalidInputException("%s: failed to read coordinate-table '%s': %s", caller_name, table_name,
		                            result->GetError());
	}

	// (sample_id, axis) -> coordinate, dropping NULLs. std::map keeps the axis set
	// sorted ascending and the sample ids lexicographic, which is what makes the
	// resulting row order a function of the data rather than of scan order.
	std::map<std::string, std::map<int32_t, double>> by_sample;
	std::set<int32_t> axes_seen;
	auto &materialized = *result;
	while (auto chunk = materialized.Fetch()) {
		const idx_t n = chunk->size();
		if (n == 0) {
			break;
		}
		UnifiedVectorFormat sid_u, axis_u, coord_u;
		chunk->data[0].ToUnifiedFormat(sid_u);
		chunk->data[1].ToUnifiedFormat(axis_u);
		chunk->data[2].ToUnifiedFormat(coord_u);
		auto sid_data = UnifiedVectorFormat::GetData<string_t>(sid_u);
		auto axis_data = UnifiedVectorFormat::GetData<int32_t>(axis_u);
		auto coord_data = UnifiedVectorFormat::GetData<double>(coord_u);
		for (idx_t i = 0; i < n; ++i) {
			const auto si = sid_u.sel->get_index(i);
			const auto ai = axis_u.sel->get_index(i);
			const auto ci = coord_u.sel->get_index(i);
			if (!sid_u.validity.RowIsValid(si) || !axis_u.validity.RowIsValid(ai) || !coord_u.validity.RowIsValid(ci)) {
				continue;
			}
			const std::string sid = sid_data[si].GetString();
			const int32_t axis = axis_data[ai];
			if (!by_sample[sid].emplace(axis, coord_data[ci]).second) {
				throw InvalidInputException("%s: coordinate-table '%s' has duplicate (sample_id='%s', axis=%d); "
				                            "pass a single-iteration coordinate table",
				                            caller_name, table_name, sid, axis);
			}
			axes_seen.insert(axis);
		}
	}

	// Axis order: ascending, optionally capped to the leading n_dims.
	out.axes.assign(axes_seen.begin(), axes_seen.end());
	if (n_dims > 0 && static_cast<size_t>(n_dims) < out.axes.size()) {
		out.axes.resize(static_cast<size_t>(n_dims));
	}
	out.n_samples = static_cast<uint32_t>(by_sample.size());
	out.n_dims = static_cast<uint32_t>(out.axes.size());
	if (out.n_dims == 0) {
		throw InvalidInputException("%s: coordinate-table '%s' has no coordinates", caller_name, table_name);
	}

	// Dense n x d matrix in sorted-sample-id order; every used axis must be present
	// for every sample, so a ragged table is an error rather than a hole read as 0.
	out.points.resize(static_cast<size_t>(out.n_samples) * out.n_dims);
	out.sample_ids.reserve(out.n_samples);
	uint32_t row = 0;
	for (auto &sample : by_sample) {
		out.sample_ids.push_back(sample.first);
		for (uint32_t j = 0; j < out.n_dims; ++j) {
			auto it = sample.second.find(out.axes[j]);
			if (it == sample.second.end()) {
				throw InvalidInputException("%s: sample '%s' is missing a coordinate for axis %d", caller_name,
				                            sample.first, out.axes[j]);
			}
			out.points[static_cast<size_t>(row) * out.n_dims + j] = it->second;
		}
		++row;
	}
	return out;
}

int ResolveThreadsParameter(ClientContext &context, int32_t user_value, const std::string &caller_name) {
	if (user_value < 0) {
		throw BinderException("%s: threads must be >= 0 (got %d; use 0 to follow DuckDB's thread count)", caller_name,
		                      user_value);
	}
	if (user_value > 0) {
		return static_cast<int>(user_value);
	}
	// user_value == 0 → follow DuckDB. NumberOfThreads() is always >= 1.
	const auto db_threads = TaskScheduler::GetScheduler(context).NumberOfThreads();
	return NumericCast<int>(db_threads);
}

// Contract in unifrac_function_common.hpp.
WideMetadata ReadWideMetadata(ClientContext &context, const std::string &table_name,
                              const std::vector<std::string> &requested_variables, const std::string &caller_name) {
	auto conn = MakeReadOnlyHelperConnection(context);
	const auto qname = SQLIdentifier::ToString(table_name);

	auto probe = conn.Query("SELECT * FROM " + qname + " LIMIT 0");
	if (probe->HasError()) {
		throw InvalidInputException("%s: failed to read metadata relation '%s': %s", caller_name, table_name,
		                            probe->GetError());
	}
	auto &probe_mat = *probe;
	const auto &all_names = probe_mat.GetNames();

	idx_t sample_id_col = DConstants::INVALID_INDEX;
	std::vector<std::string> non_sample_cols;
	std::vector<idx_t> non_sample_indices;
	for (idx_t i = 0; i < all_names.size(); ++i) {
		if (all_names[i] == "sample_id") {
			if (sample_id_col != DConstants::INVALID_INDEX) {
				throw BinderException("%s: metadata '%s' has multiple 'sample_id' columns", caller_name, table_name);
			}
			sample_id_col = i;
		} else {
			non_sample_cols.push_back(all_names[i].GetIdentifierName());
			non_sample_indices.push_back(i);
		}
	}
	if (sample_id_col == DConstants::INVALID_INDEX) {
		throw BinderException("%s: metadata '%s' must have a 'sample_id' column", caller_name, table_name);
	}

	std::vector<std::string> chosen_variables;
	std::vector<idx_t> chosen_indices;
	if (requested_variables.empty()) {
		chosen_variables = non_sample_cols;
		chosen_indices = non_sample_indices;
	} else {
		// Lookup is case-insensitive on the table's column names, but the
		// stored canonical name is the actual column name from the relation —
		// not the user-supplied spelling. The user-supplied spelling would
		// drift into both the emitted `variable` column and the
		// MetadataRow.variable field, surprising downstream consumers who
		// expect the column name they see in the metadata table.
		std::unordered_map<std::string, idx_t> lookup;
		for (size_t k = 0; k < non_sample_cols.size(); ++k) {
			lookup[StringUtil::Lower(non_sample_cols[k])] = k;
		}
		for (const auto &v : requested_variables) {
			auto it = lookup.find(StringUtil::Lower(v));
			if (it == lookup.end()) {
				throw BinderException("%s: variable '%s' not found in metadata '%s' (sample_id column is reserved)",
				                      caller_name, v, table_name);
			}
			chosen_variables.push_back(non_sample_cols[it->second]);
			chosen_indices.push_back(non_sample_indices[it->second]);
		}
	}

	std::string sql = "SELECT " + SQLIdentifier::ToString(all_names[sample_id_col].GetIdentifierName()) + "::VARCHAR";
	for (auto col_idx : chosen_indices) {
		sql += ", " + SQLIdentifier::ToString(all_names[col_idx].GetIdentifierName()) + "::VARCHAR";
	}
	sql += " FROM " + qname;

	auto result = conn.Query(sql);
	if (result->HasError()) {
		throw InvalidInputException("%s: failed to read metadata variables from '%s': %s\nGenerated SQL: %s",
		                            caller_name, table_name, result->GetError(), sql);
	}

	WideMetadata out;
	out.column_names = chosen_variables;
	auto &mat = *result;
	while (auto chunk = mat.Fetch()) {
		const idx_t n = chunk->size();
		if (n == 0) {
			break;
		}
		UnifiedVectorFormat sid_u;
		chunk->data[0].ToUnifiedFormat(sid_u);
		auto sid_data = UnifiedVectorFormat::GetData<string_t>(sid_u);

		std::vector<UnifiedVectorFormat> var_u(chosen_variables.size());
		std::vector<const string_t *> var_data(chosen_variables.size());
		for (size_t v = 0; v < chosen_variables.size(); ++v) {
			chunk->data[v + 1].ToUnifiedFormat(var_u[v]);
			var_data[v] = UnifiedVectorFormat::GetData<string_t>(var_u[v]);
		}
		for (idx_t i = 0; i < n; ++i) {
			const auto si = sid_u.sel->get_index(i);
			if (!sid_u.validity.RowIsValid(si)) {
				continue; // skip rows with NULL sample_id — never join targets
			}
			const std::string sample = sid_data[si].GetString();
			for (size_t v = 0; v < chosen_variables.size(); ++v) {
				const auto vi = var_u[v].sel->get_index(i);
				// NULL values become "" — BuildGroupings treats them as a real
				// (empty-string) value. Users wanting to drop NULL samples
				// should filter the metadata table before passing it in.
				const std::string value =
				    var_u[v].validity.RowIsValid(vi) ? var_data[v][vi].GetString() : std::string();
				out.rows.push_back({sample, chosen_variables[v], value});
			}
		}
	}
	return out;
}

} // namespace duckdb::unifrac_internal
