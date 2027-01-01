#include "unifrac_table_functions.hpp"
#include "catalog_utils.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <random>
#include <string>
#include <string_view>
#include <vector>

#include "miint_parallel.hpp"
#include "miint_streaming_query.hpp"
#include "rarefy_core.hpp"
#include "unifrac_function_common.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/common/types/data_chunk.hpp"
#include "duckdb/common/types/value.hpp"
#include "duckdb/common/vector_size.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "miint_named_parameter.hpp"

namespace duckdb {
namespace {

using unifrac_internal::ProbeFeatureTableIdType;
using unifrac_internal::ResolveSampleIdOutputType;
using unifrac_internal::ResolveThreadsParameter;

// Most reads a sample may hold. The rejection sampler's acceptance test (HypergeometricByRejection) compares
// differences of log-factorials of the sample's total, which lose a part in 1e-16 of their magnitude: at 1e12 reads the
// comparison is still good to about 3e-3 of a unit, past which the draw would drift from hypergeometric without a sign.
// Read counts are many orders below it; a table above it holds something other than counts.
constexpr int64_t MAX_SAMPLE_TOTAL = 1000000000000LL;

// Cells (the kept samples' cells times iterations) drawn per batch in Execute, so memory does not grow with
// n_iterations. A larger table is drawn an iteration at a time.
constexpr size_t CELLS_PER_BATCH = size_t {1} << 20;

struct RarefyData : public TableFunctionData {
	std::string table_name;
	int32_t depth = 0;
	bool with_replacement = false;
	size_t n_iterations = 1;
	bool emit_iteration = false;
	int32_t seed = -1; // -1: system entropy, drawn per execution
	int n_threads = 1;
	LogicalType sample_id_type = LogicalType::VARCHAR;
	LogicalType feature_id_type = LogicalType::VARCHAR;
};

// The samples that reach depth. Each distinct id is held once, in its output type, a dropped sample's too; the output's
// id columns are dictionary vectors over them, so no id is converted or copied per row.
struct RarefyInput {
	RarefyInput(const LogicalType &sample_id_type, const LogicalType &feature_id_type)
	    : sample_ids(sample_id_type), feature_ids(feature_id_type) {
	}
	Vector sample_ids;
	Vector feature_ids;
	// Kept sample k is sample_ids[kept_samples[k]]. Its cells are contiguous, in feature id order:
	// feature_ids[features[i]] with counts[i], for i in [sample_start[k], sample_start[k + 1])
	std::vector<uint32_t> kept_samples;
	std::vector<size_t> sample_start {0};
	std::vector<uint32_t> features;
	std::vector<int64_t> counts;
	std::vector<int64_t> totals; // per kept sample
};

// Draws every kept sample's next iterations a batch at a time; Execute then walks the batch, passing over zeros.
struct RarefyGlobalState : public GlobalTableFunctionState {
	explicit RarefyGlobalState(RarefyInput input_p) : input(std::move(input_p)) {
	}
	RarefyInput input;
	std::unique_ptr<miint::WorkerPool> pool;
	std::vector<std::mt19937_64> streams; // each kept sample's generator, which its iterations draw from in turn
	std::vector<int64_t> drawn;           // iterations [drawn_begin, drawn_end), each a count per input cell
	size_t drawn_begin = 0;
	size_t drawn_end = 0;
	// the next cell to emit: its iteration, its index in input.features, and its kept sample
	size_t iteration = 0;
	size_t cell = 0;
	size_t sample = 0;
	idx_t MaxThreads() const override {
		return 1;
	}
};

// Reads the feature table once. The ids stay in their own types: DuckDB numbers the distinct ones in their order. Its
// rows (s, f, sid, fid, count) are each feature's id (s NULL), then for each sample its id (f NULL) and its cells in
// feature order, so a sample's cells come in one order whatever the row order, and no id is sorted with the cells.
std::string RarefyInputQuery(const RarefyData &data) {
	// BIGINT and UUID are read as they are, and any other type but VARCHAR as text, the type it is returned in.
	// Text is compared as bytes: a collation on the column, or the session's default, could make two ids one. Every
	// ORDER BY names its direction, which the default_order setting would otherwise choose.
	const auto id = [](const char *column, const LogicalType &type) {
		return type.id() == LogicalTypeId::VARCHAR ? std::string(column) + "::VARCHAR COLLATE C" : std::string(column);
	};
	return "WITH cells AS MATERIALIZED (SELECT " + id("sample_id", data.sample_id_type) + " AS sid, " +
	       id("feature_id", data.feature_id_type) + " AS fid, value::DOUBLE AS count FROM " +
	       SQLIdentifier::ToString(data.table_name) +
	       " WHERE sample_id IS NOT NULL AND feature_id IS NOT NULL AND value::DOUBLE <> 0), "
	       "samples AS MATERIALIZED (SELECT sid, (row_number() OVER (ORDER BY sid ASC) - 1)::UINTEGER AS s "
	       "FROM (SELECT DISTINCT sid FROM cells)), "
	       "features AS MATERIALIZED (SELECT fid, (row_number() OVER (ORDER BY fid ASC) - 1)::UINTEGER AS f "
	       "FROM (SELECT DISTINCT fid FROM cells)) "
	       "SELECT NULL::UINTEGER AS s, f, NULL AS sid, fid, NULL::DOUBLE AS count FROM features "
	       "UNION ALL SELECT s, NULL, sid, NULL, NULL FROM samples "
	       "UNION ALL SELECT s, f, NULL, NULL, count FROM cells JOIN samples USING (sid) JOIN features USING (fid) "
	       "ORDER BY s ASC NULLS FIRST, f ASC NULLS FIRST";
}

RarefyInput ReadRarefyInput(ClientContext &context, const RarefyData &data) {
	auto conn = MakeReadOnlyHelperConnection(context);
	auto stream = SubmitStream(conn, RarefyInputQuery(data));
	const auto check = [&]() {
		if (stream->HasError()) {
			throw InvalidInputException("rarefy_feature_table: failed to read feature-table '%s': %s", data.table_name,
			                            stream->GetError());
		}
	};
	check();
	// by id: a VARCHAR's type here carries the collation it was compared under
	const auto check_type = [&](const char *column, const LogicalType &read, const LogicalType &bound) {
		if (read.id() != bound.id()) {
			CheckBoundType("rarefy_feature_table", "feature-table '" + data.table_name + "'", column, read, bound);
		}
	};
	check_type("sample_id", stream->GetTypes()[2], data.sample_id_type);
	check_type("feature_id", stream->GetTypes()[3], data.feature_id_type);

	RarefyInput input(data.sample_id_type, data.feature_id_type);
	auto &features = input.features;
	auto &counts = input.counts;
	int64_t total = 0; // of the sample being read, the last in sample_ids
	// samples shallower than depth are dropped, never padded
	const auto finish_sample = [&]() {
		if (total >= data.depth) {
			input.kept_samples.push_back(static_cast<uint32_t>(input.sample_ids.size() - 1));
			input.sample_start.push_back(features.size());
			input.totals.push_back(total);
		} else {
			features.resize(input.sample_start.back());
			counts.resize(input.sample_start.back());
		}
		total = 0;
	};
	while (auto chunk = stream->Fetch()) {
		const idx_t n = chunk->size();
		if (n == 0) {
			break;
		}
		context.BlockingInterruptCheck();
		// a streamed chunk is flat
		const auto &s = chunk->data[0], &f = chunk->data[1];
		const auto feature = FlatVector::GetData<uint32_t>(f);
		const auto value = FlatVector::GetData<double>(chunk->data[4]);
		const auto append_id = [&](Vector &ids, idx_t column, idx_t row) {
			const SelectionVector one(row, 1);
			ids.Append(chunk->data[column], one, 1, VectorAppendMode::ALLOW_RESIZE);
		};
		const auto sample_name = [&]() {
			return input.sample_ids.GetValue(input.sample_ids.size() - 1).ToString();
		};
		for (idx_t i = 0; i < n; ++i) {
			if (FlatVector::IsNull(s, i)) {
				append_id(input.feature_ids, 3, i);
				continue;
			}
			if (FlatVector::IsNull(f, i)) {
				if (input.sample_ids.size() > 0) {
					finish_sample();
				}
				append_id(input.sample_ids, 2, i);
				continue;
			}
			const double v = value[i];
			if (!(v > 0.0) || std::isinf(v) || v != std::floor(v)) {
				// A fraction is not a number of reads: a relative abundance or a normalised value, which no
				// rounding rule turns back into the counts a draw needs.
				const bool fraction = v > 0.0 && !std::isinf(v);
				throw InvalidInputException(
				    "rarefy_feature_table: feature-table '%s' cell (sample '%s', feature '%s') is %s%s",
				    data.table_name, sample_name(), input.feature_ids.GetValue(feature[i]).ToString(),
				    Value::DOUBLE(v).ToString(),
				    fraction ? ", not a whole count; rarefaction draws reads, so the table must hold counts"
				             : "; counts must be finite and non-negative, and a missing one NULL or an absent row");
			}
			// whole; the sample's total is checked before it could pass what an int64_t or a double holds exactly
			if (v > static_cast<double>(MAX_SAMPLE_TOTAL - total)) {
				throw InvalidInputException("rarefy_feature_table: sample '%s' in '%s' totals more than %lld, the "
				                            "largest total the sampler draws from at full precision",
				                            sample_name(), data.table_name, static_cast<long long>(MAX_SAMPLE_TOTAL));
			}
			const auto count = static_cast<int64_t>(v);
			if (total > 0 && features.back() == feature[i]) {
				counts.back() += count; // duplicate (sample, feature) rows are summed
			} else {
				features.push_back(feature[i]);
				counts.push_back(count);
			}
			total += count;
		}
	}
	check(); // a read that fails part-way ends the stream like a finished one
	if (input.sample_ids.size() == 0) {
		throw InvalidInputException("rarefy_feature_table: feature-table '%s' is empty after dropping NULL/zero rows",
		                            data.table_name);
	}
	finish_sample();
	if (input.kept_samples.empty()) {
		// Fail loudly: an empty result would read as a successful analysis of nothing.
		throw InvalidInputException("rarefy_feature_table: no sample in '%s' has at least depth := %d total "
		                            "counts, so every sample was dropped",
		                            data.table_name, data.depth);
	}
	return input;
}

// The generator for kept sample k's draws, keyed on its id's bytes: a BIGINT or UUID id's stored value, any other
// id's text
std::mt19937_64 KeptSampleStream(const RarefyInput &input, size_t k, uint64_t base_seed) {
	const auto sample = input.kept_samples[k];
	std::string_view key;
	if (input.sample_ids.GetType().InternalType() == PhysicalType::VARCHAR) {
		const auto &id = FlatVector::GetData<string_t>(input.sample_ids)[sample];
		key = std::string_view(id.GetData(), id.GetSize());
	} else {
		const auto width = GetTypeIdSize(input.sample_ids.GetType().InternalType());
		key = std::string_view(const_char_ptr_cast(FlatVector::GetData(input.sample_ids)) + sample * width, width);
	}
	return miint::rarefy::SampleStream(base_seed, key);
}

unique_ptr<FunctionData> RarefyBind(ClientContext &context, TableFunctionBindInput &input,
                                    vector<LogicalType> &return_types, vector<Identifier> &names) {
	const std::string table_name = input.inputs[0].GetValue<string>();
	RejectCTERelationName(input, table_name);
	if (table_name.empty()) {
		throw BinderException("rarefy_feature_table: feature-table name must not be empty");
	}

	// INTEGER-typed named params match the project convention (int32_t).
	// `depth` is deliberately required and has no default: there is no defensible
	// universal per-sample depth, and silently picking one would change every
	// downstream diversity result.
	auto data = make_uniq<RarefyData>();
	bool has_depth = false;
	int32_t threads = 0; // 0 = follow DuckDB's TaskScheduler::NumberOfThreads()
	int32_t n_iterations = 1;
	for (const auto &kv : input.named_parameters) {
		const auto key = StringUtil::Lower(kv.first.GetIdentifierName());
		if (kv.second.IsNull()) {
			throw BinderException("rarefy_feature_table: %s cannot be NULL", key);
		}
		if (key == "depth") {
			data->depth = kv.second.GetValue<int32_t>();
			has_depth = true;
		} else if (key == "with_replacement") {
			data->with_replacement = kv.second.GetValue<bool>();
		} else if (key == "seed") {
			data->seed = kv.second.GetValue<int32_t>();
		} else if (key == "threads") {
			threads = kv.second.GetValue<int32_t>();
		} else if (key == "n_iterations") {
			n_iterations = kv.second.GetValue<int32_t>();
			data->emit_iteration = true;
		}
	}
	if (!has_depth) {
		throw BinderException("rarefy_feature_table: depth is required (there is no default per-sample depth); "
		                      "pass depth := N");
	}
	if (data->depth < 1) {
		throw BinderException("rarefy_feature_table: depth must be >= 1 (got %d)", data->depth);
	}
	if (n_iterations < 1) {
		throw BinderException("rarefy_feature_table: n_iterations must be >= 1 (got %d)", n_iterations);
	}
	if (data->seed < -1) {
		throw BinderException("rarefy_feature_table: seed must be -1 (system entropy) or >= 0 (got %d)", data->seed);
	}
	data->n_threads = ResolveThreadsParameter(context, threads, "rarefy_feature_table");
	data->n_iterations = static_cast<size_t>(n_iterations);
	data->table_name = table_name;

	// The schema only: the table is read when the query runs.
	LogicalType sample_id_col_type, feature_id_col_type;
	ProbeFeatureTableIdType(context, table_name, "rarefy_feature_table", &sample_id_col_type, &feature_id_col_type);
	data->sample_id_type = ResolveSampleIdOutputType(sample_id_col_type);
	data->feature_id_type = ResolveSampleIdOutputType(feature_id_col_type);

	if (data->emit_iteration) {
		names.emplace_back("iteration");
		return_types.emplace_back(LogicalType::INTEGER);
	}
	names.emplace_back("sample_id");
	return_types.emplace_back(data->sample_id_type);
	names.emplace_back("feature_id");
	return_types.emplace_back(data->feature_id_type);
	names.emplace_back("value");
	return_types.emplace_back(LogicalType::DOUBLE);
	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> RarefyInitGlobal(ClientContext &context, TableFunctionInitInput &input_p) {
	auto &data = input_p.bind_data->Cast<RarefyData>();
	auto gstate = make_uniq<RarefyGlobalState>(ReadRarefyInput(context, data));
	const size_t n_kept = gstate->input.kept_samples.size();
	// drawn here, not in bind, so each execution of a prepared or cached plan is a fresh draw
	const uint64_t base_seed = data.seed >= 0 ? static_cast<uint64_t>(data.seed) : std::random_device {}();
	gstate->streams.reserve(n_kept);
	for (size_t k = 0; k < n_kept; ++k) {
		gstate->streams.push_back(KeptSampleStream(gstate->input, k, base_seed));
	}
	if (data.n_threads > 1 && n_kept > 1) {
		gstate->pool = std::make_unique<miint::WorkerPool>(std::min<size_t>(data.n_threads, n_kept));
	}
	return std::move(gstate);
}

// Draws the next batch of iterations of every kept sample. An interrupt or the query deadline is checked before each
// iteration of each sample (BlockingInterruptCheck, which a joined worker thread may call; see
// docs/internals/duckdb-engine-notes.md); one a worker meets is rethrown here by ParallelFor once every worker has
// joined, so an incomplete batch is never emitted.
void DrawBatch(ClientContext &context, const RarefyData &data, RarefyGlobalState &gstate) {
	const auto &input = gstate.input;
	const size_t n_cells = input.features.size();
	gstate.drawn_begin = gstate.drawn_end;
	gstate.drawn_end += std::min(data.n_iterations - gstate.drawn_end, std::max<size_t>(1, CELLS_PER_BATCH / n_cells));
	gstate.drawn.resize((gstate.drawn_end - gstate.drawn_begin) * n_cells);
	const auto draw = data.with_replacement ? miint::rarefy::WithReplacement : miint::rarefy::WithoutReplacement;
	const auto n_kept = static_cast<int64_t>(input.kept_samples.size());
	miint::ParallelFor(gstate.pool.get(), 0, n_kept, [&](int64_t from, int64_t to) {
		for (int64_t k = from; k < to; ++k) {
			const size_t begin = input.sample_start[k], len = input.sample_start[k + 1] - begin;
			int64_t *out = gstate.drawn.data() + begin; // samples write disjoint cells
			for (size_t it = gstate.drawn_begin; it < gstate.drawn_end; ++it, out += n_cells) {
				context.BlockingInterruptCheck();
				draw(gstate.streams[k], input.counts.data() + begin, len, input.totals[k], data.depth, out);
			}
		}
	});
}

void RarefyExecute(ClientContext &context, TableFunctionInput &input_p, DataChunk &output) {
	auto &data = input_p.bind_data->Cast<RarefyData>();
	auto &gstate = input_p.global_state->Cast<RarefyGlobalState>();
	const auto &input = gstate.input;
	const size_t n_cells = input.features.size();
	const idx_t id_column = data.emit_iteration ? 1 : 0;
	auto iteration = data.emit_iteration ? FlatVector::GetDataMutable<int32_t>(output.data[0]) : nullptr;
	auto value = FlatVector::GetDataMutable<double>(output.data[id_column + 2]);
	SelectionVector sample_sel(STANDARD_VECTOR_SIZE), feature_sel(STANDARD_VECTOR_SIZE);
	idx_t n = 0;
	while (n < STANDARD_VECTOR_SIZE) {
		if (gstate.iteration == gstate.drawn_end) {
			if (gstate.drawn_end == data.n_iterations) {
				break;
			}
			DrawBatch(context, data, gstate);
		}
		if (gstate.cell == input.sample_start[gstate.sample + 1]) {
			++gstate.sample;
		}
		const auto count = gstate.drawn[(gstate.iteration - gstate.drawn_begin) * n_cells + gstate.cell];
		if (count != 0) {
			if (iteration) {
				iteration[n] = static_cast<int32_t>(gstate.iteration);
			}
			sample_sel.set_index(n, input.kept_samples[gstate.sample]);
			feature_sel.set_index(n, input.features[gstate.cell]);
			value[n] = static_cast<double>(count);
			++n;
		}
		if (++gstate.cell == n_cells) {
			gstate.cell = 0;
			gstate.sample = 0;
			++gstate.iteration;
		}
	}
	output.data[id_column].Slice(input.sample_ids, sample_sel, n);
	output.data[id_column + 1].Slice(input.feature_ids, feature_sel, n);
	output.SetChildCardinality(n);
}

} // namespace

void RegisterRarefyFeatureTable(ExtensionLoader &loader) {
	TableFunction fn("rarefy_feature_table", {LogicalType::VARCHAR}, RarefyExecute, RarefyBind, RarefyInitGlobal);
	AddNamedParameter(fn, "depth", LogicalType::INTEGER);
	AddNamedParameter(fn, "with_replacement", LogicalType::BOOLEAN);
	AddNamedParameter(fn, "seed", LogicalType::INTEGER);
	AddNamedParameter(fn, "threads", LogicalType::INTEGER);
	AddNamedParameter(fn, "n_iterations", LogicalType::INTEGER);
	loader.RegisterFunction(fn);
}

} // namespace duckdb
