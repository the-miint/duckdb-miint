#include "unifrac_table_functions.hpp"
#include "catalog_utils.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <random>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "id_column_utils.hpp"
#include "miint_parallel.hpp"
#include "rarefy_core.hpp"
#include "table_function_common.hpp"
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

using unifrac_internal::ReadCodedFeatureTable;
using unifrac_internal::ResolveSampleIdOutputType;
using unifrac_internal::ResolveThreadsParameter;

// Most reads a sample may hold. HRUA*'s acceptance test compares differences of log-factorials of the
// sample's total, which lose a part in 1e-16 of their magnitude: at 1e12 reads the comparison is still good
// to about 3e-3 of a unit, past which the draw would drift from hypergeometric without a sign. Read counts
// are many orders below it; a table above it holds something other than counts.
constexpr int64_t MAX_SAMPLE_TOTAL = 1000000000000LL;

// Cells (a sample's stored cells times n_iterations) drawn per batch in Execute, which bounds the memory a batch
// holds. A sample with more is drawn alone, a range of its iterations at a time. The batch size does not bound a
// batch's time (with replacement, an iteration is depth draws whatever its cells), so the draws check for an
// interrupt between iterations.
constexpr size_t CELLS_PER_BATCH = size_t {1} << 20;

struct RarefyData : public TableFunctionData {
	std::vector<std::string> sample_ids;  // canonical text, sorted
	std::vector<std::string> feature_ids; // canonical text, sorted
	// The samples that reach depth (as indices into sample_ids, ascending), their cells contiguous:
	// kept sample k holds features[sample_start[k] .. sample_start[k + 1]) with those counts
	std::vector<uint32_t> kept_samples;
	std::vector<size_t> sample_start;
	std::vector<uint32_t> features;
	std::vector<int64_t> counts;
	std::vector<int64_t> totals; // per kept sample
	int32_t depth = 0;
	bool with_replacement = false;
	size_t n_iterations = 1;
	bool emit_iteration = false;
	bool include_index = false;
	int32_t seed = -1; // -1: system entropy, drawn per execution
	int n_threads = 1;
	LogicalType sample_id_type = LogicalType::VARCHAR;
	LogicalType feature_id_type = LogicalType::VARCHAR;
};

// The output columns, in the bind's order
enum class RarefyColumn : uint8_t { ITERATION, SAMPLE_ID, FEATURE_ID, VALUE, SAMPLE_INDEX, FEATURE_INDEX, NONE };

std::vector<RarefyColumn> BoundColumns(const RarefyData &data) {
	std::vector<RarefyColumn> columns;
	if (data.emit_iteration) {
		columns.push_back(RarefyColumn::ITERATION);
	}
	columns.insert(columns.end(), {RarefyColumn::SAMPLE_ID, RarefyColumn::FEATURE_ID, RarefyColumn::VALUE});
	if (data.include_index) {
		columns.insert(columns.end(), {RarefyColumn::SAMPLE_INDEX, RarefyColumn::FEATURE_INDEX});
	}
	return columns;
}

// One nonzero cell of the rarefied table(s)
struct RarefiedCell {
	int32_t iteration;
	uint32_t sample;
	uint32_t feature;
	double count;
};

// Draws whole samples a batch at a time, or a range of one sample's iterations when that sample's iterations
// alone pass CELLS_PER_BATCH, so the memory held is bounded whatever n_iterations is. A sample drawn in ranges
// keeps its generator (rarefy_core.hpp) across them, so the batching does not change a draw.
struct RarefyGlobalState : public GlobalTableFunctionState {
	std::unique_ptr<miint::WorkerPool> pool;
	uint64_t base_seed = 0;
	size_t next_sample = 0;           // first kept sample not yet wholly drawn
	size_t next_iteration = 0;        // of next_sample, when it is drawn in ranges
	std::mt19937_64 sample_stream;    // next_sample's generator, between its ranges
	std::vector<RarefiedCell> batch;  // drawn, by sample, then iteration, then feature
	size_t cursor = 0;                // into batch
	std::vector<RarefyColumn> output; // what each output column holds (projection pushdown)
	idx_t MaxThreads() const override {
		return 1;
	}
};

// Sorts `ids` and recodes `codes` to match
void SortIds(std::vector<std::string> &ids, std::vector<uint32_t> &codes) {
	std::vector<uint32_t> order(ids.size());
	for (uint32_t i = 0; i < order.size(); ++i) {
		order[i] = i;
	}
	std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return ids[a] < ids[b]; });
	std::vector<uint32_t> rank(ids.size());
	std::vector<std::string> sorted(ids.size());
	for (uint32_t r = 0; r < order.size(); ++r) {
		rank[order[r]] = r;
		sorted[r] = std::move(ids[order[r]]);
	}
	for (auto &code : codes) {
		code = rank[code];
	}
	ids = std::move(sorted);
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
	bool has_depth = false;
	int32_t depth = 0;
	bool with_replacement = false;
	int32_t seed = -1;
	int32_t threads = 0; // 0 = follow DuckDB's TaskScheduler::NumberOfThreads()
	bool has_iterations = false;
	int32_t n_iterations = 1;
	bool include_index = false;
	for (const auto &kv : input.named_parameters) {
		const auto key = StringUtil::Lower(kv.first.GetIdentifierName());
		if (kv.second.IsNull()) {
			throw BinderException("rarefy_feature_table: %s cannot be NULL", key);
		}
		if (key == "depth") {
			depth = kv.second.GetValue<int32_t>();
			has_depth = true;
		} else if (key == "with_replacement") {
			with_replacement = kv.second.GetValue<bool>();
		} else if (key == "seed") {
			seed = kv.second.GetValue<int32_t>();
		} else if (key == "threads") {
			threads = kv.second.GetValue<int32_t>();
		} else if (key == "n_iterations") {
			n_iterations = kv.second.GetValue<int32_t>();
			has_iterations = true;
		} else if (key == "include_index") {
			include_index = kv.second.GetValue<bool>();
		}
	}
	if (!has_depth) {
		throw BinderException("rarefy_feature_table: depth is required (there is no default per-sample depth); "
		                      "pass depth := N");
	}
	if (depth < 1) {
		throw BinderException("rarefy_feature_table: depth must be >= 1 (got %d)", depth);
	}
	if (n_iterations < 1) {
		throw BinderException("rarefy_feature_table: n_iterations must be >= 1 (got %d)", n_iterations);
	}
	if (seed < -1) {
		throw BinderException("rarefy_feature_table: seed must be -1 (system entropy) or >= 0 (got %d)", seed);
	}
	const int n_threads = ResolveThreadsParameter(context, threads, "rarefy_feature_table");

	LogicalType sample_id_col_type = LogicalType::VARCHAR;
	LogicalType feature_id_col_type = LogicalType::VARCHAR;
	auto table =
	    ReadCodedFeatureTable(context, table_name, "rarefy_feature_table", &sample_id_col_type, &feature_id_col_type);
	if (table.value.empty()) {
		throw InvalidInputException("rarefy_feature_table: feature-table '%s' is empty after dropping NULL/zero rows",
		                            table_name);
	}

	auto data = make_uniq<RarefyData>();
	data->sample_id_type = ResolveSampleIdOutputType(sample_id_col_type);
	data->feature_id_type = ResolveSampleIdOutputType(feature_id_col_type);
	data->emit_iteration = has_iterations;
	data->include_index = include_index;

	auto &sample_of = table.sample;
	auto &feature_of = table.feature;
	SortIds(table.sample_ids, sample_of);
	SortIds(table.feature_ids, feature_of);
	for (size_t i = 0; i < table.value.size(); ++i) {
		const double v = table.value[i];
		if (!(v >= 0.0) || std::isinf(v)) {
			throw InvalidInputException("rarefy_feature_table: feature-table '%s' cell (sample '%s', feature '%s') "
			                            "is %s; counts must be finite and non-negative",
			                            table_name, table.sample_ids[sample_of[i]], table.feature_ids[feature_of[i]],
			                            Value::DOUBLE(v).ToString());
		}
		if (v != std::floor(v)) {
			// a fraction is not a number of reads: a relative abundance or a normalised value, which no
			// rounding rule turns back into the counts a draw needs
			throw InvalidInputException("rarefy_feature_table: feature-table '%s' cell (sample '%s', feature '%s') "
			                            "is %s, not a whole count; rarefaction draws reads, so the table must hold "
			                            "counts",
			                            table_name, table.sample_ids[sample_of[i]], table.feature_ids[feature_of[i]],
			                            Value::DOUBLE(v).ToString());
		}
	}
	if (include_index) {
		CheckPositionsFitInteger("rarefy_feature_table", table_name, table.sample_ids.size(), table.feature_ids.size());
	}
	data->sample_ids = std::move(table.sample_ids);
	data->feature_ids = std::move(table.feature_ids);
	const size_t n_samples = data->sample_ids.size();

	// Each sample's cells, contiguous and ordered by feature
	std::vector<size_t> start(n_samples + 1, 0);
	for (auto s : sample_of) {
		++start[s + 1];
	}
	for (size_t s = 0; s < n_samples; ++s) {
		start[s + 1] += start[s];
	}
	std::vector<std::pair<uint32_t, double>> by_sample(sample_of.size());
	{
		std::vector<size_t> fill(start.begin(), start.end() - 1);
		for (size_t i = 0; i < sample_of.size(); ++i) {
			by_sample[fill[sample_of[i]]++] = {feature_of[i], table.value[i]};
		}
		table = unifrac_internal::CodedFeatureTable(); // the cells are in by_sample now
	}
	// Duplicate (sample, feature) rows are summed; every cell is whole (checked above), so each sum is exact
	auto &features = data->features;
	auto &counts = data->counts;
	data->sample_start.push_back(0);
	features.reserve(by_sample.size());
	counts.reserve(by_sample.size());
	for (size_t s = 0; s < n_samples; ++s) {
		std::sort(by_sample.begin() + start[s], by_sample.begin() + start[s + 1]);
		const size_t begin = features.size();
		double sample_sum = 0.0;
		int64_t total = 0;
		for (size_t i = start[s]; i < start[s + 1];) {
			const uint32_t feature = by_sample[i].first;
			double cell = 0.0;
			for (; i < start[s + 1] && by_sample[i].first == feature; ++i) {
				cell += by_sample[i].second;
			}
			sample_sum += cell;
			if (!(sample_sum <= static_cast<double>(MAX_SAMPLE_TOTAL))) {
				throw InvalidInputException("rarefy_feature_table: sample '%s' in '%s' totals more than %lld, the "
				                            "largest total the sampler draws from at full precision",
				                            data->sample_ids[s], table_name, static_cast<long long>(MAX_SAMPLE_TOTAL));
			}
			// whole and at most MAX_SAMPLE_TOTAL, so exact; positive, as zero rows are not read
			const auto count = static_cast<int64_t>(cell);
			features.push_back(feature);
			counts.push_back(count);
			total += count;
		}
		// samples shallower than depth are dropped, never padded
		if (total < depth) {
			features.resize(begin);
			counts.resize(begin);
			continue;
		}
		data->kept_samples.push_back(static_cast<uint32_t>(s));
		data->sample_start.push_back(features.size());
		data->totals.push_back(total);
	}
	if (data->kept_samples.empty()) {
		// Fail loudly: an empty result would read as a successful analysis of nothing.
		throw InvalidInputException("rarefy_feature_table: no sample in '%s' has at least depth := %d total "
		                            "counts, so every sample was dropped",
		                            table_name, depth);
	}
	features.shrink_to_fit();
	counts.shrink_to_fit();

	data->depth = depth;
	data->with_replacement = with_replacement;
	data->n_iterations = static_cast<size_t>(n_iterations);
	data->seed = seed;
	data->n_threads = n_threads;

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
	if (data->include_index) {
		names.emplace_back("sample_index");
		return_types.emplace_back(LogicalType::INTEGER);
		names.emplace_back("feature_index");
		return_types.emplace_back(LogicalType::INTEGER);
	}

	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> RarefyInitGlobal(ClientContext &, TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<RarefyData>();
	auto gstate = make_uniq<RarefyGlobalState>();
	// drawn here, not in bind, so each execution of a prepared or cached plan is a fresh draw
	gstate->base_seed = data.seed >= 0 ? static_cast<uint64_t>(data.seed) : std::random_device {}();
	// only the columns the query reads are filled (count(*) asks for the first, as there are no virtual columns)
	const auto bound = BoundColumns(data);
	for (const auto &index : input.column_indexes) {
		const auto id = index.GetPrimaryIndex();
		gstate->output.push_back(id < bound.size() ? bound[id] : RarefyColumn::NONE);
	}
	if (data.n_threads > 1 && data.kept_samples.size() > 1) {
		gstate->pool = std::make_unique<miint::WorkerPool>(data.n_threads);
	}
	return std::move(gstate);
}

// Draws iterations [it_lo, it_hi) of kept sample k from `rng`, which has drawn the iterations before it_lo, into
// `out`: each iteration's cells in turn, zeros included. An interrupt or the query deadline is checked before each
// iteration (BlockingInterruptCheck, which a joined worker thread may call; see
// docs/internals/duckdb-engine-notes.md), so a cancel waits for at most one iteration of one sample.
void DrawIterations(ClientContext &context, const RarefyData &data, size_t k, std::mt19937_64 &rng, size_t it_lo,
                    size_t it_hi, int64_t *out) {
	const size_t begin = data.sample_start[k], len = data.sample_start[k + 1] - begin;
	const int64_t *counts = data.counts.data() + begin;
	for (size_t it = it_lo; it < it_hi; ++it, out += len) {
		context.BlockingInterruptCheck();
		if (data.with_replacement) {
			miint::rarefy::WithReplacement(rng, counts, len, data.totals[k], data.depth, out);
		} else {
			miint::rarefy::WithoutReplacement(rng, counts, len, data.totals[k], data.depth, out);
		}
	}
}

// Appends the nonzero cells of kept sample k's iterations [it_lo, it_hi), as DrawIterations wrote them to
// `drawn`, to `batch`
void AppendCells(const RarefyData &data, size_t k, size_t it_lo, size_t it_hi, const int64_t *drawn,
                 std::vector<RarefiedCell> &batch) {
	const size_t begin = data.sample_start[k], len = data.sample_start[k + 1] - begin;
	for (size_t it = it_lo; it < it_hi; ++it, drawn += len) {
		for (size_t j = 0; j < len; ++j) {
			if (drawn[j] != 0) {
				batch.push_back({static_cast<int32_t>(it), data.kept_samples[k], data.features[begin + j],
				                 static_cast<double>(drawn[j])});
			}
		}
	}
}

// Draws every iteration of kept samples [lo, hi) into `batch`, ordered by sample, then iteration, then feature.
// An interrupt a worker meets is rethrown here by ParallelFor once every worker has joined, before the batch is
// filled, so an incomplete batch is never emitted.
void DrawBatch(ClientContext &context, const RarefyData &data, miint::WorkerPool *pool, uint64_t base_seed, size_t lo,
               size_t hi, std::vector<RarefiedCell> &batch) {
	const size_t n_iter = data.n_iterations;
	// samples write disjoint blocks
	const size_t first = data.sample_start[lo];
	std::vector<int64_t> drawn((data.sample_start[hi] - first) * n_iter);
	miint::ParallelFor(pool, static_cast<int64_t>(lo), static_cast<int64_t>(hi), [&](int64_t from, int64_t to) {
		for (int64_t k = from; k < to; ++k) {
			auto rng = miint::rarefy::SampleStream(base_seed, data.sample_ids[data.kept_samples[k]]);
			DrawIterations(context, data, k, rng, 0, n_iter, drawn.data() + (data.sample_start[k] - first) * n_iter);
		}
	});
	batch.clear();
	for (size_t k = lo; k < hi; ++k) {
		AppendCells(data, k, 0, n_iter, drawn.data() + (data.sample_start[k] - first) * n_iter, batch);
	}
}

// Draws the next range of iterations of kept sample gstate.next_sample, whose iterations together pass
// CELLS_PER_BATCH, into gstate.batch: as many as fit the cap, at least one
void DrawRange(ClientContext &context, const RarefyData &data, RarefyGlobalState &gstate) {
	const size_t k = gstate.next_sample;
	const size_t len = data.sample_start[k + 1] - data.sample_start[k];
	const size_t it_lo = gstate.next_iteration;
	if (it_lo == 0) {
		gstate.sample_stream = miint::rarefy::SampleStream(gstate.base_seed, data.sample_ids[data.kept_samples[k]]);
	}
	const size_t it_hi = std::min(data.n_iterations, it_lo + std::max<size_t>(1, CELLS_PER_BATCH / len));
	std::vector<int64_t> drawn((it_hi - it_lo) * len);
	DrawIterations(context, data, k, gstate.sample_stream, it_lo, it_hi, drawn.data());
	gstate.batch.clear();
	AppendCells(data, k, it_lo, it_hi, drawn.data(), gstate.batch);
	if (it_hi == data.n_iterations) {
		gstate.next_iteration = 0;
		++gstate.next_sample;
	} else {
		gstate.next_iteration = it_hi;
	}
}

void RarefyExecute(ClientContext &context, TableFunctionInput &input, DataChunk &output) {
	auto &data = input.bind_data->Cast<RarefyData>();
	auto &gstate = input.global_state->Cast<RarefyGlobalState>();
	if (gstate.cursor >= gstate.batch.size()) {
		const size_t n_kept = data.kept_samples.size();
		if (gstate.next_sample >= n_kept) {
			output.SetChildCardinality(0);
			return;
		}
		context.BlockingInterruptCheck();
		// whether `cells` cells, drawn n_iterations times, fit a batch; compared by division, as the product
		// can pass a 32-bit size_t
		const auto fits_batch = [&](size_t cells) {
			return cells <= CELLS_PER_BATCH / data.n_iterations;
		};
		const size_t lo = gstate.next_sample;
		if (!fits_batch(data.sample_start[lo + 1] - data.sample_start[lo])) {
			DrawRange(context, data, gstate);
		} else {
			// whole samples, up to CELLS_PER_BATCH cells over all iterations
			size_t hi = lo + 1;
			while (hi < n_kept && fits_batch(data.sample_start[hi + 1] - data.sample_start[lo])) {
				++hi;
			}
			DrawBatch(context, data, gstate.pool.get(), gstate.base_seed, lo, hi, gstate.batch);
			gstate.next_sample = hi;
		}
		gstate.cursor = 0;
		if (gstate.batch.empty()) {
			// every kept sample draws depth >= 1 reads, so a batch holds at least one cell
			throw InternalException("rarefy_feature_table: a batch of kept samples drew no cells");
		}
	}
	const idx_t n = std::min<idx_t>(STANDARD_VECTOR_SIZE, gstate.batch.size() - gstate.cursor);
	const RarefiedCell *cells = gstate.batch.data() + gstate.cursor;

	for (idx_t col = 0; col < gstate.output.size(); ++col) {
		auto &vec = output.data[col];
		switch (gstate.output[col]) {
		case RarefyColumn::ITERATION: {
			auto out = FlatVector::GetDataMutable<int32_t>(vec);
			for (idx_t i = 0; i < n; ++i) {
				out[i] = cells[i].iteration;
			}
			break;
		}
		case RarefyColumn::SAMPLE_ID:
			// EmitIdCell mirrors the id type; its ""/"*"→NULL sentinel branch is
			// unreachable here (ReadCodedFeatureTable, through ScanFeatureTable, drops NULL sample/feature ids).
			for (idx_t i = 0; i < n; ++i) {
				if (i > 0 && cells[i - 1].sample == cells[i].sample) {
					RepeatIdCell(vec, i, i - 1, data.sample_id_type);
				} else {
					EmitIdCell(vec, i, data.sample_ids[cells[i].sample], data.sample_id_type);
				}
			}
			break;
		case RarefyColumn::FEATURE_ID:
			for (idx_t i = 0; i < n; ++i) {
				EmitIdCell(vec, i, data.feature_ids[cells[i].feature], data.feature_id_type);
			}
			break;
		case RarefyColumn::VALUE: {
			auto out = FlatVector::GetDataMutable<double>(vec);
			for (idx_t i = 0; i < n; ++i) {
				out[i] = cells[i].count;
			}
			break;
		}
		// include_index: an id's rank in the text order of the distinct ids read (sample_ids, feature_ids), not
		// its position in a BIOM file as read_biom's include_index gives it
		case RarefyColumn::SAMPLE_INDEX: {
			auto out = FlatVector::GetDataMutable<int32_t>(vec);
			for (idx_t i = 0; i < n; ++i) {
				out[i] = static_cast<int32_t>(cells[i].sample);
			}
			break;
		}
		case RarefyColumn::FEATURE_INDEX: {
			auto out = FlatVector::GetDataMutable<int32_t>(vec);
			for (idx_t i = 0; i < n; ++i) {
				out[i] = static_cast<int32_t>(cells[i].feature);
			}
			break;
		}
		case RarefyColumn::NONE:
			break;
		}
	}
	gstate.cursor += n;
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
	AddNamedParameter(fn, "include_index", LogicalType::BOOLEAN);
	fn.projection_pushdown = true;
	loader.RegisterFunction(fn);
}

} // namespace duckdb
