#include "rpca_function.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "TreeIndex.hpp"
#include "catalog_utils.hpp"
#include "function_reference.hpp"
#include "id_column_utils.hpp"
#include "miint_named_parameter.hpp"
#include "rpca_core.hpp"
#include "tree_function_utils.hpp"
#include "unifrac_function_common.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/main/extension/extension_loader.hpp"

namespace duckdb {
namespace {

using unifrac_internal::ProbeFeatureTableIdType;
using unifrac_internal::ReadFeatureTable;
using unifrac_internal::ResolveSampleIdOutputType;

constexpr const char *kRpca = "rpca";
constexpr const char *kPhyloRpca = "phylo_rpca";
constexpr const char *kRpcaDistances = "rpca_distances";

// The `matrix` values of a fit, in the order they are emitted.
enum class Block : uint8_t { SAMPLES, FEATURES, SAMPLE_WEIGHTS };
constexpr const char *kBlockNames[] = {"samples", "features", "sample_weights"};

// ── rpca(feature_table) and phylo_rpca(feature_table, tree) ──────────────────

struct RpcaData : public TableFunctionData {
	const char *fn = kRpca;
	std::string table;
	std::string tree; // phylo_rpca only
	LogicalType sample_id_type = LogicalType::VARCHAR;
	LogicalType feature_id_type = LogicalType::VARCHAR;
	LogicalType tree_name_type = LogicalType::VARCHAR;
	int32_t n_components = 3;
	int32_t max_iterations = 5;

	bool Phylo() const {
		return fn == kPhyloRpca;
	}
};

struct RpcaState : public GlobalTableFunctionState {
	std::vector<std::string> sample_ids;
	std::vector<std::string> feature_ids; // the table's
	std::vector<int64_t> column;          // per fit feature: its feature_ids entry, -1 for an internal node
	std::vector<int64_t> node_index;      // per fit feature (phylo_rpca): the tree's node_index
	miint::rpca::Ordination ord;
	// rows are emitted samples, then features, then sample weights, each by
	// (row, axis); `cursor` counts the rows emitted
	size_t cursor = 0;

	idx_t MaxThreads() const override {
		return 1;
	}
};

void DeclareFitSchema(const RpcaData &data, vector<LogicalType> &types, vector<Identifier> &names) {
	names.emplace_back("matrix");
	types.emplace_back(LogicalType::VARCHAR);
	names.emplace_back("sample_id");
	types.emplace_back(data.sample_id_type);
	names.emplace_back("feature_id");
	types.emplace_back(data.Phylo() ? data.tree_name_type : data.feature_id_type);
	if (data.Phylo()) {
		names.emplace_back("node_index");
		types.emplace_back(LogicalType::BIGINT);
	}
	names.emplace_back("axis");
	types.emplace_back(LogicalType::INTEGER);
	names.emplace_back("coordinate");
	types.emplace_back(LogicalType::DOUBLE);
	names.emplace_back("eigenvalue");
	types.emplace_back(LogicalType::DOUBLE);
	names.emplace_back("proportion_explained");
	types.emplace_back(LogicalType::DOUBLE);
}

unique_ptr<FunctionData> BindFit(ClientContext &context, TableFunctionBindInput &input, vector<LogicalType> &types,
                                 vector<Identifier> &names, const char *fn) {
	auto data = make_uniq<RpcaData>();
	data->fn = fn;
	data->table = RelationNameArgument(input, 0, fn, "feature table");
	if (data->table.empty()) {
		throw BinderException("%s: the feature table's name must not be empty", fn);
	}
	if (data->Phylo()) {
		// both names are checked for a CTE before either relation is looked up
		data->tree = RelationNameArgument(input, 1, fn, "tree");
		if (data->tree.empty()) {
			throw BinderException("%s: the tree's name must not be empty", fn);
		}
	}
	for (const auto &kv : input.named_parameters) {
		const auto key = StringUtil::Lower(kv.first.GetIdentifierName());
		if (kv.second.IsNull()) {
			throw BinderException("%s: %s must not be NULL", fn, key);
		}
		if (key == "n_components") {
			data->n_components = kv.second.GetValue<int32_t>();
		} else if (key == "max_iterations") {
			data->max_iterations = kv.second.GetValue<int32_t>();
		}
	}
	if (data->n_components < 2) {
		throw BinderException("%s: n_components must be at least 2 (got %d)", fn, data->n_components);
	}
	if (data->max_iterations < 1) {
		throw BinderException("%s: max_iterations must be at least 1 (got %d)", fn, data->max_iterations);
	}
	LogicalType feature_raw = LogicalType::VARCHAR;
	data->sample_id_type = ProbeFeatureTableIdType(context, data->table, fn, nullptr, &feature_raw);
	data->feature_id_type = ResolveSampleIdOutputType(feature_raw);
	if (data->Phylo()) {
		RejectTreeAs(fn, data->tree, data->table, "pass the feature table and the tree as two relations");
		// a tip's feature_id is its name, so feature ids come out in the tree's name type
		data->tree_name_type = BindTree(context, fn, data->tree).name_type;
	}
	DeclareFitSchema(*data, types, names);
	return std::move(data);
}

unique_ptr<FunctionData> RpcaBind(ClientContext &context, TableFunctionBindInput &input, vector<LogicalType> &types,
                                  vector<Identifier> &names) {
	return BindFit(context, input, types, names, kRpca);
}

unique_ptr<FunctionData> PhyloRpcaBind(ClientContext &context, TableFunctionBindInput &input,
                                       vector<LogicalType> &types, vector<Identifier> &names) {
	return BindFit(context, input, types, names, kPhyloRpca);
}

// The feature table as sparse (samples x features) rows, ids in text order,
// duplicate cells summed, zero cells absent.
struct SparseTable {
	std::vector<std::string> sample_ids;
	std::vector<std::string> feature_ids;
	miint::rpca::SparseRows counts;
};

SparseTable ReadSparse(ClientContext &context, const RpcaData &data) {
	const auto rows = ReadFeatureTable(context, data.table, data.fn);
	SparseTable t;
	for (const auto &r : rows) {
		if (!(r.count >= 0.0) || std::isinf(r.count)) {
			throw InvalidInputException("%s: values must be finite and non-negative, but sample '%s' has %g of "
			                            "feature '%s'",
			                            data.fn, r.sample_id, r.count, r.feature_id);
		}
		if (r.count > 0.0) {
			t.sample_ids.push_back(r.sample_id);
			t.feature_ids.push_back(r.feature_id);
		}
	}
	for (auto *ids : {&t.sample_ids, &t.feature_ids}) {
		std::sort(ids->begin(), ids->end());
		ids->erase(std::unique(ids->begin(), ids->end()), ids->end());
	}
	std::unordered_map<std::string_view, uint32_t> s_index, f_index;
	for (uint32_t i = 0; i < t.sample_ids.size(); ++i) {
		s_index.emplace(t.sample_ids[i], i);
	}
	for (uint32_t j = 0; j < t.feature_ids.size(); ++j) {
		f_index.emplace(t.feature_ids[j], j);
	}
	struct Cell {
		uint32_t sample, feature;
		double count;
	};
	std::vector<Cell> cells;
	cells.reserve(rows.size());
	for (const auto &r : rows) {
		if (r.count > 0.0) {
			cells.push_back({s_index.at(r.sample_id), f_index.at(r.feature_id), r.count});
		}
	}
	std::sort(cells.begin(), cells.end(), [](const Cell &a, const Cell &b) {
		return a.sample != b.sample ? a.sample < b.sample : a.feature < b.feature;
	});
	auto &c = t.counts;
	c.n = static_cast<uint32_t>(t.sample_ids.size());
	c.m = static_cast<uint32_t>(t.feature_ids.size());
	c.row_start.assign(c.n + 1, 0);
	for (size_t e = 0; e < cells.size(); ++e) {
		if (e > 0 && cells[e].sample == cells[e - 1].sample && cells[e].feature == cells[e - 1].feature) {
			c.val.back() += cells[e].count;
			continue;
		}
		c.col.push_back(cells[e].feature);
		c.val.push_back(cells[e].count);
		++c.row_start[cells[e].sample + 1];
	}
	for (uint32_t r = 0; r < c.n; ++r) {
		c.row_start[r + 1] += c.row_start[r];
	}
	return t;
}

void RequireRank(const RpcaData &data, size_t n, size_t m, const char *features) {
	if (static_cast<size_t>(data.n_components) + 1 > std::min(n, m)) {
		throw InvalidInputException("%s: n_components (%d) must be at most 1 less than the number of samples (%d) "
		                            "and of %s (%d)",
		                            data.fn, data.n_components, static_cast<int64_t>(n), features,
		                            static_cast<int64_t>(m));
	}
}

// phylo_rpca's features: the tree's nodes above the table's tips.
miint::rpca::NodeFeatures ReadNodeFeatures(ClientContext &context, const RpcaData &data, const SparseTable &table,
                                           std::vector<int64_t> &node_ids) {
	TipMatches tips;
	for (const auto &name : table.feature_ids) {
		tips.emplace(name, TipMatch {});
	}
	std::vector<double> branch_length;
	auto tree = ReadIndexedTree(context, data.fn, data.tree, tips, data.tree_name_type,
	                            miint::LengthPolicy::UnknownAllowed, "used", &branch_length);
	RequireUnambiguousTips(data.fn, data.tree, tips, "each feature");
	std::vector<uint32_t> tip_of_column;
	tip_of_column.reserve(table.feature_ids.size());
	for (const auto &name : table.feature_ids) {
		const auto &match = tips.at(name);
		if (match.count == 0) {
			throw InvalidInputException("%s: feature '%s' is not a tip of the tree '%s'", data.fn, name, data.tree);
		}
		tip_of_column.push_back(match.node);
	}
	node_ids = std::move(tree.node_ids);
	return miint::rpca::BuildNodeFeatures(tree.index, branch_length, tip_of_column, table.counts);
}

unique_ptr<GlobalTableFunctionState> RpcaInitGlobal(ClientContext &context, TableFunctionInitInput &input) {
	const auto &data = input.bind_data->Cast<RpcaData>();
	auto state = make_uniq<RpcaState>();
	SparseTable table = ReadSparse(context, data);
	const auto n = table.counts.n;
	try {
		miint::rpca::SparseRows rclr;
		if (data.Phylo()) {
			std::vector<int64_t> node_ids;
			const auto nodes = ReadNodeFeatures(context, data, table, node_ids);
			RequireRank(data, n, nodes.node.size(), "tree nodes");
			for (size_t f = 0; f < nodes.node.size(); ++f) {
				state->node_index.push_back(node_ids[nodes.node[f]]);
			}
			state->column = nodes.column;
			rclr = miint::rpca::Rclr(nodes.counts, nodes.branch_length.data());
		} else {
			RequireRank(data, n, table.counts.m, "features");
			for (uint32_t j = 0; j < table.counts.m; ++j) {
				state->column.push_back(j);
			}
			rclr = miint::rpca::Rclr(table.counts);
		}
		table.counts = miint::rpca::SparseRows();
		state->ord = miint::rpca::Rpca(rclr, static_cast<uint32_t>(data.n_components),
		                               static_cast<uint32_t>(data.max_iterations));
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: %s", data.fn, e.what());
	}
	state->sample_ids = std::move(table.sample_ids);
	state->feature_ids = std::move(table.feature_ids);
	return std::move(state);
}

void RpcaExecute(ClientContext &, TableFunctionInput &input, DataChunk &output) {
	const auto &data = input.bind_data->Cast<RpcaData>();
	auto &state = input.global_state->Cast<RpcaState>();
	const size_t total = static_cast<size_t>(2 * state.ord.n + state.ord.m) * state.ord.k;
	const idx_t count = MinValue<idx_t>(STANDARD_VECTOR_SIZE, total - state.cursor);
	idx_t col = 0;
	auto &matrix = output.data[col++];
	auto &sample_id = output.data[col++];
	auto &feature_id = output.data[col++];
	Vector *node_index = data.Phylo() ? &output.data[col++] : nullptr;
	auto axis = FlatVector::GetDataMutable<int32_t>(output.data[col++]);
	auto coordinate = FlatVector::GetDataMutable<double>(output.data[col++]);
	auto &eigenvalue = output.data[col++];
	auto &proportion = output.data[col++];
	const LogicalType &feature_type = data.Phylo() ? data.tree_name_type : data.feature_id_type;
	// one copy of each `matrix` value per chunk
	string_t block_names[3];
	for (int b = 0; b < 3; ++b) {
		block_names[b] = StringVector::AddString(matrix, kBlockNames[b]);
	}
	const auto &ord = state.ord;
	const size_t k = ord.k;
	const size_t features_from = ord.n * k, weights_from = (ord.n + ord.m) * k;
	for (idx_t r = 0; r < count; ++r) {
		const size_t pos = state.cursor + r;
		const Block block = pos < features_from  ? Block::SAMPLES
		                    : pos < weights_from ? Block::FEATURES
		                                         : Block::SAMPLE_WEIGHTS;
		const size_t offset = pos - (block == Block::SAMPLES    ? 0
		                             : block == Block::FEATURES ? features_from
		                                                        : weights_from);
		const size_t id = offset / k;
		const auto a = static_cast<int32_t>(offset % k);
		FlatVector::GetDataMutable<string_t>(matrix)[r] = block_names[static_cast<uint8_t>(block)];
		if (block == Block::FEATURES) {
			FlatVector::SetNull(sample_id, r, true);
			const int64_t column = state.column[id];
			if (column < 0) {
				FlatVector::SetNull(feature_id, r, true);
			} else {
				EmitIdCell(feature_id, r, state.feature_ids[column], feature_type);
			}
		} else {
			EmitIdCell(sample_id, r, state.sample_ids[id], data.sample_id_type);
			FlatVector::SetNull(feature_id, r, true);
		}
		if (node_index) {
			if (block == Block::FEATURES) {
				FlatVector::GetDataMutable<int64_t>(*node_index)[r] = state.node_index[id];
			} else {
				FlatVector::SetNull(*node_index, r, true);
			}
		}
		axis[r] = a;
		const auto &values = block == Block::SAMPLES    ? ord.samples
		                     : block == Block::FEATURES ? ord.features
		                                                : ord.sample_weights;
		coordinate[r] = values[offset];
		if (block == Block::SAMPLE_WEIGHTS) {
			FlatVector::SetNull(eigenvalue, r, true);
			FlatVector::SetNull(proportion, r, true);
		} else {
			FlatVector::GetDataMutable<double>(eigenvalue)[r] = ord.eigenvalues[a];
			FlatVector::GetDataMutable<double>(proportion)[r] = ord.proportion_explained[a];
		}
	}
	state.cursor += count;
	output.SetChildCardinality(count);
}

// ── rpca_distances(fit) ──────────────────────────────────────────────────────

struct DistancesData : public TableFunctionData {
	std::string fit;
	LogicalType sample_id_type = LogicalType::VARCHAR;
};

struct DistancesState : public GlobalTableFunctionState {
	std::vector<std::string> sample_ids;
	std::vector<double> points; // n x k row-major: the fit's sample weights
	uint32_t k = 0;
	uint32_t i = 0;
	uint32_t j = 1;

	idx_t MaxThreads() const override {
		return 1;
	}
};

const char *kWeightsQuery = " WHERE matrix = 'sample_weights' AND sample_id IS NOT NULL"
                            " AND axis IS NOT NULL AND coordinate IS NOT NULL";

unique_ptr<FunctionData> DistancesBind(ClientContext &context, TableFunctionBindInput &input,
                                       vector<LogicalType> &types, vector<Identifier> &names) {
	auto data = make_uniq<DistancesData>();
	data->fit = RelationNameArgument(input, 0, kRpcaDistances, "fit");
	const auto columns = GetTableOrViewColumns(context, data->fit, "Fit");
	LogicalType id_type;
	for (const char *column : {"matrix", "axis", "coordinate"}) {
		LogicalType ignored;
		if (!FindColumnType(columns, column, ignored)) {
			throw BinderException("%s: '%s' is not an rpca or phylo_rpca fit: it has no '%s' column", kRpcaDistances,
			                      data->fit, column);
		}
	}
	if (!FindColumnType(columns, "sample_id", id_type)) {
		throw BinderException("%s: '%s' is not an rpca or phylo_rpca fit: it has no 'sample_id' column", kRpcaDistances,
		                      data->fit);
	}
	data->sample_id_type = ResolveSampleIdOutputType(id_type);
	names.emplace_back("sample_a");
	types.emplace_back(data->sample_id_type);
	names.emplace_back("sample_b");
	types.emplace_back(data->sample_id_type);
	names.emplace_back("distance");
	types.emplace_back(LogicalType::DOUBLE);
	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> DistancesInitGlobal(ClientContext &context, TableFunctionInitInput &input) {
	const auto &data = input.bind_data->Cast<DistancesData>();
	auto conn = MakeReadOnlyHelperConnection(context);
	auto result = conn.Query("SELECT sample_id::VARCHAR, axis::INTEGER, coordinate::DOUBLE FROM " +
	                         SQLIdentifier::ToString(data.fit) + kWeightsQuery);
	if (result->HasError()) {
		throw InvalidInputException("%s: failed to read the fit '%s': %s", kRpcaDistances, data.fit,
		                            result->GetError());
	}
	std::unordered_map<std::string, std::unordered_map<int32_t, double>> weights;
	int32_t max_axis = -1;
	while (auto chunk = result->Fetch()) {
		if (chunk->size() == 0) {
			break;
		}
		for (idx_t r = 0; r < chunk->size(); ++r) {
			const auto id = chunk->GetValue(0, r).GetValue<std::string>();
			const auto axis = chunk->GetValue(1, r).GetValue<int32_t>();
			if (axis < 0) {
				throw InvalidInputException("%s: the fit '%s' has a negative axis", kRpcaDistances, data.fit);
			}
			if (!weights[id].emplace(axis, chunk->GetValue(2, r).GetValue<double>()).second) {
				throw InvalidInputException("%s: the fit '%s' has sample '%s''s axis %d twice", kRpcaDistances,
				                            data.fit, id, axis);
			}
			max_axis = std::max(max_axis, axis);
		}
	}
	if (weights.size() < 2) {
		throw InvalidInputException("%s: the fit '%s' has fewer than 2 samples' sample_weights rows; pass the "
		                            "relation rpca or phylo_rpca returned",
		                            kRpcaDistances, data.fit);
	}
	auto state = make_uniq<DistancesState>();
	for (const auto &w : weights) {
		state->sample_ids.push_back(w.first);
	}
	std::sort(state->sample_ids.begin(), state->sample_ids.end());
	const auto n = static_cast<uint32_t>(state->sample_ids.size());
	const auto k = static_cast<uint32_t>(max_axis + 1);
	std::vector<double> points(static_cast<size_t>(n) * k);
	for (uint32_t i = 0; i < n; ++i) {
		const auto &w = weights.at(state->sample_ids[i]);
		if (w.size() != k) {
			throw InvalidInputException("%s: sample '%s' of the fit '%s' has %d of its %d axes", kRpcaDistances,
			                            state->sample_ids[i], data.fit, static_cast<int64_t>(w.size()),
			                            static_cast<int64_t>(k));
		}
		for (const auto &axis : w) {
			points[static_cast<size_t>(i) * k + axis.first] = axis.second;
		}
	}
	state->points = std::move(points);
	state->k = k;
	return std::move(state);
}

void DistancesExecute(ClientContext &, TableFunctionInput &input, DataChunk &output) {
	const auto &data = input.bind_data->Cast<DistancesData>();
	auto &state = input.global_state->Cast<DistancesState>();
	const auto n = static_cast<uint32_t>(state.sample_ids.size());
	auto distance = FlatVector::GetDataMutable<double>(output.data[2]);
	idx_t count = 0;
	for (; count < STANDARD_VECTOR_SIZE && state.i + 1 < n; ++count) {
		EmitIdCell(output.data[0], count, state.sample_ids[state.i], data.sample_id_type);
		EmitIdCell(output.data[1], count, state.sample_ids[state.j], data.sample_id_type);
		distance[count] = miint::rpca::RowDistance(state.points, state.k, state.i, state.j);
		if (++state.j == n) {
			++state.i;
			state.j = state.i + 1;
		}
	}
	output.SetChildCardinality(count);
}

} // namespace

void RegisterRpca(ExtensionLoader &loader) {
	TableFunction rpca(kRpca, {LogicalType::VARCHAR}, RpcaExecute, RpcaBind, RpcaInitGlobal);
	AddNamedParameter(rpca, "n_components", LogicalType::INTEGER);
	AddNamedParameter(rpca, "max_iterations", LogicalType::INTEGER);
	::miint::reference::Register(loader, std::move(rpca));

	TableFunction phylo(kPhyloRpca, {LogicalType::VARCHAR, LogicalType::VARCHAR}, RpcaExecute, PhyloRpcaBind,
	                    RpcaInitGlobal);
	AddNamedParameter(phylo, "n_components", LogicalType::INTEGER);
	AddNamedParameter(phylo, "max_iterations", LogicalType::INTEGER);
	::miint::reference::Register(loader, std::move(phylo));

	TableFunction distances(kRpcaDistances, {LogicalType::VARCHAR}, DistancesExecute, DistancesBind,
	                        DistancesInitGlobal);
	::miint::reference::Register(loader, std::move(distances));
}

} // namespace duckdb
