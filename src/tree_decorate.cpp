#include "tree_decorate.hpp"

#include "TaxonomyDecorator.hpp"
#include "TaxonomyStore.hpp"
#include "TreeIndex.hpp"
#include "catalog_utils.hpp"
#include "id_column_utils.hpp"
#include "miint_named_parameter.hpp"
#include "read_newick.hpp"
#include "taxonomy_relation.hpp"
#include "tree_function_utils.hpp"
#include "tree_table_reader.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/exception/binder_exception.hpp"
#include "duckdb/common/vector/flat_vector.hpp"

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace duckdb {

namespace {

constexpr size_t kRanks = miint::kLineageRanks.size();

constexpr char kDecorate[] = "tree_decorate";
constexpr char kDiagnostics[] = "tree_decorate_diagnostics";
constexpr char kScores[] = "tree_decorate_scores";
constexpr char kLineages[] = "tree_lineages";

// =============================================================================
// The tree, as both kinds of function read it.
// =============================================================================

std::string RelationArgument(const char *fn, TableFunctionBindInput &input, idx_t i, const char *what) {
	if (input.inputs[i].IsNull()) {
		throw BinderException("%s: the %s must be a relation name, not NULL", fn, what);
	}
	std::string relation = input.inputs[i].ToString();
	RejectCTERelationName(input, relation);
	return relation;
}

// A tree table's columns, as bound.
struct TreeColumns {
	// VARCHAR, BIGINT or UUID: the type tip names are matched and emitted in.
	LogicalType name_type;
	bool has_label = false;
	bool has_branch_length = false;
	bool has_edge_id = false;
};

TreeColumns BindTree(ClientContext &context, const char *fn, const std::string &tree) {
	ValidateTreeTableSchema(context, tree);
	const auto columns = GetTableOrViewColumns(context, tree, "Tree table");
	TreeColumns out;
	out.name_type = TipNameType(fn, tree, columns);
	out.has_label = BindLabelColumn(fn, tree, columns);
	out.has_branch_length = HasColumn(columns, "branch_length");
	out.has_edge_id = HasColumn(columns, "edge_id");
	return out;
}

// A tree's rows, by dense index (ascending node_index).
struct TreeRows {
	std::vector<int64_t> node_ids;
	// Each node's name as text (as ExtractIdColumnAsStrings writes it); nullopt for NULL.
	std::vector<std::optional<std::string>> names;
	// Each node's label; empty when the tree has no label column.
	std::vector<std::optional<std::string>> labels;
	// branch_length and edge_id as read, for a function that returns the rows; empty otherwise.
	std::vector<std::optional<double>> branch_lengths;
	std::vector<std::optional<int64_t>> edge_ids;
};

// A tree's index and its rows, apart, since decoration takes the index over (CladeCountIndex).
struct IndexedTreeRows {
	miint::TreeIndex index;
	TreeRows rows;
};

// Read a tree once, each column checked against its bound type (ReadRelation), number its rows
// by node_index (DenseTree) and index it; with `row_values`, keep branch_length and edge_id too.
// A tree that cannot be numbered or indexed is "<fn>: the tree '<tree>' cannot be <use>: <why>".
IndexedTreeRows ReadTree(ClientContext &context, const char *fn, const std::string &tree, const TreeColumns &columns,
                         bool row_values, const char *use) {
	std::vector<std::pair<std::string, LogicalType>> read {{"node_index::BIGINT", LogicalType::BIGINT},
	                                                       {"parent_index::BIGINT", LogicalType::BIGINT},
	                                                       {"name", columns.name_type}};
	const idx_t label_col = read.size();
	if (columns.has_label) {
		read.emplace_back("label", LogicalType::VARCHAR);
	}
	const idx_t length_col = read.size();
	if (row_values) {
		read.emplace_back(columns.has_branch_length ? "branch_length::DOUBLE" : "NULL::DOUBLE", LogicalType::DOUBLE);
		read.emplace_back(columns.has_edge_id ? "edge_id::BIGINT" : "NULL::BIGINT", LogicalType::BIGINT);
	}

	std::vector<int64_t> ids, parent_ids;
	std::vector<bool> has_parent;
	std::vector<std::optional<std::string>> names, labels;
	std::vector<std::optional<double>> length_values;
	std::vector<std::optional<int64_t>> edge_values;
	std::vector<std::string> name_text;
	std::vector<bool> name_null;
	ReadRelation(
	    context, fn, tree, read,
	    [&](DataChunk &chunk) {
		    UnifiedVectorFormat node_data, parent_data, label_data, length_data, edge_data;
		    chunk.data[0].ToUnifiedFormat(node_data);
		    chunk.data[1].ToUnifiedFormat(parent_data);
		    ExtractIdColumnAsStrings(chunk, 2, columns.name_type, name_text, name_null);
		    if (columns.has_label) {
			    chunk.data[label_col].ToUnifiedFormat(label_data);
		    }
		    if (row_values) {
			    chunk.data[length_col].ToUnifiedFormat(length_data);
			    chunk.data[length_col + 1].ToUnifiedFormat(edge_data);
		    }
		    for (idx_t i = 0; i < chunk.size(); i++) {
			    const auto ni = node_data.sel->get_index(i);
			    if (!node_data.validity.RowIsValid(ni)) {
				    throw InvalidInputException("%s: the tree '%s' cannot be %s: a row's node_index is NULL", fn, tree,
				                                use);
			    }
			    ids.push_back(UnifiedVectorFormat::GetData<int64_t>(node_data)[ni]);
			    const auto pi = parent_data.sel->get_index(i);
			    const bool parent_valid = parent_data.validity.RowIsValid(pi);
			    has_parent.push_back(parent_valid);
			    parent_ids.push_back(parent_valid ? UnifiedVectorFormat::GetData<int64_t>(parent_data)[pi] : 0);
			    names.push_back(name_null[i] ? std::nullopt : std::optional<std::string>(std::move(name_text[i])));
			    if (columns.has_label) {
				    const auto li = label_data.sel->get_index(i);
				    labels.push_back(label_data.validity.RowIsValid(li)
				                         ? std::optional<std::string>(
				                               UnifiedVectorFormat::GetData<string_t>(label_data)[li].GetString())
				                         : std::nullopt);
			    }
			    if (row_values) {
				    const auto bi = length_data.sel->get_index(i);
				    length_values.push_back(
				        length_data.validity.RowIsValid(bi)
				            ? std::optional<double>(UnifiedVectorFormat::GetData<double>(length_data)[bi])
				            : std::nullopt);
				    const auto ei = edge_data.sel->get_index(i);
				    edge_values.push_back(
				        edge_data.validity.RowIsValid(ei)
				            ? std::optional<int64_t>(UnifiedVectorFormat::GetData<int64_t>(edge_data)[ei])
				            : std::nullopt);
			    }
		    }
	    },
	    "tree table");

	IndexedTreeRows out;
	miint::DenseTree dense;
	try {
		// Decoration and emission never read a length, so the index gets none: a length it would
		// refuse cannot stop them.
		std::vector<double> lengths(ids.size(), 0.0);
		dense = miint::DenseTree::FromRows(ids, std::move(parent_ids), std::move(has_parent), std::move(lengths));
		out.index = miint::TreeIndex::Build(dense.parent, dense.branch_length, &dense.node_ids,
		                                    miint::LengthPolicy::UnknownAllowed);
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: the tree '%s' cannot be %s: %s", fn, tree, use, e.what());
	}
	// The rows came in the relation's order; the index numbers them by node_index.
	const size_t n = ids.size();
	out.rows.names.resize(n);
	out.rows.labels.resize(columns.has_label ? n : 0);
	out.rows.branch_lengths.resize(row_values ? n : 0);
	out.rows.edge_ids.resize(row_values ? n : 0);
	for (size_t i = 0; i < n; i++) {
		const uint32_t v = dense.find(ids[i]);
		out.rows.names[v] = std::move(names[i]);
		if (columns.has_label) {
			out.rows.labels[v] = std::move(labels[i]);
		}
		if (row_values) {
			out.rows.branch_lengths[v] = length_values[i];
			out.rows.edge_ids[v] = edge_values[i];
		}
	}
	out.rows.node_ids = std::move(dense.node_ids);
	return out;
}

// A tip's name is its id, so it is never NULL or empty and is on one tip only. Returns the tips by
// ascending node.
std::vector<uint32_t> CheckTipNames(const char *fn, const std::string &tree_name, const IndexedTreeRows &tree) {
	const auto &rows = tree.rows;
	std::vector<uint32_t> tips;
	std::unordered_map<std::string_view, uint32_t> count;
	for (uint32_t v = 0; v < rows.names.size(); v++) {
		if (!tree.index.is_tip(v)) {
			continue;
		}
		const auto &name = rows.names[v];
		if (!name) {
			throw InvalidInputException("%s: the tip with node_index %d in tree '%s' has a NULL name", fn,
			                            rows.node_ids[v], tree_name);
		}
		if (name->empty()) {
			throw InvalidInputException("%s: the tip with node_index %d in tree '%s' has an empty name", fn,
			                            rows.node_ids[v], tree_name);
		}
		count[*name]++;
		tips.push_back(v);
	}
	for (const uint32_t v : tips) {
		const uint32_t c = count[*rows.names[v]];
		if (c > 1) {
			throw InvalidInputException(
			    "%s: tip name '%s' is on %d tips of the tree '%s'; a tip's name is its id, so it must be on one tip",
			    fn, *rows.names[v], static_cast<int64_t>(c), tree_name);
		}
	}
	return tips;
}

// The tips below `node`, by ascending node. `node_at` is the index's nodes by preorder position.
std::vector<uint32_t> TipsBelow(const miint::TreeIndex &tree, const std::vector<uint32_t> &node_at, uint32_t node) {
	std::vector<uint32_t> tips;
	for (uint32_t p = tree.pre(node); p <= tree.last(node); p++) {
		if (tree.is_tip(node_at[p])) {
			tips.push_back(node_at[p]);
		}
	}
	std::sort(tips.begin(), tips.end());
	return tips;
}

std::vector<uint32_t> NodesByPreorder(const miint::TreeIndex &tree) {
	std::vector<uint32_t> node_at(tree.size());
	for (uint32_t v = 0; v < tree.size(); v++) {
		node_at[tree.pre(v)] = v;
	}
	return node_at;
}

// The name a label gives at `rank`, or nullptr.
const std::string *NameAtRank(const std::vector<miint::LabelPart> &label, size_t rank) {
	for (const auto &part : label) {
		if (part.rank == rank) {
			return &part.name;
		}
	}
	return nullptr;
}

void SetText(Vector &out, idx_t row, std::optional<std::string_view> text) {
	auto &validity = FlatVector::ValidityMutable(out);
	if (!text) {
		validity.SetInvalid(row);
		return;
	}
	FlatVector::GetDataMutable<string_t>(out)[row] = StringVector::AddString(out, text->data(), text->size());
	validity.SetValid(row);
}

template <class T>
void SetValue(Vector &out, idx_t row, const std::optional<T> &value) {
	if (value) {
		FlatVector::GetDataMutable<T>(out)[row] = *value;
		FlatVector::ValidityMutable(out).SetValid(row);
	} else {
		FlatVector::ValidityMutable(out).SetInvalid(row);
	}
}

// An id cell in the tree's name type, or NULL.
void SetId(Vector &out, idx_t row, const std::optional<std::string> &id, const LogicalType &type) {
	if (id) {
		EmitIdCell(out, row, *id, type);
	} else {
		FlatVector::ValidityMutable(out).SetInvalid(row);
	}
}

// =============================================================================
// tree_decorate, tree_decorate_diagnostics and tree_decorate_scores: one Bind and one run of the
// stages, three outputs.
// =============================================================================

enum class DecorateOutput { kTree, kDiagnostics, kScores };

struct DecorateBindData : public TableFunctionData {
	std::string tree;
	std::string taxonomy;
	TreeColumns tree_columns;
	TaxonomyColumns taxonomy_columns;
	uint32_t min_count = 2;
	std::vector<std::string> bad_name_tokens;
};

struct DiagnosticRow {
	std::string_view kind;
	std::optional<std::string_view> rank;
	std::optional<std::string> name;
	std::optional<int64_t> node_index;
	std::optional<std::string> feature_id;
	std::optional<std::string> detail;
};

struct ScoreRow {
	const char *rank;
	std::string name;
	int64_t node_index;
	double f1;
	int64_t clade_count;
	int64_t informative_tip_count;
	int64_t total;
};

struct DecorateState : public GlobalTableFunctionState {
	// tree_decorate: the tree's rows, and per node its parent, whether it is a tip, and its label
	// ("" for none).
	TreeRows tree;
	std::vector<uint32_t> parent;
	std::vector<bool> is_tip;
	std::vector<std::string> labels;
	std::vector<DiagnosticRow> diagnostics;
	std::vector<ScoreRow> scores;
	idx_t next = 0;

	idx_t MaxThreads() const override {
		return 1;
	}
};

const char *NotPlacedDetail(miint::NotPlacedReason reason) {
	switch (reason) {
	case miint::NotPlacedReason::kNeverEligible:
		return "never eligible";
	case miint::NotPlacedReason::kNeverRankSafe:
		return "never rank-safe";
	case miint::NotPlacedReason::kBlockedByContiguity:
		return "blocked by contiguity";
	}
	throw InternalException("unknown NotPlacedReason");
}

template <const char *kFn, DecorateOutput kOutput>
unique_ptr<FunctionData> DecorateBind(ClientContext &context, TableFunctionBindInput &input,
                                      vector<LogicalType> &return_types, vector<Identifier> &names) {
	auto data = make_uniq<DecorateBindData>();
	data->tree = RelationArgument(kFn, input, 0, "tree");
	data->taxonomy = RelationArgument(kFn, input, 1, "taxonomy");

	// Schemas only: no rows are read until InitGlobal (docs/internals/architecture.md).
	data->tree_columns = BindTree(context, kFn, data->tree);
	RejectTreeAs(kFn, data->tree, data->taxonomy, "pass the taxonomy as a relation of its own");
	data->taxonomy_columns = BindTaxonomyColumns(
	    kFn, data->taxonomy, GetTableOrViewColumns(context, data->taxonomy, std::string(kFn) + ": taxonomy table"));
	// A VARCHAR tree matches ids of any type by their text; a typed tree only its own type, since an
	// id matched by text could name a different value.
	const auto &name_type = data->tree_columns.name_type;
	const auto &id_type = data->taxonomy_columns.id_type;
	if (name_type.id() != LogicalTypeId::VARCHAR && id_type != name_type) {
		throw BinderException("%s: the taxonomy's feature_id is %s, but the tree's names are %s; cast feature_id to %s",
		                      kFn, id_type.ToString(), name_type.ToString(), name_type.ToString());
	}

	auto min_count = input.named_parameters.find(Identifier("min_count"));
	if (min_count != input.named_parameters.end() && !min_count->second.IsNull()) {
		const int value = min_count->second.GetValue<int>();
		if (value < 1) {
			throw BinderException("%s: min_count must be at least 1, not %d", kFn, value);
		}
		data->min_count = static_cast<uint32_t>(value);
	}
	auto tokens = input.named_parameters.find(Identifier("bad_name_tokens"));
	if (tokens == input.named_parameters.end() || tokens->second.IsNull()) {
		data->bad_name_tokens = miint::DefaultBadNameTokens();
	} else {
		for (const auto &token : ListValue::GetChildren(tokens->second)) {
			if (token.IsNull()) {
				throw BinderException("%s: a bad-name token is NULL", kFn);
			}
			auto text = StringValue::Get(token);
			if (text.empty()) {
				throw BinderException("%s: a bad-name token is empty, which would match every name", kFn);
			}
			data->bad_name_tokens.push_back(std::move(text));
		}
	}

	auto add = [&](const char *name, const LogicalType &type) {
		names.emplace_back(name);
		return_types.push_back(type);
	};
	switch (kOutput) {
	case DecorateOutput::kTree: {
		std::vector<std::string> schema_names;
		std::vector<LogicalType> schema_types;
		ReadNewickTableFunction::GetSchema(schema_names, schema_types, false);
		schema_types[1] = name_type;
		for (size_t i = 0; i < schema_names.size(); i++) {
			add(schema_names[i].c_str(), schema_types[i]);
		}
		add("label", LogicalType::VARCHAR);
		break;
	}
	case DecorateOutput::kDiagnostics:
		add("kind", LogicalType::VARCHAR);
		add("rank", LogicalType::VARCHAR);
		add("name", LogicalType::VARCHAR);
		add("node_index", LogicalType::BIGINT);
		add("feature_id", name_type);
		add("detail", LogicalType::VARCHAR);
		break;
	case DecorateOutput::kScores:
		add("rank", LogicalType::VARCHAR);
		add("name", LogicalType::VARCHAR);
		add("node_index", LogicalType::BIGINT);
		add("f1", LogicalType::DOUBLE);
		add("clade_count", LogicalType::BIGINT);
		add("informative_tip_count", LogicalType::BIGINT);
		add("total", LogicalType::BIGINT);
		break;
	}
	return std::move(data);
}

// The repeats of a rank on a path in the decorated labels, one row per tip below each, by repeat
// (ascending node, then rank) and then tip.
void AddRepeatDiagnostics(const miint::TreeIndex &tree, const TreeRows &rows,
                          const std::vector<miint::NodeLabel> &labels, const miint::TaxonomyStore &store,
                          std::vector<DiagnosticRow> &out) {
	std::vector<std::vector<miint::LabelPart>> parts(labels.size());
	for (size_t v = 0; v < labels.size(); v++) {
		for (const auto &rank_name : labels[v]) {
			parts[v].push_back({rank_name.rank, store.NameText(rank_name.rank, rank_name.name)});
		}
	}
	const auto lineages = miint::EmitLineages(tree, parts);
	if (lineages.repeats.empty()) {
		return;
	}
	const auto node_at = NodesByPreorder(tree);
	for (const auto &repeat : lineages.repeats) {
		const std::string detail = *NameAtRank(parts[repeat.ancestor], repeat.rank) + " at node " +
		                           std::to_string(rows.node_ids[repeat.ancestor]) + ", " +
		                           *NameAtRank(parts[repeat.node], repeat.rank) + " at node " +
		                           std::to_string(rows.node_ids[repeat.node]);
		for (const uint32_t tip : TipsBelow(tree, node_at, repeat.node)) {
			out.push_back({"repeated_rank_on_path", miint::kLineageRanks[repeat.rank].column, std::nullopt,
			               std::nullopt, rows.names[tip], detail});
		}
	}
}

// The taxonomy, read and checked (TaxonomyStore's errors, prefixed with `fn`).
miint::TaxonomyStore ReadStore(ClientContext &context, const char *fn, const DecorateBindData &bind) {
	std::vector<miint::TaxonomyRow> rows;
	std::vector<bool> id_null;
	ReadTaxonomy(context, fn, bind.taxonomy, bind.taxonomy_columns, rows, id_null);
	// TaxonomyStore sees a NULL id as the empty text it was read as, so it is named here.
	const auto null_id = std::find(id_null.begin(), id_null.end(), true);
	if (null_id != id_null.end()) {
		throw InvalidInputException("%s: taxonomy '%s': row %d has a NULL feature_id", fn, bind.taxonomy,
		                            static_cast<int64_t>(null_id - id_null.begin() + 1));
	}
	try {
		return miint::TaxonomyStore(rows, bind.bad_name_tokens);
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: %s", fn, e.what());
	}
}

// What the inputs held that decoration passes over: lineages cleaning cut or emptied, ids on one
// side only, and the tree's own internal labels, which decoration replaces.
void AddInputDiagnostics(const miint::TaxonomyStore &store, const IndexedTreeRows &indexed,
                         const std::vector<uint32_t> &tips, const std::vector<std::optional<size_t>> &row_of_node,
                         std::vector<DiagnosticRow> &out) {
	const auto &tree = indexed.rows;
	for (const auto &cut : store.Truncations()) {
		out.push_back({"lineage_truncated", miint::kLineageRanks[cut.rank].column, std::nullopt, std::nullopt,
		               store.FeatureId(cut.row), cut.token});
	}
	for (const size_t row : store.WipedRows()) {
		out.push_back({"lineage_wiped", std::nullopt, std::nullopt, std::nullopt, store.FeatureId(row), std::nullopt});
	}
	std::vector<bool> row_on_tip(store.RowCount(), false);
	for (const uint32_t v : tips) {
		if (row_of_node[v]) {
			row_on_tip[*row_of_node[v]] = true;
		}
	}
	for (size_t row = 0; row < store.RowCount(); row++) {
		if (!row_on_tip[row]) {
			out.push_back(
			    {"taxonomy_without_tip", std::nullopt, std::nullopt, std::nullopt, store.FeatureId(row), std::nullopt});
		}
	}
	for (const uint32_t v : tips) {
		if (!row_of_node[v]) {
			out.push_back(
			    {"tip_without_taxonomy", std::nullopt, std::nullopt, std::nullopt, tree.names[v], std::nullopt});
		}
	}
	for (uint32_t v = 0; v < tree.names.size(); v++) {
		if (indexed.index.is_tip(v)) {
			continue;
		}
		for (const auto *text : {&tree.names[v], tree.labels.empty() ? nullptr : &tree.labels[v]}) {
			if (text && *text && !(*text)->empty()) {
				out.push_back(
				    {"internal_label_discarded", std::nullopt, std::nullopt, tree.node_ids[v], std::nullopt, **text});
			}
		}
	}
}

// What the stages passed over: names placed nowhere, inversions, and the ranks they repeat on a
// path.
void AddStageDiagnostics(const miint::DecorateResult &result, const miint::TaxonomyStore &store,
                         const miint::TreeIndex &tree, const TreeRows &rows, std::vector<DiagnosticRow> &out) {
	for (const auto &name : result.assignment.NotPlaced()) {
		out.push_back({"name_not_placed", miint::kLineageRanks[name.rank].column, store.NameText(name.rank, name.name),
		               std::nullopt, std::nullopt, NotPlacedDetail(name.reason)});
	}
	for (const auto &inv : result.inverted) {
		out.push_back({"inverted_rank_backfill", miint::kLineageRanks[inv.rank].column,
		               store.NameText(inv.rank, inv.name), rows.node_ids[inv.node], std::nullopt,
		               "its nearest named ancestor, node " + std::to_string(rows.node_ids[inv.ancestor]) +
		                   ", is named at " + miint::kLineageRanks[inv.ancestor_rank].column});
	}
	AddRepeatDiagnostics(tree, rows, result.labels, store, out);
}

template <const char *kFn, DecorateOutput kOutput>
unique_ptr<GlobalTableFunctionState> DecorateInit(ClientContext &context, TableFunctionInitInput &input) {
	auto &bind = input.bind_data->Cast<DecorateBindData>();
	auto state = make_uniq<DecorateState>();

	const auto store = ReadStore(context, kFn, bind);
	auto read = ReadTree(context, kFn, bind.tree, bind.tree_columns, kOutput == DecorateOutput::kTree, "decorated");
	const auto tips = CheckTipNames(kFn, bind.tree, read);
	auto &rows = read.rows;
	const size_t n = rows.names.size();
	std::vector<std::optional<size_t>> row_of_node(n);
	for (const uint32_t v : tips) {
		row_of_node[v] = store.FindRow(*rows.names[v]);
	}
	if (kOutput == DecorateOutput::kDiagnostics) {
		AddInputDiagnostics(store, read, tips, row_of_node, state->diagnostics);
	}

	// Decoration takes the index over; from here on the tree is read through index->Tree().
	std::optional<miint::CladeCountIndex> index;
	std::optional<miint::DecorateResult> result;
	try {
		index.emplace(std::move(read.index), store, row_of_node);
		result.emplace(miint::Decorate(*index, store, bind.min_count));
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: the tree '%s' cannot be decorated: %s", kFn, bind.tree, e.what());
	}
	const auto &indexed = index->Tree();

	switch (kOutput) {
	case DecorateOutput::kTree:
		state->parent.resize(n);
		state->is_tip.resize(n);
		state->labels.resize(n);
		for (uint32_t v = 0; v < n; v++) {
			state->parent[v] = indexed.parent(v);
			state->is_tip[v] = indexed.is_tip(v);
			if (!indexed.is_tip(v)) {
				state->labels[v] = miint::FormatLabel(result->labels[v], store);
			}
		}
		state->tree = std::move(rows);
		break;
	case DecorateOutput::kDiagnostics:
		AddStageDiagnostics(*result, store, indexed, rows, state->diagnostics);
		break;
	case DecorateOutput::kScores:
		for (const auto &s : result->assignment.Scores()) {
			state->scores.push_back({miint::kLineageRanks[s.rank].column, store.NameText(s.rank, s.name),
			                         rows.node_ids[s.node], miint::F1Score::ScoreForReport(s.c, s.m, s.total), s.c, s.m,
			                         s.total});
		}
		break;
	}
	return std::move(state);
}

// How many rows the next output chunk holds, `next` rows of `rows` having been emitted.
idx_t NextBlock(idx_t next, size_t rows) {
	return std::min<idx_t>(STANDARD_VECTOR_SIZE, rows - next);
}

void DecorateTreeExecute(ClientContext &, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind = data_p.bind_data->Cast<DecorateBindData>();
	auto &state = data_p.global_state->Cast<DecorateState>();
	const auto &tree = state.tree;
	const auto &name_type = bind.tree_columns.name_type;
	const idx_t count = NextBlock(state.next, tree.node_ids.size());
	auto node_index = FlatVector::GetDataMutable<int64_t>(output.data[0]);
	auto is_tip = FlatVector::GetDataMutable<bool>(output.data[5]);
	for (idx_t i = 0; i < count; i++) {
		const auto v = static_cast<uint32_t>(state.next + i);
		node_index[i] = tree.node_ids[v];
		if (state.is_tip[v]) {
			SetId(output.data[1], i, tree.names[v], name_type);
		} else if (name_type.id() == LogicalTypeId::VARCHAR) {
			// Internal nodes are unnamed: '' in a VARCHAR tree, as read_newick writes them.
			EmitIdCell(output.data[1], i, "", name_type);
		} else {
			FlatVector::ValidityMutable(output.data[1]).SetInvalid(i);
		}
		SetValue(output.data[2], i, tree.branch_lengths[v]);
		SetValue(output.data[3], i, tree.edge_ids[v]);
		const uint32_t parent = state.parent[v];
		SetValue(output.data[4], i,
		         parent == miint::TreeIndex::NO_PARENT ? std::nullopt : std::optional<int64_t>(tree.node_ids[parent]));
		is_tip[i] = state.is_tip[v];
		SetText(output.data[6], i,
		        state.labels[v].empty() ? std::nullopt : std::optional<std::string_view>(state.labels[v]));
	}
	state.next += count;
	output.SetChildCardinality(count);
}

void DecorateDiagnosticsExecute(ClientContext &, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind = data_p.bind_data->Cast<DecorateBindData>();
	auto &state = data_p.global_state->Cast<DecorateState>();
	const idx_t count = NextBlock(state.next, state.diagnostics.size());
	for (idx_t i = 0; i < count; i++) {
		const auto &row = state.diagnostics[state.next + i];
		SetText(output.data[0], i, row.kind);
		SetText(output.data[1], i, row.rank);
		SetText(output.data[2], i, row.name);
		SetValue(output.data[3], i, row.node_index);
		SetId(output.data[4], i, row.feature_id, bind.tree_columns.name_type);
		SetText(output.data[5], i, row.detail);
	}
	state.next += count;
	output.SetChildCardinality(count);
}

void DecorateScoresExecute(ClientContext &, TableFunctionInput &data_p, DataChunk &output) {
	auto &state = data_p.global_state->Cast<DecorateState>();
	const idx_t count = NextBlock(state.next, state.scores.size());
	for (idx_t i = 0; i < count; i++) {
		const auto &row = state.scores[state.next + i];
		SetText(output.data[0], i, row.rank);
		SetText(output.data[1], i, row.name);
		FlatVector::GetDataMutable<int64_t>(output.data[2])[i] = row.node_index;
		FlatVector::GetDataMutable<double>(output.data[3])[i] = row.f1;
		FlatVector::GetDataMutable<int64_t>(output.data[4])[i] = row.clade_count;
		FlatVector::GetDataMutable<int64_t>(output.data[5])[i] = row.informative_tip_count;
		FlatVector::GetDataMutable<int64_t>(output.data[6])[i] = row.total;
	}
	state.next += count;
	output.SetChildCardinality(count);
}

template <const char *kFn, DecorateOutput kOutput>
TableFunction DecorateFunction(table_function_t execute) {
	TableFunction tf(kFn, {LogicalType::VARCHAR, LogicalType::VARCHAR}, execute, DecorateBind<kFn, kOutput>,
	                 DecorateInit<kFn, kOutput>);
	AddNamedParameter(tf, "min_count", LogicalType::INTEGER);
	AddNamedParameter(tf, "bad_name_tokens", LogicalType::LIST(LogicalType::VARCHAR));
	return tf;
}

// =============================================================================
// tree_lineages
// =============================================================================

struct LineagesBindData : public TableFunctionData {
	std::string tree;
	TreeColumns columns;
	bool allow_repeated_ranks = false;
};

struct LineagesState : public GlobalTableFunctionState {
	std::vector<std::optional<std::string>> names;
	// Each node's label, read; empty for a tip.
	std::vector<std::vector<miint::LabelPart>> labels;
	miint::EmittedLineages lineages;
	idx_t next = 0;

	idx_t MaxThreads() const override {
		return 1;
	}
};

unique_ptr<FunctionData> LineagesBind(ClientContext &context, TableFunctionBindInput &input,
                                      vector<LogicalType> &return_types, vector<Identifier> &names) {
	auto data = make_uniq<LineagesBindData>();
	data->tree = RelationArgument(kLineages, input, 0, "tree");
	// Schemas only: no rows are read until InitGlobal (docs/internals/architecture.md).
	data->columns = BindTree(context, kLineages, data->tree);
	data->allow_repeated_ranks = GetBoolParam(input, "allow_repeated_ranks", false);

	names.emplace_back("feature_id");
	return_types.push_back(data->columns.name_type);
	for (const auto &rank : miint::kLineageRanks) {
		names.emplace_back(rank.column);
		return_types.push_back(LogicalType::VARCHAR);
	}
	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> LineagesInit(ClientContext &context, TableFunctionInitInput &input) {
	auto &bind = input.bind_data->Cast<LineagesBindData>();
	auto state = make_uniq<LineagesState>();
	auto tree = ReadTree(context, kLineages, bind.tree, bind.columns, false, "read");
	CheckTipNames(kLineages, bind.tree, tree);

	// An internal node's label is in the label column when the tree has one, and otherwise in a
	// VARCHAR tree's names; a typed tree's names are ids, never labels.
	const bool labels_in_names = !bind.columns.has_label && bind.columns.name_type.id() == LogicalTypeId::VARCHAR;
	const size_t n = tree.rows.names.size();
	state->labels.resize(n);
	for (uint32_t v = 0; v < n; v++) {
		if (tree.index.is_tip(v)) {
			continue;
		}
		const auto *text = bind.columns.has_label ? &tree.rows.labels[v]
		                   : labels_in_names      ? &tree.rows.names[v]
		                                          : nullptr;
		if (!text || !*text || (*text)->empty()) {
			continue;
		}
		try {
			state->labels[v] = miint::ParseNodeLabel(**text);
		} catch (const std::invalid_argument &e) {
			std::string why = e.what();
			const std::string prefix = "ParseNodeLabel: ";
			if (why.compare(0, prefix.size(), prefix) == 0) {
				why.erase(0, prefix.size());
			}
			throw InvalidInputException("%s: the label of node %d in tree '%s' cannot be read: %s", kLineages,
			                            tree.rows.node_ids[v], bind.tree, why);
		}
	}
	state->lineages = miint::EmitLineages(tree.index, state->labels);

	const auto &repeats = state->lineages.repeats;
	if (!repeats.empty() && !bind.allow_repeated_ranks) {
		const auto &repeat = repeats.front();
		const uint32_t tip = TipsBelow(tree.index, NodesByPreorder(tree.index), repeat.node).front();
		throw InvalidInputException(
		    "%s: tip '%s' has two names at %s on its path: '%s' at node %d and '%s' at node %d; pass "
		    "allow_repeated_ranks := true to take the shallower",
		    kLineages, *tree.rows.names[tip], miint::kLineageRanks[repeat.rank].column,
		    *NameAtRank(state->labels[repeat.ancestor], repeat.rank), tree.rows.node_ids[repeat.ancestor],
		    *NameAtRank(state->labels[repeat.node], repeat.rank), tree.rows.node_ids[repeat.node]);
	}
	state->names = std::move(tree.rows.names);
	return std::move(state);
}

void LineagesExecute(ClientContext &, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind = data_p.bind_data->Cast<LineagesBindData>();
	auto &state = data_p.global_state->Cast<LineagesState>();
	const auto &lineages = state.lineages;
	const idx_t count = NextBlock(state.next, lineages.tips.size());
	for (idx_t i = 0; i < count; i++) {
		const size_t t = state.next + i;
		SetId(output.data[0], i, state.names[lineages.tips[t]], bind.columns.name_type);
		for (size_t r = 0; r < kRanks; r++) {
			const uint32_t holder = lineages.holders[t][r];
			SetText(output.data[r + 1], i,
			        holder == miint::EmittedLineages::kNone
			            ? std::nullopt
			            : std::optional<std::string_view>(*NameAtRank(state.labels[holder], r)));
		}
	}
	state.next += count;
	output.SetChildCardinality(count);
}

} // namespace

void TreeDecorateFunctions::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(DecorateFunction<kDecorate, DecorateOutput::kTree>(DecorateTreeExecute));
	loader.RegisterFunction(DecorateFunction<kDiagnostics, DecorateOutput::kDiagnostics>(DecorateDiagnosticsExecute));
	loader.RegisterFunction(DecorateFunction<kScores, DecorateOutput::kScores>(DecorateScoresExecute));
	TableFunction lineages(kLineages, {LogicalType::VARCHAR}, LineagesExecute, LineagesBind, LineagesInit);
	AddNamedParameter(lineages, "allow_repeated_ranks", LogicalType::BOOLEAN);
	loader.RegisterFunction(lineages);
}

} // namespace duckdb
