#include "tree_promote_to_multifurcation.hpp"

#include "TaxonomyDecorator.hpp"
#include "catalog_utils.hpp"
#include "id_column_utils.hpp"
#include "miint_function_reference.hpp"
#include "miint_named_parameter.hpp"
#include "tree_function_utils.hpp"
#include "tree_table_reader.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/exception/binder_exception.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/parser/parsed_data/create_table_function_info.hpp"

#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace duckdb {

namespace {

constexpr const char *kFn = "tree_promote_to_multifurcation";

struct PromoteBindData : public TreeOutputData {
	PromoteBindData(std::string tree, TreeColumns columns_p, std::string fragments_p, LogicalType fragment_type_p,
	                bool ignore_missing_p)
	    : TreeOutputData(std::move(tree), TreeNameColumns {true, columns_p.name_type, columns_p.has_label}),
	      columns(std::move(columns_p)), fragments(std::move(fragments_p)), fragment_type(std::move(fragment_type_p)),
	      ignore_missing(ignore_missing_p) {
	}
	TreeColumns columns;
	std::string fragments;
	LogicalType fragment_type;
	bool ignore_missing;
};

unique_ptr<FunctionData> Bind(ClientContext &context, TableFunctionBindInput &input, vector<LogicalType> &return_types,
                              vector<Identifier> &names) {
	auto tree = RelationNameArgument(input, 0, kFn, "tree");
	auto fragments = RelationNameArgument(input, 1, kFn, "fragments");
	// Schemas only: no rows are read until InitGlobal (docs/internals/architecture.md).
	auto columns = BindTree(context, kFn, tree);
	RejectTreeAs(kFn, tree, fragments, "pass the fragments as a relation of their own");
	const auto fragment_columns = GetTableOrViewColumns(context, fragments, "Fragments table");
	LogicalType fragment_type;
	if (!FindColumnType(fragment_columns, "fragment_id", fragment_type)) {
		throw BinderException("%s: fragments table '%s' has no 'fragment_id' column", kFn, fragments);
	}
	// Matched by text, so any id type names a tip, whatever the tree's.
	if (!IsAllowedIdType(fragment_type)) {
		throw BinderException("%s: fragment ids must be %s, but they are %s", kFn, AllowedIdTypeList(),
		                      fragment_type.ToString());
	}
	const bool ignore_missing = GetBoolParam(input, "ignore_missing", false);

	AddTreeOutputSchema(columns.name_type, columns.has_label, return_types, names);
	return make_uniq<PromoteBindData>(std::move(tree), std::move(columns), std::move(fragments),
	                                  std::move(fragment_type), ignore_missing);
}

// The fragment ids as text, NULLs skipped.
std::set<std::string> ReadFragmentIds(ClientContext &context, const PromoteBindData &bind) {
	std::set<std::string> ids;
	std::vector<std::string> text;
	std::vector<bool> is_null;
	ReadRelation(
	    context, kFn, bind.fragments, {{"fragment_id", bind.fragment_type}},
	    [&](DataChunk &chunk) {
		    ExtractIdColumnAsStrings(chunk, 0, bind.fragment_type, text, is_null);
		    for (idx_t i = 0; i < chunk.size(); i++) {
			    if (!is_null[i]) {
				    ids.insert(std::move(text[i]));
			    }
		    }
	    },
	    "fragments table");
	return ids;
}

unique_ptr<GlobalTableFunctionState> InitGlobal(ClientContext &context, TableFunctionInitInput &input) {
	auto &bind = input.bind_data->Cast<PromoteBindData>();
	auto state = make_uniq<TreeOutputState>();

	auto tree = ReadTree(context, kFn, bind.tree_table_name, bind.columns, true, "promoted");
	const auto tips = CheckTipNames(kFn, bind.tree_table_name, tree);
	auto &rows = tree.rows;
	const size_t n = rows.node_ids.size();

	// Each fragment id's tip; CheckTipNames has made a tip's name its own.
	std::unordered_map<std::string, uint32_t> tip_of;
	for (const uint32_t v : tips) {
		tip_of.emplace(*rows.names[v], v);
	}
	std::vector<bool> is_fragment(n, false);
	std::vector<std::string> missing;
	for (const auto &id : ReadFragmentIds(context, bind)) {
		const auto found = tip_of.find(id);
		if (found == tip_of.end()) {
			missing.push_back(id);
		} else {
			is_fragment[found->second] = true;
		}
	}
	if (!missing.empty() && !bind.ignore_missing) {
		throw InvalidInputException(
		    "%s: %d fragment id(s) are not tips in the tree '%s': %s; pass ignore_missing := true to skip them", kFn,
		    static_cast<int64_t>(missing.size()), bind.tree_table_name, QuoteSome(missing));
	}

	// Labels move within the column they are read from; a typed tree without a label column has none.
	if (auto *labels = LabelTexts(bind.columns, rows)) {
		try {
			miint::PromoteToMultifurcation(tree.index, *labels, is_fragment, &rows.node_ids);
		} catch (const std::invalid_argument &e) {
			throw InvalidInputException("%s: the tree '%s' cannot be promoted: %s", kFn, bind.tree_table_name,
			                            miint::ErrorReason(e.what(), "PromoteToMultifurcation"));
		}
	}

	// Every row as it was read, with its node_index; a name a label left is '' (NULL in a typed
	// tree), as read_newick names an unlabeled node.
	state->rows.reserve(n);
	for (uint32_t v = 0; v < n; v++) {
		const uint32_t parent = tree.index.parent(v);
		state->rows.push_back(
		    {rows.node_ids[v], rows.names[v].value_or(""),
		     rows.branch_lengths[v].value_or(std::numeric_limits<double>::quiet_NaN()), rows.edge_ids[v],
		     parent == miint::TreeIndex::NO_PARENT ? std::nullopt : std::optional<int64_t>(rows.node_ids[parent]),
		     tree.index.is_tip(v)});
	}
	if (bind.columns.has_label) {
		state->labels = std::move(rows.labels);
	}
	return std::move(state);
}

} // namespace

void TreePromoteToMultifurcationTableFunction::Register(ExtensionLoader &loader) {
	TableFunction tf(kFn, {LogicalType::VARCHAR, LogicalType::VARCHAR}, TreeOutputExecute, Bind, InitGlobal);
	AddNamedParameter(tf, "ignore_missing", LogicalType::BOOLEAN);
	CreateTableFunctionInfo info(tf);
	info.on_conflict = OnCreateConflict::ALTER_ON_CONFLICT;
	info.descriptions.push_back(::miint::reference::tree_promote_to_multifurcation());
	loader.RegisterFunction(std::move(info));
}

} // namespace duckdb
