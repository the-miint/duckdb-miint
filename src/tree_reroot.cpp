#include "tree_reroot.hpp"

#include "catalog_utils.hpp"
#include "id_column_utils.hpp"
#include "miint_named_parameter.hpp"
#include "tree_function_utils.hpp"
#include "tree_table_reader.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/exception/binder_exception.hpp"
#include "duckdb/function/table_function.hpp"

#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace duckdb {

namespace {

constexpr const char *kFn = "tree_reroot";

struct RerootBindData : public TreeOutputData {
	RerootBindData(std::string tree, TreeNameColumns columns, std::string tips_p, LogicalType tips_type_p,
	               bool allow_nonmonophyletic_p, bool ignore_missing_p)
	    : TreeOutputData(std::move(tree), columns), tips(std::move(tips_p)), tips_type(std::move(tips_type_p)),
	      allow_nonmonophyletic(allow_nonmonophyletic_p), ignore_missing(ignore_missing_p) {
	}
	std::string tips;
	LogicalType tips_type;
	bool allow_nonmonophyletic;
	bool ignore_missing;
};

unique_ptr<FunctionData> Bind(ClientContext &context, TableFunctionBindInput &input, vector<LogicalType> &return_types,
                              vector<Identifier> &names) {
	auto tree = RelationNameArgument(input, 0, kFn, "tree");
	auto tips = RelationNameArgument(input, 1, kFn, "tips");
	// Schemas only: no rows are read until InitGlobal (docs/internals/architecture.md).
	auto columns = BindTreeOutput(context, kFn, tree, return_types, names);
	RejectTreeAs(kFn, tree, tips, "pass the tips as a relation of their own");
	const auto tip_columns = GetTableOrViewColumns(context, tips, "Tips table");
	LogicalType tips_type;
	if (!FindColumnType(tip_columns, "name", tips_type)) {
		throw BinderException("%s: tips table '%s' has no 'name' column", kFn, tips);
	}
	// Matched by text, so any id type names a tip, whatever the tree's.
	if (!IsAllowedIdType(tips_type)) {
		throw BinderException("%s: names in the tips table '%s' must be %s, but they are %s", kFn, tips,
		                      AllowedIdTypeList(), tips_type.ToString());
	}
	const bool allow_nonmonophyletic = GetBoolParam(input, "allow_nonmonophyletic", false);
	const bool ignore_missing = GetBoolParam(input, "ignore_missing", false);
	return make_uniq<RerootBindData>(std::move(tree), columns, std::move(tips), std::move(tips_type),
	                                 allow_nonmonophyletic, ignore_missing);
}

// The tip names as text, NULLs skipped.
std::unordered_set<std::string> ReadTargets(ClientContext &context, const RerootBindData &bind) {
	std::unordered_set<std::string> targets;
	std::vector<std::string> text;
	std::vector<bool> is_null;
	ReadRelation(
	    context, kFn, bind.tips, {{"name", bind.tips_type}},
	    [&](DataChunk &chunk) {
		    ExtractIdColumnAsStrings(chunk, 0, bind.tips_type, text, is_null);
		    for (idx_t i = 0; i < chunk.size(); i++) {
			    if (!is_null[i]) {
				    targets.insert(std::move(text[i]));
			    }
		    }
	    },
	    "tips table");
	return targets;
}

unique_ptr<GlobalTableFunctionState> InitGlobal(ClientContext &context, TableFunctionInitInput &input) {
	auto &bind = input.bind_data->Cast<RerootBindData>();
	auto state = make_uniq<TreeOutputState>();
	auto tree = BuildTree(context, kFn, bind.tree_table_name, bind.tree_columns, state->labels);
	const auto targets = ReadTargets(context, bind);

	miint::NewickTree rerooted;
	std::vector<uint32_t> source;
	try {
		rerooted = tree.reroot(targets, bind.allow_nonmonophyletic, bind.ignore_missing, &source);
	} catch (const std::exception &e) {
		throw InvalidInputException("%s failed: %s", kFn, e.what());
	}
	// A node keeps its label; the new root and the nodes on the reversed path have none.
	state->SetRows(rerooted, &source);
	return std::move(state);
}

} // namespace

void TreeRerootTableFunction::Register(ExtensionLoader &loader) {
	TableFunction tf(kFn, {LogicalType::VARCHAR, LogicalType::VARCHAR}, TreeOutputExecute, Bind, InitGlobal);
	AddNamedParameter(tf, "allow_nonmonophyletic", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "ignore_missing", LogicalType::BOOLEAN);
	loader.RegisterFunction(tf);
}

} // namespace duckdb
