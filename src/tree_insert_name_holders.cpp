#include "tree_insert_name_holders.hpp"

#include "catalog_utils.hpp"
#include "miint_function_reference.hpp"
#include "tree_table_reader.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/parser/parsed_data/create_table_function_info.hpp"

namespace duckdb {

namespace {

constexpr const char *kFn = "tree_insert_name_holders";

unique_ptr<FunctionData> Bind(ClientContext &context, TableFunctionBindInput &input, vector<LogicalType> &return_types,
                              vector<Identifier> &names) {
	auto tree = RelationNameArgument(input, 0, kFn, "tree");
	// Schemas only: no rows are read until InitGlobal (docs/internals/architecture.md).
	auto columns = BindTreeOutput(context, kFn, tree, return_types, names);
	return make_uniq<TreeOutputData>(std::move(tree), std::move(columns));
}

unique_ptr<GlobalTableFunctionState> InitGlobal(ClientContext &context, TableFunctionInitInput &input) {
	auto &bind = input.bind_data->Cast<TreeOutputData>();
	auto state = make_uniq<TreeOutputState>();
	auto tree = BuildTree(context, kFn, bind.tree_table_name, bind.tree_columns, state->labels);

	miint::NewickTree held;
	std::vector<uint32_t> source;
	try {
		held = tree.insert_name_holders(&source);
	} catch (const std::exception &e) {
		throw InvalidInputException("%s failed: %s", kFn, e.what());
	}
	// Each input node keeps its label; a holder has none.
	state->SetRows(held, &source);
	return std::move(state);
}

} // namespace

void TreeInsertNameHoldersTableFunction::Register(ExtensionLoader &loader) {
	CreateTableFunctionInfo info(TableFunction(kFn, {LogicalType::VARCHAR}, TreeOutputExecute, Bind, InitGlobal));
	info.on_conflict = OnCreateConflict::ALTER_ON_CONFLICT;
	info.descriptions.push_back(::miint::reference::tree_insert_name_holders());
	loader.RegisterFunction(std::move(info));
}

} // namespace duckdb
