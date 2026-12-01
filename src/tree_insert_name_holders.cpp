#include "tree_insert_name_holders.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/function/table_function.hpp"

namespace duckdb {

namespace {

constexpr const char *kFn = "tree_insert_name_holders";

// Phase 1 stub (tax2tree M4): registered with its signature, not yet implemented.
unique_ptr<FunctionData> NotImplementedBind(ClientContext &, TableFunctionBindInput &, vector<LogicalType> &,
                                            vector<Identifier> &) {
	throw NotImplementedException("%s: not implemented", kFn);
}

void NoRows(ClientContext &, TableFunctionInput &, DataChunk &output) {
	output.SetChildCardinality(0);
}

} // namespace

void TreeInsertNameHoldersTableFunction::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(TableFunction(kFn, {LogicalType::VARCHAR}, NoRows, NotImplementedBind));
}

} // namespace duckdb
