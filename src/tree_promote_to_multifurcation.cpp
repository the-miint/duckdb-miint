#include "tree_promote_to_multifurcation.hpp"

#include "miint_named_parameter.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/function/table_function.hpp"

namespace duckdb {

namespace {

constexpr const char *kFn = "tree_promote_to_multifurcation";

// Phase 1 stub (tax2tree M4): registered with its signature, not yet implemented.
unique_ptr<FunctionData> NotImplementedBind(ClientContext &, TableFunctionBindInput &, vector<LogicalType> &,
                                            vector<Identifier> &) {
	throw NotImplementedException("%s: not implemented", kFn);
}

void NoRows(ClientContext &, TableFunctionInput &, DataChunk &output) {
	output.SetChildCardinality(0);
}

} // namespace

void TreePromoteToMultifurcationTableFunction::Register(ExtensionLoader &loader) {
	TableFunction tf(kFn, {LogicalType::VARCHAR, LogicalType::VARCHAR}, NoRows, NotImplementedBind);
	AddNamedParameter(tf, "ignore_missing", LogicalType::BOOLEAN);
	loader.RegisterFunction(tf);
}

} // namespace duckdb
