#include "tree_decorate.hpp"

#include "miint_named_parameter.hpp"

#include "duckdb/common/exception.hpp"

namespace duckdb {

namespace {

// Phase 9 stubs: registered with their signatures, not yet implemented.
template <const char *kFn>
unique_ptr<FunctionData> NotImplementedBind(ClientContext &, TableFunctionBindInput &, vector<LogicalType> &,
                                            vector<Identifier> &) {
	throw NotImplementedException("%s: not implemented", kFn);
}

void NoRows(ClientContext &, TableFunctionInput &, DataChunk &output) {
	output.SetChildCardinality(0);
}

constexpr char kDecorate[] = "tree_decorate";
constexpr char kDiagnostics[] = "tree_decorate_diagnostics";
constexpr char kScores[] = "tree_decorate_scores";
constexpr char kLineages[] = "tree_lineages";

template <const char *kFn>
TableFunction DecorateFunction() {
	TableFunction tf(kFn, {LogicalType::VARCHAR, LogicalType::VARCHAR}, NoRows, NotImplementedBind<kFn>);
	AddNamedParameter(tf, "min_count", LogicalType::INTEGER);
	AddNamedParameter(tf, "bad_name_tokens", LogicalType::LIST(LogicalType::VARCHAR));
	return tf;
}

} // namespace

void TreeDecorateFunctions::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(DecorateFunction<kDecorate>());
	loader.RegisterFunction(DecorateFunction<kDiagnostics>());
	loader.RegisterFunction(DecorateFunction<kScores>());
	TableFunction lineages(kLineages, {LogicalType::VARCHAR}, NoRows, NotImplementedBind<kLineages>);
	AddNamedParameter(lineages, "allow_repeated_ranks", LogicalType::BOOLEAN);
	loader.RegisterFunction(lineages);
}

} // namespace duckdb
