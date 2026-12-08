#include "insdc_accession_kind.hpp"

#include "ena_parser.hpp"
#include "miint_function_reference.hpp"

#include "duckdb/common/optional.hpp"
#include "duckdb/common/vector_operations/unary_executor.hpp"
#include "duckdb/function/scalar_function.hpp"
#include "duckdb/parser/parsed_data/create_scalar_function_info.hpp"

namespace duckdb {

static optional<string_t> AccessionKind(string_t accession) {
	switch (miint::ENAParser::DetectAccessionType(accession.GetString())) {
	case miint::ENAAccessionType::STUDY:
		return string_t("study");
	case miint::ENAAccessionType::SAMPLE:
		return string_t("sample");
	case miint::ENAAccessionType::RUN:
		return string_t("run");
	case miint::ENAAccessionType::EXPERIMENT:
		return string_t("experiment");
	case miint::ENAAccessionType::UNKNOWN:
		return std::nullopt;
	}
	throw InternalException("insdc_accession_kind: unhandled ENAAccessionType");
}

static void ENAAccessionKindExecute(DataChunk &args, ExpressionState &, Vector &result) {
	UnaryExecutor::Execute<string_t, string_t>(args.data[0], result, args.size(), AccessionKind);
}

void INSDCAccessionKindFunction::Register(ExtensionLoader &loader) {
	ScalarFunction fn("insdc_accession_kind", {FunctionParameter(Identifier("accession"), LogicalType::VARCHAR)},
	                  LogicalType::VARCHAR, ENAAccessionKindExecute);
	CreateScalarFunctionInfo info(fn);
	info.descriptions.push_back(::miint::reference::insdc_accession_kind());
	loader.RegisterFunction(std::move(info));
}

} // namespace duckdb
