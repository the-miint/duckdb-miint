#include "search_sequences_hmmsearch.hpp"

#include "duckdb/common/exception.hpp"
#include "miint_named_parameter.hpp"

namespace duckdb {

unique_ptr<FunctionData> SearchSequencesHmmsearchTableFunction::Bind(ClientContext &, TableFunctionBindInput &,
                                                                     vector<LogicalType> &, vector<Identifier> &) {
	throw NotImplementedException("search_sequences_hmmsearch: not implemented");
}

void SearchSequencesHmmsearchTableFunction::Execute(ClientContext &, TableFunctionInput &, DataChunk &) {
	throw NotImplementedException("search_sequences_hmmsearch: not implemented");
}

TableFunction SearchSequencesHmmsearchTableFunction::GetFunction() {
	TableFunction tf("search_sequences_hmmsearch", {LogicalType::VARCHAR, LogicalType::VARCHAR}, Execute, Bind);
	AddNamedParameter(tf, "z", LogicalType::DOUBLE);
	AddNamedParameter(tf, "domain_z", LogicalType::DOUBLE);
	AddNamedParameter(tf, "seed", LogicalType::INTEGER);
	AddNamedParameter(tf, "max_evalue", LogicalType::DOUBLE);
	AddNamedParameter(tf, "min_bit_score", LogicalType::DOUBLE);
	AddNamedParameter(tf, "include_max_evalue", LogicalType::DOUBLE);
	AddNamedParameter(tf, "include_min_bit_score", LogicalType::DOUBLE);
	AddNamedParameter(tf, "cutoff", LogicalType::VARCHAR);
	AddNamedParameter(tf, "max_sensitivity", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "msv_threshold", LogicalType::DOUBLE);
	AddNamedParameter(tf, "viterbi_threshold", LogicalType::DOUBLE);
	AddNamedParameter(tf, "forward_threshold", LogicalType::DOUBLE);
	AddNamedParameter(tf, "bias_filter", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "null2", LogicalType::BOOLEAN);
	return tf;
}

void SearchSequencesHmmsearchTableFunction::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(GetFunction());
}

} // namespace duckdb
