#include "build_hmm.hpp"

#include "function_reference.hpp"
#include "hmm_columns.hpp"
#include "miint_named_parameter.hpp"
#include "duckdb/common/exception.hpp"

namespace duckdb {

// A stub, until the table function is written: its parameters and columns, and
// an error when it runs.

unique_ptr<FunctionData> BuildHmmTableFunction::Bind(ClientContext &, TableFunctionBindInput &,
                                                     vector<LogicalType> &return_types, vector<Identifier> &names) {
	hmm_columns::Declare(return_types, names);
	return make_uniq<TableFunctionData>();
}

unique_ptr<GlobalTableFunctionState> BuildHmmTableFunction::InitGlobal(ClientContext &, TableFunctionInitInput &) {
	throw NotImplementedException("build_hmm: not implemented");
}

void BuildHmmTableFunction::Execute(ClientContext &, TableFunctionInput &, DataChunk &) {
	throw NotImplementedException("build_hmm: not implemented");
}

TableFunction BuildHmmTableFunction::GetFunction() {
	TableFunction tf("build_hmm", {LogicalType::VARCHAR}, Execute, Bind, InitGlobal);
	tf.GetSignature().GetParameter(0).SetName("msa_table");
	// Models come out as their builds finish: no output order is promised.
	tf.order_preservation_type = OrderPreservationType::NO_ORDER;
	AddNamedParameter(tf, "name", LogicalType::VARCHAR);
	AddNamedParameter(tf, "alphabet", LogicalType::VARCHAR);
	AddNamedParameter(tf, "symbol_fraction", LogicalType::DOUBLE);
	AddNamedParameter(tf, "fragment_threshold", LogicalType::DOUBLE);
	AddNamedParameter(tf, "weighting", LogicalType::VARCHAR);
	AddNamedParameter(tf, "weighting_identity", LogicalType::DOUBLE);
	AddNamedParameter(tf, "effective_weighting", LogicalType::VARCHAR);
	AddNamedParameter(tf, "effective_sequence_count", LogicalType::DOUBLE);
	AddNamedParameter(tf, "relative_entropy", LogicalType::DOUBLE);
	AddNamedParameter(tf, "entropy_sigma", LogicalType::DOUBLE);
	AddNamedParameter(tf, "cluster_identity", LogicalType::DOUBLE);
	AddNamedParameter(tf, "prior", LogicalType::VARCHAR);
	AddNamedParameter(tf, "single_matrix", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "matrix", LogicalType::VARCHAR);
	AddNamedParameter(tf, "gap_open", LogicalType::DOUBLE);
	AddNamedParameter(tf, "gap_extend", LogicalType::DOUBLE);
	AddNamedParameter(tf, "msv_length", LogicalType::INTEGER);
	AddNamedParameter(tf, "msv_count", LogicalType::INTEGER);
	AddNamedParameter(tf, "viterbi_length", LogicalType::INTEGER);
	AddNamedParameter(tf, "viterbi_count", LogicalType::INTEGER);
	AddNamedParameter(tf, "forward_length", LogicalType::INTEGER);
	AddNamedParameter(tf, "forward_count", LogicalType::INTEGER);
	AddNamedParameter(tf, "forward_tail_mass", LogicalType::DOUBLE);
	AddNamedParameter(tf, "seed", LogicalType::INTEGER);
	AddNamedParameter(tf, "window_beta", LogicalType::DOUBLE);
	AddNamedParameter(tf, "window_length", LogicalType::INTEGER);
	AddNamedParameter(tf, "max_insert_length", LogicalType::INTEGER);
	return tf;
}

void BuildHmmTableFunction::Register(ExtensionLoader &loader) {
	::miint::reference::Register(loader, GetFunction());
}

} // namespace duckdb
