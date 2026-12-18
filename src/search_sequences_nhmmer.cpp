#include "search_sequences_nhmmer.hpp"

#include "function_reference.hpp"
#include "miint_named_parameter.hpp"
#include "duckdb/common/exception.hpp"

#include <string>
#include <vector>

namespace duckdb {

namespace {

// The output's columns; read_id's type is the sequences table's.
struct OutputColumn {
	const char *name;
	LogicalType type;
};
std::vector<OutputColumn> OutputColumns(const LogicalType &read_id_type) {
	return {
	    {"hmm_name", LogicalType::VARCHAR},
	    {"hmm_accession", LogicalType::VARCHAR},
	    {"read_id", read_id_type},
	    {"bit_score", LogicalType::DOUBLE},
	    {"bias", LogicalType::DOUBLE},
	    {"log_pvalue", LogicalType::DOUBLE},
	    {"pvalue", LogicalType::DOUBLE},
	    {"evalue", LogicalType::DOUBLE},
	    {"included", LogicalType::BOOLEAN},
	    {"mean_posterior", LogicalType::DOUBLE},
	    {"hmm_start", LogicalType::BIGINT},
	    {"hmm_stop", LogicalType::BIGINT},
	    {"position", LogicalType::BIGINT},
	    {"stop_position", LogicalType::BIGINT},
	    {"envelope_position", LogicalType::BIGINT},
	    {"envelope_stop_position", LogicalType::BIGINT},
	    {"strand", LogicalType::VARCHAR},
	};
}

} // namespace

// A stub: no checks yet, and read_id is VARCHAR whatever the sequences table's.
unique_ptr<FunctionData> SearchSequencesNhmmerTableFunction::Bind(ClientContext &, TableFunctionBindInput &,
                                                                  vector<LogicalType> &return_types,
                                                                  vector<Identifier> &names) {
	vector<string> column_names;
	for (const auto &column : OutputColumns(LogicalType::VARCHAR)) {
		column_names.push_back(column.name);
		return_types.push_back(column.type);
	}
	names = StringsToIdentifiers(column_names);
	return make_uniq<TableFunctionData>();
}

// A stub.
void SearchSequencesNhmmerTableFunction::Execute(ClientContext &, TableFunctionInput &, DataChunk &) {
	throw NotImplementedException("search_sequences_nhmmer: not implemented");
}

TableFunction SearchSequencesNhmmerTableFunction::GetFunction() {
	TableFunction tf("search_sequences_nhmmer", {LogicalType::VARCHAR, LogicalType::VARCHAR}, Execute, Bind);
	tf.GetSignature().GetParameter(0).SetName("sequences");
	tf.GetSignature().GetParameter(1).SetName("models");
	AddNamedParameter(tf, "z", LogicalType::DOUBLE);
	AddNamedParameter(tf, "strand", LogicalType::VARCHAR);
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

void SearchSequencesNhmmerTableFunction::Register(ExtensionLoader &loader) {
	::miint::reference::Register(loader, GetFunction());
}

} // namespace duckdb
