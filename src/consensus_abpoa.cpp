#include "consensus_abpoa.hpp"
#include "AbpoaAligner.hpp"
#include "abpoa_param_parser.hpp"
#include "catalog_utils.hpp"
#include "per_sample_table_function.hpp"
#include "sequence_table_reader.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/main/database.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/common/vector/string_vector.hpp"
#include <unordered_set>
#include "miint_named_parameter.hpp"

namespace duckdb {

struct ConsensusAbpoaData : public TableFunctionData {
	std::string table_name;
	miint::AbpoaAlignParams params;

	bool has_sample_id = false;
	PerSampleBindInfo sample_info;
};

struct ConsensusAbpoaGlobalState : public PerSampleGlobalState {
	std::vector<miint::AbpoaConsensusEntry> entries;
};

struct ConsensusAbpoaLocalState : public LocalTableFunctionState {
	unique_ptr<Connection> conn;

	std::vector<miint::AbpoaConsensusEntry> entries;
	idx_t current_row = 0;
	Value sample_value;
};

static void ValidateAndGetConsensus(const std::string &sample_literal, LoadedSingleEndSequences &loaded,
                                    std::vector<miint::AbpoaConsensusEntry> &out_entries,
                                    const miint::AbpoaAlignParams &params) {
	bool is_sample = !sample_literal.empty();
	auto sample_ctx = is_sample ? (" in sample " + sample_literal) : std::string();

	if (loaded.sequences.size() < 2) {
		throw InvalidInputException("consensus_abpoa requires at least 2 sequences%s, got %d", sample_ctx,
		                            static_cast<int>(loaded.sequences.size()));
	}

	std::unordered_set<std::string> seen;
	seen.reserve(loaded.labels.size());
	for (const auto &id : loaded.labels) {
		if (!seen.insert(id).second) {
			throw InvalidInputException("consensus_abpoa: duplicate read_id '%s'%s in input table", id, sample_ctx);
		}
	}

	miint::AbpoaAligner aligner;
	auto result = aligner.consensus(loaded.labels, loaded.sequences, params);
	out_entries = std::move(result.entries);
}

static unique_ptr<FunctionData> ConsensusAbpoaBind(ClientContext &context, TableFunctionBindInput &input,
                                                   vector<LogicalType> &return_types, vector<Identifier> &names) {
	if (input.inputs.empty() || input.inputs[0].IsNull()) {
		throw BinderException("consensus_abpoa requires a sequence table name argument");
	}
	auto table_name = input.inputs[0].ToString();
	RejectCTERelationName(input, table_name);

	auto schema = ValidateSequenceTableSchema(context, table_name);
	if (schema.has_sequence2) {
		throw BinderException("consensus_abpoa does not support paired-end data");
	}

	auto data = make_uniq<ConsensusAbpoaData>();
	data->table_name = std::move(table_name);
	data->params = ParseAbpoaParams(input.named_parameters);

	auto sample_it = input.named_parameters.find("sample_id");
	if (sample_it != input.named_parameters.end()) {
		data->has_sample_id = true;
		data->sample_info.sample_id_col = sample_it->second.GetValue<string>();
	}

	if (data->has_sample_id) {
		auto conn = MakeReadOnlyHelperConnection(context);
		BindSampleColumn(conn, data->table_name, data->sample_info.sample_id_col,
		                 {"consensus_id", "consensus_sequence", "consensus_length", "num_reads"}, "consensus_abpoa",
		                 data->sample_info);
		names.emplace_back(data->sample_info.sample_id_col);
		return_types.push_back(data->sample_info.sample_id_type);
	}

	names.emplace_back("consensus_id");
	names.emplace_back("consensus_sequence");
	names.emplace_back("consensus_length");
	names.emplace_back("num_reads");
	return_types.emplace_back(LogicalType::INTEGER);
	return_types.emplace_back(LogicalType::VARCHAR);
	return_types.emplace_back(LogicalType::INTEGER);
	return_types.emplace_back(LogicalType::INTEGER);

	return data;
}

static unique_ptr<GlobalTableFunctionState> ConsensusAbpoaInitGlobal(ClientContext &context,
                                                                     TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<ConsensusAbpoaData>();
	auto gstate = make_uniq<ConsensusAbpoaGlobalState>();

	if (data.has_sample_id) {
		auto conn = MakeReadOnlyHelperConnection(context);
		InitPerSampleGlobal(context, conn, data.sample_info, *gstate, /*max_threads_hint=*/0);
		return gstate;
	}

	gstate->max_threads = 1;

	auto loaded =
	    LoadSingleEndSequences(context, data.table_name, "consensus_abpoa", /*strict=*/true, /*order_by_read_id=*/true);
	ValidateAndGetConsensus(/*sample_literal=*/"", loaded, gstate->entries, data.params);

	return gstate;
}

static unique_ptr<LocalTableFunctionState> ConsensusAbpoaInitLocal(ExecutionContext &context,
                                                                   TableFunctionInitInput &input,
                                                                   GlobalTableFunctionState * /*global_state*/) {
	auto &data = input.bind_data->Cast<ConsensusAbpoaData>();
	auto lstate = make_uniq<ConsensusAbpoaLocalState>();
	if (data.has_sample_id) {
		lstate->conn = make_uniq<Connection>(DatabaseInstance::GetDatabase(context.client));
		InheritTempObjects(context.client, *lstate->conn);
	}
	return lstate;
}

static void EmitConsensusRows(const ConsensusAbpoaData &data, ConsensusAbpoaLocalState &lstate,
                              const std::vector<miint::AbpoaConsensusEntry> &entries, DataChunk &output) {
	idx_t total = entries.size();
	idx_t count = MinValue<idx_t>(STANDARD_VECTOR_SIZE, total - lstate.current_row);

	idx_t col = 0;
	if (data.has_sample_id) {
		output.data[col++].Reference(lstate.sample_value, count_t(count));
	}
	auto &cons_id_vec = output.data[col++];
	auto &cons_seq_vec = output.data[col++];
	auto &cons_len_vec = output.data[col++];
	auto &num_reads_vec = output.data[col++];
	auto cons_id_data = FlatVector::GetDataMutable<int32_t>(cons_id_vec);
	auto cons_seq_data = FlatVector::GetDataMutable<string_t>(cons_seq_vec);
	auto cons_len_data = FlatVector::GetDataMutable<int32_t>(cons_len_vec);
	auto num_reads_data = FlatVector::GetDataMutable<int32_t>(num_reads_vec);
	for (idx_t i = 0; i < count; i++) {
		idx_t row = lstate.current_row + i;
		cons_id_data[i] = static_cast<int32_t>(entries[row].consensus_id);
		cons_seq_data[i] = StringVector::AddString(cons_seq_vec, entries[row].sequence);
		cons_len_data[i] = static_cast<int32_t>(entries[row].length);
		num_reads_data[i] = static_cast<int32_t>(entries[row].num_reads);
	}

	lstate.current_row += count;
	output.SetChildCardinality(count);
}

static void ConsensusAbpoaExecute(ClientContext & /*context*/, TableFunctionInput &data_p, DataChunk &output) {
	auto &data = data_p.bind_data->Cast<ConsensusAbpoaData>();
	auto &gstate = data_p.global_state->Cast<ConsensusAbpoaGlobalState>();
	auto &lstate = data_p.local_state->Cast<ConsensusAbpoaLocalState>();

	if (!data.has_sample_id) {
		if (lstate.current_row >= gstate.entries.size()) {
			output.SetChildCardinality(0);
			return;
		}
		EmitConsensusRows(data, lstate, gstate.entries, output);
		return;
	}

	while (true) {
		if (lstate.current_row < lstate.entries.size()) {
			EmitConsensusRows(data, lstate, lstate.entries, output);
			return;
		}
		idx_t sample_idx;
		if (!ClaimNextSample(gstate, sample_idx)) {
			output.SetChildCardinality(0);
			return;
		}
		lstate.sample_value = gstate.sample_values[sample_idx];
		auto sample_literal = lstate.sample_value.ToSQLString();
		auto q_col = SQLIdentifier::ToString(data.sample_info.sample_id_col);
		auto where_sql = "CAST(" + q_col + " AS VARCHAR) = CAST(" + sample_literal + " AS VARCHAR)";
		auto loaded =
		    LoadSingleEndSequences(*lstate.conn, data.table_name, "consensus_abpoa", /*strict=*/true, where_sql,
		                           /*order_by_read_id=*/true);
		ValidateAndGetConsensus(sample_literal, loaded, lstate.entries, data.params);
		lstate.current_row = 0;
	}
}

TableFunction ConsensusAbpoaTableFunction::GetFunction() {
	auto tf = TableFunction("consensus_abpoa", {LogicalType::VARCHAR}, ConsensusAbpoaExecute, ConsensusAbpoaBind,
	                        ConsensusAbpoaInitGlobal, ConsensusAbpoaInitLocal);
	AddNamedParameter(tf, "sample_id", LogicalType::VARCHAR);
	AddNamedParameter(tf, "match", LogicalType::INTEGER);
	AddNamedParameter(tf, "mismatch", LogicalType::INTEGER);
	AddNamedParameter(tf, "gap_open1", LogicalType::INTEGER);
	AddNamedParameter(tf, "gap_open2", LogicalType::INTEGER);
	AddNamedParameter(tf, "gap_ext1", LogicalType::INTEGER);
	AddNamedParameter(tf, "gap_ext2", LogicalType::INTEGER);
	AddNamedParameter(tf, "align_mode", LogicalType::VARCHAR);
	AddNamedParameter(tf, "progressive", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "disable_seeding", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "amb_strand", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "k", LogicalType::INTEGER);
	AddNamedParameter(tf, "w", LogicalType::INTEGER);
	AddNamedParameter(tf, "min_w", LogicalType::INTEGER);
	AddNamedParameter(tf, "bandwidth", LogicalType::INTEGER);
	AddNamedParameter(tf, "bandwidth_frac", LogicalType::FLOAT);
	AddNamedParameter(tf, "max_num_cons", LogicalType::INTEGER);
	AddNamedParameter(tf, "min_freq", LogicalType::FLOAT);
	AddNamedParameter(tf, "algorithm", LogicalType::VARCHAR);
	tf.order_preservation_type = OrderPreservationType::NO_ORDER;
	return tf;
}

void ConsensusAbpoaTableFunction::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(GetFunction());
}

} // namespace duckdb
