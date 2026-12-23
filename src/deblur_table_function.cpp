#include "deblur_table_function.hpp"
#include "catalog_utils.hpp"
#include "deblur.hpp"
#include "id_column_utils.hpp"
#include "per_sample_table_function.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/common/vector_size.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/common/vector/string_vector.hpp"
#include "miint_named_parameter.hpp"

namespace duckdb {

struct DeblurData : public TableFunctionData {
	std::string input_table;
	miint::DeblurParams params;

	// Column-name overrides for the input table. Defaults preserve the historical
	// names so existing call sites work unchanged. Allow chaining (e.g. align_mafft
	// → deblur with sequence_col := 'aligned_sequence') without an intermediate rename.
	std::string id_col = "read_id";
	std::string sequence_col = "sequence1";
	std::string count_col = "abundance";
	// Storage type of the id column, mirrored on the output read_id column.
	LogicalType id_type = LogicalType::VARCHAR;

	bool has_sample_id = false;
	PerSampleBindInfo sample_info;
};

struct DeblurGlobalState : public PerSampleGlobalState {
	// Non-sample path only: pre-computed at InitGlobal, immutable thereafter.
	// The single Execute thread (enforced by max_threads=1) reads it via its lstate cursor.
	std::vector<miint::DeblurResult> shared_results;
};

struct DeblurLocalState : public LocalTableFunctionState {
	unique_ptr<Connection> conn; // sample_id path only

	// Per-thread state. Non-sample path: cursor into gstate.shared_results.
	// Sample path: own buffer for the currently-claimed sample; cursor is reset per sample.
	std::vector<miint::DeblurResult> sample_results;
	idx_t current_row = 0;
	Value sample_value;
};

// Validate that the table/view has the resolved id (VARCHAR/BIGINT/UUID), sequence
// (VARCHAR), and count (any integer type) columns. Names are resolved from named
// parameters at bind time. Returns the id column's storage type.
static LogicalType ValidateDeblurTableSchema(ClientContext &context, const std::string &table_name,
                                             const std::string &id_col, const std::string &sequence_col,
                                             const std::string &count_col) {
	auto cols = GetTableOrViewColumns(context, table_name, "Deblur input");

	std::unordered_map<string, idx_t> name_to_idx;
	for (idx_t i = 0; i < cols.names.size(); i++) {
		name_to_idx[StringUtil::Lower(cols.names[i])] = i;
	}

	auto it = name_to_idx.find(StringUtil::Lower(id_col));
	if (it == name_to_idx.end()) {
		throw BinderException("deblur: table '%s' missing required column '%s' (%s)", table_name, id_col,
		                      AllowedIdTypeList());
	}
	auto id_type = cols.types[it->second];
	if (!IsAllowedIdType(id_type)) {
		throw BinderException("deblur: column '%s' in table '%s' must be %s", id_col, table_name, AllowedIdTypeList());
	}

	it = name_to_idx.find(StringUtil::Lower(sequence_col));
	if (it == name_to_idx.end()) {
		throw BinderException("deblur: table '%s' missing required column '%s' (VARCHAR)", table_name, sequence_col);
	}
	if (cols.types[it->second].id() != LogicalTypeId::VARCHAR) {
		throw BinderException("deblur: column '%s' in table '%s' must be VARCHAR", sequence_col, table_name);
	}

	it = name_to_idx.find(StringUtil::Lower(count_col));
	if (it == name_to_idx.end()) {
		throw BinderException("deblur: table '%s' missing required column '%s' (integer type)", table_name, count_col);
	}
	auto atype = cols.types[it->second].id();
	if (atype != LogicalTypeId::INTEGER && atype != LogicalTypeId::BIGINT && atype != LogicalTypeId::SMALLINT &&
	    atype != LogicalTypeId::TINYINT && atype != LogicalTypeId::HUGEINT && atype != LogicalTypeId::UINTEGER &&
	    atype != LogicalTypeId::UBIGINT && atype != LogicalTypeId::USMALLINT && atype != LogicalTypeId::UTINYINT &&
	    atype != LogicalTypeId::UHUGEINT) {
		throw BinderException("deblur: column '%s' in table '%s' must be an integer type (got %s)", count_col,
		                      table_name, cols.types[it->second].ToString());
	}

	return id_type;
}

static unique_ptr<FunctionData> DeblurBind(ClientContext &context, TableFunctionBindInput &input,
                                           vector<LogicalType> &return_types, vector<Identifier> &names) {
	auto data = make_uniq<DeblurData>();
	data->input_table = input.inputs[0].GetValue<std::string>();
	RejectCTERelationName(input, data->input_table);

	auto get_col_override = [&](const std::string &param_name, std::string &out) {
		auto it = input.named_parameters.find(Identifier(param_name));
		if (it != input.named_parameters.end()) {
			auto val = it->second.GetValue<std::string>();
			if (val.empty()) {
				throw InvalidInputException("deblur: %s must not be empty", param_name);
			}
			out = std::move(val);
		}
	};
	get_col_override("id_col", data->id_col);
	get_col_override("sequence_col", data->sequence_col);
	get_col_override("count_col", data->count_col);

	data->id_type =
	    ValidateDeblurTableSchema(context, data->input_table, data->id_col, data->sequence_col, data->count_col);

	// Extract named parameters
	{
		auto it = input.named_parameters.find("mean_error");
		if (it != input.named_parameters.end()) {
			data->params.mean_error = it->second.GetValue<double>();
			if (data->params.mean_error <= 0.0 || data->params.mean_error >= 1.0) {
				throw InvalidInputException("deblur: mean_error must be > 0 and < 1 (got %g)", data->params.mean_error);
			}
		}
	}

	{
		auto it = input.named_parameters.find("indel_prob");
		if (it != input.named_parameters.end()) {
			data->params.indel_prob = it->second.GetValue<double>();
			if (data->params.indel_prob < 0.0 || data->params.indel_prob > 1.0) {
				throw InvalidInputException("deblur: indel_prob must be >= 0 and <= 1 (got %g)",
				                            data->params.indel_prob);
			}
		}
	}

	{
		auto it = input.named_parameters.find("indel_max");
		if (it != input.named_parameters.end()) {
			data->params.indel_max = it->second.GetValue<int>();
			if (data->params.indel_max < 0) {
				throw InvalidInputException("deblur: indel_max must be >= 0 (got %d)", data->params.indel_max);
			}
		}
	}

	{
		auto it = input.named_parameters.find("alignment");
		if (it != input.named_parameters.end()) {
			if (it->second.IsNull()) {
				throw InvalidInputException("deblur: alignment must be 'msa' or 'pairwise', not NULL");
			}
			auto alignment = StringUtil::Lower(it->second.GetValue<std::string>());
			if (alignment == "pairwise") {
				data->params.pairwise = true;
			} else if (alignment != "msa") {
				throw InvalidInputException("deblur: alignment must be 'msa' or 'pairwise' (got '%s')", alignment);
			}
		}
	}

	// error_profile as LIST(DOUBLE)
	{
		auto it = input.named_parameters.find("error_profile");
		if (it != input.named_parameters.end()) {
			auto &list_val = it->second;
			auto children = ListValue::GetChildren(list_val);
			if (children.size() < 2) {
				// Element 1, the one-error fraction, gates every subtraction.
				throw InvalidInputException("deblur: error_profile must have at least 2 elements (got %d)",
				                            static_cast<int>(children.size()));
			}
			data->params.error_dist.reserve(children.size());
			for (idx_t i = 0; i < children.size(); i++) {
				double v = children[i].GetValue<double>();
				if (v < 0.0) {
					throw InvalidInputException(
					    "deblur: error_profile values must be non-negative (got %g at index %d)", v,
					    static_cast<int>(i));
				}
				data->params.error_dist.push_back(v);
			}
			if (data->params.pairwise && children.size() > miint::kPairwiseMaxErrorDistSize) {
				throw InvalidInputException(
				    "deblur: error_profile has %d elements; alignment := 'pairwise' takes at most %d",
				    static_cast<int64_t>(children.size()), static_cast<int64_t>(miint::kPairwiseMaxErrorDistSize));
			}
		}
	}

	auto sample_it = input.named_parameters.find("sample_id");
	if (sample_it != input.named_parameters.end()) {
		data->has_sample_id = true;
		data->sample_info.sample_id_col = sample_it->second.GetValue<string>();
	}

	if (data->has_sample_id) {
		auto conn = MakeReadOnlyHelperConnection(context);
		// Reserved output-column names the sample_id column must not collide with.
		BindSampleColumn(conn, data->input_table, data->sample_info.sample_id_col, {"read_id", "sequence", "abundance"},
		                 "deblur", data->sample_info);

		names.emplace_back(data->sample_info.sample_id_col);
		return_types.push_back(data->sample_info.sample_id_type);
	}

	names.emplace_back("read_id");
	names.emplace_back("sequence");
	names.emplace_back("abundance");
	return_types.push_back(data->id_type);
	return_types.emplace_back(LogicalType::VARCHAR);
	return_types.emplace_back(LogicalType::BIGINT);

	return data;
}

// One sample, or the whole table, is deblurred within a single InitGlobal or
// Execute call, so the run checks the query itself between rows of distances.
static miint::DeblurInterruptCheck QueryInterruptCheck(ClientContext &context) {
	return [&context]() {
		context.BlockingInterruptCheck();
	};
}

static unique_ptr<GlobalTableFunctionState> DeblurInitGlobal(ClientContext &context, TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<DeblurData>();
	auto gstate = make_uniq<DeblurGlobalState>();

	if (data.has_sample_id) {
		// Re-entrant algorithm: default hint lets DuckDB threads work on distinct samples.
		auto conn = MakeReadOnlyHelperConnection(context);
		InitPerSampleGlobal(context, conn, data.sample_info, *gstate);
		return gstate;
	}

	gstate->max_threads = 1;

	// Non-sample path: load whole table once, deblur, hold for single-threaded drain.
	auto conn = MakeReadOnlyHelperConnection(context);
	auto q_id = SQLIdentifier::ToString(data.id_col);
	auto q_seq = SQLIdentifier::ToString(data.sequence_col);
	auto q_count = SQLIdentifier::ToString(data.count_col);
	auto result = conn.Query("SELECT " + q_id + ", " + q_seq + ", CAST(" + q_count + " AS BIGINT) FROM " +
	                         SQLIdentifier::ToString(data.input_table) + " ORDER BY " + q_count + " DESC, " + q_seq +
	                         ", " + q_id);
	if (result->HasError()) {
		throw InvalidInputException("deblur: failed to read table '%s': %s", data.input_table, result->GetError());
	}

	std::vector<miint::DeblurSequence> sequences;
	auto &materialized = *result;
	while (auto chunk = materialized.Fetch()) {
		for (idx_t i = 0; i < chunk->size(); i++) {
			auto read_id_val = chunk->GetValue(0, i);
			auto seq_val = chunk->GetValue(1, i);
			auto abundance_val = chunk->GetValue(2, i);
			if (read_id_val.IsNull() || seq_val.IsNull() || abundance_val.IsNull()) {
				continue;
			}
			auto seq_str = seq_val.GetValue<std::string>();
			if (seq_str.empty()) {
				continue;
			}
			sequences.push_back({read_id_val.GetValue<std::string>(), std::move(seq_str),
			                     static_cast<double>(abundance_val.GetValue<int64_t>())});
		}
	}

	if (!sequences.empty()) {
		try {
			gstate->shared_results = miint::deblur(std::move(sequences), data.params, QueryInterruptCheck(context));
		} catch (const std::invalid_argument &e) {
			throw InvalidInputException("deblur: %s", e.what());
		}
	}

	return gstate;
}

static unique_ptr<LocalTableFunctionState> DeblurInitLocal(ExecutionContext &context, TableFunctionInitInput &input,
                                                           GlobalTableFunctionState * /*global_state*/) {
	auto &data = input.bind_data->Cast<DeblurData>();
	auto lstate = make_uniq<DeblurLocalState>();
	if (data.has_sample_id) {
		lstate->conn = make_uniq<Connection>(DatabaseInstance::GetDatabase(context.client));
		InheritTempObjects(context.client, *lstate->conn);
	}
	return lstate;
}

// Run deblur for a single sample on the per-thread connection, returning the result set.
// Per-sample partitioning uses `CAST(col AS VARCHAR) = CAST(literal AS VARCHAR)`, mirroring
// massql and woltka_ogu. This is correct for VARCHAR, integer, and date types — the common
// sample_id choices. DECIMAL sample_id columns are not recommended: DuckDB's VARCHAR cast
// preserves trailing zeros (e.g. `3.500`) while `ToSQLString()` strips them (`3.5`), so
// equality can silently miss rows. If DECIMAL sample IDs become a requirement we should
// switch this (and the other per-sample call sites) to type-aware literals.
static std::vector<miint::DeblurResult> RunDeblurForSample(ClientContext &context, Connection &conn,
                                                           const DeblurData &data, const Value &sample_value) {
	auto q_src = SQLIdentifier::ToString(data.input_table);
	auto q_col = SQLIdentifier::ToString(data.sample_info.sample_id_col);
	auto q_id = SQLIdentifier::ToString(data.id_col);
	auto q_seq = SQLIdentifier::ToString(data.sequence_col);
	auto q_count = SQLIdentifier::ToString(data.count_col);
	auto sample_literal = sample_value.ToSQLString();

	auto sql = "SELECT " + q_id + ", " + q_seq + ", CAST(" + q_count + " AS BIGINT) FROM " + q_src + " WHERE CAST(" +
	           q_col + " AS VARCHAR) = CAST(" + sample_literal + " AS VARCHAR) ORDER BY " + q_count + " DESC, " +
	           q_seq + ", " + q_id; // ties by sequence, then id: deblur subtracts in this order
	auto result = conn.Query(sql);
	if (result->HasError()) {
		throw InvalidInputException("deblur: failed to read table '%s' for sample %s: %s", data.input_table,
		                            sample_literal, result->GetError());
	}

	std::vector<miint::DeblurSequence> sequences;
	auto &materialized = *result;
	while (auto chunk = materialized.Fetch()) {
		for (idx_t i = 0; i < chunk->size(); i++) {
			auto read_id_val = chunk->GetValue(0, i);
			auto seq_val = chunk->GetValue(1, i);
			auto abundance_val = chunk->GetValue(2, i);
			if (read_id_val.IsNull() || seq_val.IsNull() || abundance_val.IsNull()) {
				continue;
			}
			auto seq_str = seq_val.GetValue<std::string>();
			if (seq_str.empty()) {
				continue;
			}
			sequences.push_back({read_id_val.GetValue<std::string>(), std::move(seq_str),
			                     static_cast<double>(abundance_val.GetValue<int64_t>())});
		}
	}

	if (sequences.empty()) {
		return {};
	}
	try {
		return miint::deblur(std::move(sequences), data.params, QueryInterruptCheck(context));
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("deblur: %s for sample %s", e.what(), sample_literal);
	}
}

// Emit up to STANDARD_VECTOR_SIZE rows from `source` starting at lstate.current_row.
// When has_sample_id, col 0 is the sample column and is filled via a ConstantVector
// reference to lstate.sample_value (constant across the chunk, zero-copy).
static void EmitRows(const DeblurData &data, DeblurLocalState &lstate, const std::vector<miint::DeblurResult> &source,
                     DataChunk &output) {
	idx_t count = MinValue<idx_t>(STANDARD_VECTOR_SIZE, source.size() - lstate.current_row);

	idx_t col = 0;
	if (data.has_sample_id) {
		output.data[col++].Reference(lstate.sample_value, count_t(count));
	}
	auto &read_id_vec = output.data[col++];
	auto &seq_vec = output.data[col++];
	auto &abundance_vec = output.data[col++];
	auto seq_data = FlatVector::GetDataMutable<string_t>(seq_vec);
	auto abundance_data = FlatVector::GetDataMutable<int64_t>(abundance_vec);
	for (idx_t i = 0; i < count; i++) {
		auto &r = source[lstate.current_row + i];
		EmitIdCell(read_id_vec, i, r.label, data.id_type);
		seq_data[i] = StringVector::AddString(seq_vec, r.sequence);
		abundance_data[i] = r.abundance;
	}
	lstate.current_row += count;
	output.SetChildCardinality(count);
}

static void DeblurExecute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &data = data_p.bind_data->Cast<DeblurData>();
	auto &gstate = data_p.global_state->Cast<DeblurGlobalState>();
	auto &lstate = data_p.local_state->Cast<DeblurLocalState>();

	if (!data.has_sample_id) {
		// Single thread (MaxThreads()=1) drains gstate.shared_results via lstate's cursor.
		if (lstate.current_row >= gstate.shared_results.size()) {
			output.SetChildCardinality(0);
			return;
		}
		EmitRows(data, lstate, gstate.shared_results, output);
		return;
	}

	while (true) {
		if (lstate.current_row < lstate.sample_results.size()) {
			EmitRows(data, lstate, lstate.sample_results, output);
			return;
		}
		// Buffer drained; claim the next sample. Samples that reduce to zero rows
		// fall through to claim again.
		idx_t sample_idx;
		if (!ClaimNextSample(gstate, sample_idx)) {
			output.SetChildCardinality(0);
			return;
		}
		lstate.sample_value = gstate.sample_values[sample_idx];
		lstate.sample_results = RunDeblurForSample(context, *lstate.conn, data, lstate.sample_value);
		lstate.current_row = 0;
	}
}

TableFunction DeblurTableFunction::GetFunction() {
	auto tf =
	    TableFunction("deblur", {LogicalType::VARCHAR}, DeblurExecute, DeblurBind, DeblurInitGlobal, DeblurInitLocal);
	AddNamedParameter(tf, "mean_error", LogicalType::DOUBLE);
	AddNamedParameter(tf, "error_profile", LogicalType::LIST(LogicalType::DOUBLE));
	AddNamedParameter(tf, "indel_prob", LogicalType::DOUBLE);
	AddNamedParameter(tf, "indel_max", LogicalType::INTEGER);
	AddNamedParameter(tf, "alignment", LogicalType::VARCHAR);
	AddNamedParameter(tf, "sample_id", LogicalType::VARCHAR);
	AddNamedParameter(tf, "id_col", LogicalType::VARCHAR);
	AddNamedParameter(tf, "sequence_col", LogicalType::VARCHAR);
	AddNamedParameter(tf, "count_col", LogicalType::VARCHAR);
	tf.order_preservation_type = OrderPreservationType::NO_ORDER;
	return tf;
}

void DeblurTableFunction::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(GetFunction());
}

} // namespace duckdb
