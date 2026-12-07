#include "search_sequences_hmmsearch.hpp"

#include "HmmerModel.hpp"
#include "HmmerSearch.hpp"
#include "catalog_utils.hpp"
#include "id_column_utils.hpp"
#include "miint_function_reference.hpp"
#include "miint_named_parameter.hpp"
#include "miint_streaming_query.hpp"
#include "read_hmm.hpp"
#include "sequence_table_reader.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/parallel/task_scheduler.hpp"
#include "duckdb/parser/parsed_data/create_table_function_info.hpp"

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace duckdb {

namespace {

using miint::hmmer::DomainHit;
using miint::hmmer::FloatList;
using miint::hmmer::FloatLists;
using miint::hmmer::Model;
using miint::hmmer::ModelRow;
using miint::hmmer::TransitionsRow;

constexpr const char *FN = "search_sequences_hmmsearch";

// The columns of the models table a search reads (the ones BuildModel reads),
// in read_hmm's order. Each must have read_hmm's type.
enum ModelColumn : idx_t {
	NAME,
	ACCESSION,
	LENGTH,
	ALPHABET,
	GATHERING_THRESHOLD_SEQUENCE,
	GATHERING_THRESHOLD_DOMAIN,
	TRUSTED_CUTOFF_SEQUENCE,
	TRUSTED_CUTOFF_DOMAIN,
	NOISE_CUTOFF_SEQUENCE,
	NOISE_CUTOFF_DOMAIN,
	CONSENSUS,
	MSV_MU,
	MSV_LAMBDA,
	VITERBI_MU,
	VITERBI_LAMBDA,
	FORWARD_TAU,
	FORWARD_LAMBDA,
	MATCH_EMISSIONS,
	INSERT_EMISSIONS,
	TRANSITIONS,
	NODE0_INSERT_EMISSIONS,
	NODE0_TRANSITIONS,
	COMPOSITION,
	MODEL_MASK,
	MODEL_COLUMN_COUNT
};
constexpr const char *MODEL_COLUMNS[] = {
    "hmm_name",
    "hmm_accession",
    "hmm_length",
    "alphabet",
    "gathering_threshold_sequence",
    "gathering_threshold_domain",
    "trusted_cutoff_sequence",
    "trusted_cutoff_domain",
    "noise_cutoff_sequence",
    "noise_cutoff_domain",
    "consensus",
    "msv_mu",
    "msv_lambda",
    "viterbi_mu",
    "viterbi_lambda",
    "forward_tau",
    "forward_lambda",
    "match_emissions",
    "insert_emissions",
    "transitions",
    "node0_insert_emissions",
    "node0_transitions",
    "composition",
    "model_mask",
};
static_assert(sizeof(MODEL_COLUMNS) / sizeof(MODEL_COLUMNS[0]) == MODEL_COLUMN_COUNT, "a name per ModelColumn");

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
	    {"sequence_bit_score", LogicalType::DOUBLE},
	    {"sequence_bias", LogicalType::DOUBLE},
	    {"sequence_log_pvalue", LogicalType::DOUBLE},
	    {"sequence_pvalue", LogicalType::DOUBLE},
	    {"sequence_evalue", LogicalType::DOUBLE},
	    {"sequence_included", LogicalType::BOOLEAN},
	    {"domain_count", LogicalType::INTEGER},
	    {"domain_index", LogicalType::INTEGER},
	    {"domain_bit_score", LogicalType::DOUBLE},
	    {"domain_bias", LogicalType::DOUBLE},
	    {"domain_log_pvalue", LogicalType::DOUBLE},
	    {"domain_pvalue", LogicalType::DOUBLE},
	    {"domain_i_evalue", LogicalType::DOUBLE},
	    {"domain_c_evalue", LogicalType::DOUBLE},
	    {"domain_mean_posterior", LogicalType::DOUBLE},
	    {"hmm_start", LogicalType::BIGINT},
	    {"hmm_stop", LogicalType::BIGINT},
	    {"position", LogicalType::BIGINT},
	    {"stop_position", LogicalType::BIGINT},
	    {"envelope_position", LogicalType::BIGINT},
	    {"envelope_stop_position", LogicalType::BIGINT},
	};
}

struct BindData : public TableFunctionData {
	std::string sequences;
	std::string models;
	SequenceTableSchema schema;
	miint::hmmer::SearchOptions options;
};

struct GlobalState : public GlobalTableFunctionState {
	// Null when the models table has no rows: nothing is searched, and the
	// sequences are not read.
	std::unique_ptr<miint::hmmer::SearchModels> models;
	std::unique_ptr<QuerySequenceStream> stream;
	// The sequences counted for Z, when z isn't given.
	std::optional<idx_t> counted;
	idx_t max_threads = 1;

	idx_t MaxThreads() const override {
		return max_threads;
	}
};

struct LocalState : public LocalTableFunctionState {
	std::unique_ptr<miint::hmmer::Searcher> searcher;
	miint::SequenceRecordBatch batch;
	// The rows of the batch's sequences not yet output, each with the index of
	// its sequence in the batch.
	std::vector<DomainHit> hits;
	std::vector<idx_t> sequence_of;
	idx_t emitted = 0;
};

// The relation name a positional argument gives.
std::string RelationName(TableFunctionBindInput &input, idx_t i, const char *what) {
	if (input.inputs[i].IsNull()) {
		throw BinderException("%s: the %s table name must not be NULL", FN, what);
	}
	std::string name = StringValue::Get(input.inputs[i]);
	RejectCTERelationName(input, name);
	return name;
}

// A named parameter's value, or null when it isn't given. A NULL is refused.
const Value *Parameter(TableFunctionBindInput &input, const char *name) {
	auto it = input.named_parameters.find(Identifier(name));
	if (it == input.named_parameters.end()) {
		return nullptr;
	}
	if (it->second.IsNull()) {
		throw BinderException("%s: %s must not be NULL", FN, name);
	}
	return &it->second;
}

miint::hmmer::SearchOptions ParseOptions(TableFunctionBindInput &input) {
	miint::hmmer::SearchOptions options;
	const auto real = [&input](const char *name, std::optional<double> &out) {
		if (const Value *value = Parameter(input, name)) {
			out = value->GetValue<double>();
		}
	};
	const auto boolean = [&input](const char *name, std::optional<bool> &out) {
		if (const Value *value = Parameter(input, name)) {
			out = value->GetValue<bool>();
		}
	};
	real("z", options.z);
	real("domain_z", options.domain_z);
	if (const Value *value = Parameter(input, "seed")) {
		options.seed = value->GetValue<int32_t>();
	}
	real("max_evalue", options.max_evalue);
	real("min_bit_score", options.min_bit_score);
	real("include_max_evalue", options.include_max_evalue);
	real("include_min_bit_score", options.include_min_bit_score);
	if (const Value *value = Parameter(input, "cutoff")) {
		const std::string cutoff = StringValue::Get(*value);
		if (cutoff == "gathering") {
			options.cutoff = miint::hmmer::Cutoff::GATHERING;
		} else if (cutoff == "trusted") {
			options.cutoff = miint::hmmer::Cutoff::TRUSTED;
		} else if (cutoff == "noise") {
			options.cutoff = miint::hmmer::Cutoff::NOISE;
		} else {
			throw BinderException("%s: cutoff must be 'gathering', 'trusted' or 'noise' (got '%s')", FN, cutoff);
		}
	}
	boolean("max_sensitivity", options.max_sensitivity);
	real("msv_threshold", options.msv_threshold);
	real("viterbi_threshold", options.viterbi_threshold);
	real("forward_threshold", options.forward_threshold);
	boolean("bias_filter", options.bias_filter);
	boolean("null2", options.null2);
	try {
		miint::hmmer::CheckSearchOptions(options);
	} catch (const std::invalid_argument &e) {
		throw BinderException("%s: %s", FN, e.what());
	}
	return options;
}

// --- A model row, from a chunk of the models table ---

template <class T>
std::optional<T> ValueAt(const UnifiedVectorFormat &format, idx_t i) {
	const idx_t at = format.sel->get_index(i);
	if (!format.validity.RowIsValid(at)) {
		return std::nullopt;
	}
	return UnifiedVectorFormat::GetData<T>(format)[at];
}

std::optional<std::string> TextAt(const UnifiedVectorFormat &format, idx_t i) {
	const auto text = ValueAt<string_t>(format, i);
	if (!text) {
		return std::nullopt;
	}
	return text->GetString();
}

// The list entry of row <i> of a LIST column, or none for a NULL list.
std::optional<list_entry_t> ListAt(const RecursiveUnifiedVectorFormat &format, idx_t i) {
	return ValueAt<list_entry_t>(format.unified, i);
}

std::optional<FloatList> FloatListAt(const RecursiveUnifiedVectorFormat &format, idx_t i) {
	const auto list = ListAt(format, i);
	if (!list) {
		return std::nullopt;
	}
	FloatList values;
	values.reserve(list->length);
	for (idx_t k = 0; k < list->length; k++) {
		values.push_back(ValueAt<float>(format.children[0].unified, list->offset + k));
	}
	return values;
}

std::optional<FloatLists> FloatListsAt(const RecursiveUnifiedVectorFormat &format, idx_t i) {
	const auto list = ListAt(format, i);
	if (!list) {
		return std::nullopt;
	}
	FloatLists nodes;
	nodes.reserve(list->length);
	for (idx_t k = 0; k < list->length; k++) {
		nodes.push_back(FloatListAt(format.children[0], list->offset + k));
	}
	return nodes;
}

// Row <i> of a STRUCT of read_hmm's transitions type: its fields are mm, mi,
// md, im, ii, dm, dd, in that order.
std::optional<TransitionsRow> TransitionsAt(const RecursiveUnifiedVectorFormat &format, idx_t i) {
	const idx_t at = format.unified.sel->get_index(i);
	if (!format.unified.validity.RowIsValid(at)) {
		return std::nullopt;
	}
	std::optional<float> TransitionsRow::*const fields[] = {
	    &TransitionsRow::mm, &TransitionsRow::mi, &TransitionsRow::md, &TransitionsRow::im,
	    &TransitionsRow::ii, &TransitionsRow::dm, &TransitionsRow::dd};
	D_ASSERT(format.children.size() == std::size(fields));
	TransitionsRow row;
	for (idx_t f = 0; f < std::size(fields); f++) {
		row.*fields[f] = ValueAt<float>(format.children[f].unified, at);
	}
	return row;
}

std::optional<std::vector<std::optional<TransitionsRow>>> TransitionsListAt(const RecursiveUnifiedVectorFormat &format,
                                                                            idx_t i) {
	const auto list = ListAt(format, i);
	if (!list) {
		return std::nullopt;
	}
	std::vector<std::optional<TransitionsRow>> nodes;
	nodes.reserve(list->length);
	for (idx_t k = 0; k < list->length; k++) {
		nodes.push_back(TransitionsAt(format.children[0], list->offset + k));
	}
	return nodes;
}

ModelRow RowAt(const std::vector<RecursiveUnifiedVectorFormat> &columns, idx_t i) {
	ModelRow row;
	row.hmm_name = TextAt(columns[NAME].unified, i);
	row.hmm_accession = TextAt(columns[ACCESSION].unified, i);
	row.hmm_length = ValueAt<int64_t>(columns[LENGTH].unified, i);
	row.alphabet = TextAt(columns[ALPHABET].unified, i);
	row.gathering_threshold_sequence = ValueAt<float>(columns[GATHERING_THRESHOLD_SEQUENCE].unified, i);
	row.gathering_threshold_domain = ValueAt<float>(columns[GATHERING_THRESHOLD_DOMAIN].unified, i);
	row.trusted_cutoff_sequence = ValueAt<float>(columns[TRUSTED_CUTOFF_SEQUENCE].unified, i);
	row.trusted_cutoff_domain = ValueAt<float>(columns[TRUSTED_CUTOFF_DOMAIN].unified, i);
	row.noise_cutoff_sequence = ValueAt<float>(columns[NOISE_CUTOFF_SEQUENCE].unified, i);
	row.noise_cutoff_domain = ValueAt<float>(columns[NOISE_CUTOFF_DOMAIN].unified, i);
	row.consensus = TextAt(columns[CONSENSUS].unified, i);
	row.msv_mu = ValueAt<float>(columns[MSV_MU].unified, i);
	row.msv_lambda = ValueAt<float>(columns[MSV_LAMBDA].unified, i);
	row.viterbi_mu = ValueAt<float>(columns[VITERBI_MU].unified, i);
	row.viterbi_lambda = ValueAt<float>(columns[VITERBI_LAMBDA].unified, i);
	row.forward_tau = ValueAt<float>(columns[FORWARD_TAU].unified, i);
	row.forward_lambda = ValueAt<float>(columns[FORWARD_LAMBDA].unified, i);
	row.match_emissions = FloatListsAt(columns[MATCH_EMISSIONS], i);
	row.insert_emissions = FloatListsAt(columns[INSERT_EMISSIONS], i);
	row.transitions = TransitionsListAt(columns[TRANSITIONS], i);
	row.node0_insert_emissions = FloatListAt(columns[NODE0_INSERT_EMISSIONS], i);
	row.node0_transitions = TransitionsAt(columns[NODE0_TRANSITIONS], i);
	row.composition = FloatListAt(columns[COMPOSITION], i);
	row.model_mask = TextAt(columns[MODEL_MASK].unified, i);
	return row;
}

// Every model of the models table, each row checked and built. One streamed
// read: only a chunk of rows is held at a time, besides the models.
std::vector<Model> ReadModels(ClientContext &context, const BindData &bind) {
	const std::string relation = "models table '" + bind.models + "'";
	std::string sql = "SELECT ";
	for (idx_t c = 0; c < MODEL_COLUMN_COUNT; c++) {
		sql += (c ? ", " : "") + SQLIdentifier::ToString(MODEL_COLUMNS[c]);
	}
	sql += " FROM " + SQLIdentifier::ToString(bind.models);

	auto conn = MakeReadOnlyHelperConnection(context);
	auto stream = SubmitStream(conn, sql);
	if (stream->HasError()) {
		throw InvalidInputException("%s: failed to read %s: %s", FN, relation, stream->GetError());
	}
	const auto &types = stream->GetTypes();
	for (idx_t c = 0; c < MODEL_COLUMN_COUNT; c++) {
		CheckBoundType(FN, relation, MODEL_COLUMNS[c], types[c], ReadHmmTableFunction::ColumnType(MODEL_COLUMNS[c]));
	}

	std::vector<Model> models;
	std::vector<RecursiveUnifiedVectorFormat> columns(MODEL_COLUMN_COUNT);
	while (true) {
		context.BlockingInterruptCheck();
		auto chunk = stream->Fetch();
		if (!chunk || chunk->size() == 0) {
			if (stream->HasError()) {
				throw InvalidInputException("%s: failed to read %s: %s", FN, relation, stream->GetError());
			}
			return models;
		}
		for (idx_t c = 0; c < MODEL_COLUMN_COUNT; c++) {
			columns[c] = RecursiveUnifiedVectorFormat();
			Vector::RecursiveToUnifiedFormat(chunk->data[c], columns[c]);
		}
		for (idx_t i = 0; i < chunk->size(); i++) {
			try {
				models.push_back(miint::hmmer::BuildModel(RowAt(columns, i)));
			} catch (const miint::hmmer::ModelRowError &e) {
				throw InvalidInputException("%s: %s: %s", FN, relation, e.what());
			}
		}
	}
}

// The sequences a search will take: the rows whose read_id and sequence1 are
// both set, as QuerySequenceStream skips the others.
idx_t CountSequences(ClientContext &context, const BindData &bind) {
	auto conn = MakeReadOnlyHelperConnection(context);
	auto result = conn.Query("SELECT count(*) FROM (" + BuildQueryReadsSelect(bind.sequences, bind.schema) +
	                         ") WHERE read_id IS NOT NULL AND sequence1 IS NOT NULL");
	if (result->HasError()) {
		throw InvalidInputException("%s: failed to count the sequences of '%s': %s", FN, bind.sequences,
		                            result->GetError());
	}
	return result->Collection().GetValue(0, 0).GetValue<idx_t>();
}

// Z is the number of sequences counted before the search. A relation that
// gives the search other rows than the count saw would give wrong E-values.
// <ended>: the stream has given its last batch.
void CheckCount(const GlobalState &gstate, const BindData &bind, bool ended) {
	if (!gstate.counted) {
		return;
	}
	const idx_t delivered = gstate.stream->RowsDelivered();
	const idx_t counted = *gstate.counted;
	if (delivered > counted) {
		throw InvalidInputException("%s: '%s' gave more than %s sequences to search after %s were counted for Z", FN,
		                            bind.sequences, std::to_string(counted), std::to_string(counted));
	}
	if (ended && delivered != counted) {
		throw InvalidInputException("%s: '%s' gave %s sequences to search after %s were counted for Z", FN,
		                            bind.sequences, std::to_string(delivered), std::to_string(counted));
	}
}

} // namespace

unique_ptr<FunctionData> SearchSequencesHmmsearchTableFunction::Bind(ClientContext &context,
                                                                     TableFunctionBindInput &input,
                                                                     vector<LogicalType> &return_types,
                                                                     vector<Identifier> &names) {
	auto data = make_uniq<BindData>();
	data->sequences = RelationName(input, 0, "sequences");
	data->models = RelationName(input, 1, "models");

	// read_id and sequence1 are searched; sequence2 is read only to refuse a
	// row that has one.
	data->schema = ValidateSequenceTableSchema(context, data->sequences, /*allow_bigint=*/true);
	data->schema.has_qual1 = false;
	data->schema.has_qual2 = false;

	const auto models = GetTableOrViewColumns(context, data->models, "Models table");
	for (const char *column : MODEL_COLUMNS) {
		const auto found = std::find_if(models.names.begin(), models.names.end(),
		                                [column](const string &name) { return StringUtil::Lower(name) == column; });
		if (found == models.names.end()) {
			throw BinderException("%s: models table '%s' has no column '%s'", FN, data->models, column);
		}
		const LogicalType &type = models.types[static_cast<idx_t>(found - models.names.begin())];
		const LogicalType expected = ReadHmmTableFunction::ColumnType(column);
		if (type != expected) {
			throw BinderException("%s: column '%s' of models table '%s' is %s; read_hmm's is %s", FN, column,
			                      data->models, type.ToString(), expected.ToString());
		}
	}

	data->options = ParseOptions(input);

	vector<string> column_names;
	for (const auto &column : OutputColumns(data->schema.id_type)) {
		column_names.push_back(column.name);
		return_types.push_back(column.type);
	}
	names = StringsToIdentifiers(column_names);
	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> SearchSequencesHmmsearchTableFunction::InitGlobal(ClientContext &context,
                                                                                       TableFunctionInitInput &input) {
	auto &bind = input.bind_data->Cast<BindData>();
	auto gstate = make_uniq<GlobalState>();

	std::vector<Model> models = ReadModels(context, bind);
	if (models.empty()) {
		return std::move(gstate);
	}
	miint::hmmer::SearchOptions options = bind.options;
	const idx_t model_count = models.size();
	try {
		// Before the count, so that models the search refuses cost no read of
		// the sequences.
		miint::hmmer::CheckModels(models, options);
		if (!options.z) {
			gstate->counted = CountSequences(context, bind);
			options.z = static_cast<double>(*gstate->counted);
		}
		gstate->models = make_uniq<miint::hmmer::SearchModels>(std::move(models), options);
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: models table '%s': %s", FN, bind.models, e.what());
	}
	// A batch is a thread's unit of work. With many models, a sequence is much
	// work, so batches are smaller and still spread over the threads.
	const idx_t batch_size = std::max<idx_t>(1, STANDARD_VECTOR_SIZE / model_count);
	gstate->stream = make_uniq<QuerySequenceStream>(context, bind.sequences, bind.schema, batch_size);
	gstate->max_threads = NumericCast<idx_t>(TaskScheduler::GetScheduler(context).NumberOfThreads());
	return std::move(gstate);
}

unique_ptr<LocalTableFunctionState> SearchSequencesHmmsearchTableFunction::InitLocal(ExecutionContext &,
                                                                                     TableFunctionInitInput &,
                                                                                     GlobalTableFunctionState *global) {
	auto &gstate = global->Cast<GlobalState>();
	auto lstate = make_uniq<LocalState>();
	if (gstate.models) {
		lstate->searcher = make_uniq<miint::hmmer::Searcher>(*gstate.models);
	}
	return std::move(lstate);
}

void SearchSequencesHmmsearchTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p,
                                                    DataChunk &output) {
	auto &bind = data_p.bind_data->Cast<BindData>();
	auto &gstate = data_p.global_state->Cast<GlobalState>();
	auto &lstate = data_p.local_state->Cast<LocalState>();
	if (!gstate.models) {
		output.SetChildCardinality(0);
		return;
	}

	// Search batches until there is something to output, or the sequences run
	// out. A batch can give no rows at all, and an empty chunk would end the
	// scan.
	while (lstate.emitted >= lstate.hits.size()) {
		auto batch = gstate.stream->FetchSubBatch();
		CheckCount(gstate, bind, batch.empty());
		if (batch.empty()) {
			output.SetChildCardinality(0);
			return;
		}
		lstate.batch = std::move(batch);
		lstate.hits.clear();
		lstate.sequence_of.clear();
		lstate.emitted = 0;
		for (idx_t s = 0; s < lstate.batch.size(); s++) {
			context.BlockingInterruptCheck();
			// The stream gives a NULL sequence2 as empty.
			if (lstate.batch.is_paired && !lstate.batch.sequences2[s].empty()) {
				throw InvalidInputException("%s: sequence '%s' has a sequence2; a search takes one sequence per row",
				                            FN, lstate.batch.read_ids[s]);
			}
			try {
				lstate.searcher->Search(lstate.batch.sequences1[s], lstate.hits);
			} catch (const miint::hmmer::SequenceError &e) {
				throw InvalidInputException("%s: sequence '%s' %s", FN, lstate.batch.read_ids[s], e.what());
			} catch (const std::runtime_error &e) {
				throw InvalidInputException("%s: sequence '%s': %s", FN, lstate.batch.read_ids[s], e.what());
			}
			lstate.sequence_of.resize(lstate.hits.size(), s);
		}
	}

	const idx_t count = std::min<idx_t>(STANDARD_VECTOR_SIZE, lstate.hits.size() - lstate.emitted);
	const LogicalType &read_id_type = bind.schema.id_type;
	auto score = [&output](idx_t column) {
		return FlatVector::GetDataMutable<double>(output.data[column]);
	};
	auto integer = [&output](idx_t column) {
		return FlatVector::GetDataMutable<int32_t>(output.data[column]);
	};
	auto bigint = [&output](idx_t column) {
		return FlatVector::GetDataMutable<int64_t>(output.data[column]);
	};
	for (idx_t row = 0; row < count; row++) {
		const idx_t at = lstate.emitted + row;
		const DomainHit &hit = lstate.hits[at];
		SetResultTextCell(output.data[0], row, gstate.models->Name(hit.model));
		const char *accession = gstate.models->Accession(hit.model);
		SetResultTextCell(output.data[1], row,
		                  accession ? std::optional<std::string_view>(accession) : std::optional<std::string_view>());
		EmitIdCell(output.data[2], row, lstate.batch.read_ids[lstate.sequence_of[at]], read_id_type);
		score(3)[row] = hit.sequence_bit_score;
		score(4)[row] = hit.sequence_bias;
		score(5)[row] = hit.sequence_log_pvalue;
		score(6)[row] = hit.sequence_pvalue;
		score(7)[row] = hit.sequence_evalue;
		FlatVector::GetDataMutable<bool>(output.data[8])[row] = hit.sequence_included;
		integer(9)[row] = hit.domain_count;
		integer(10)[row] = hit.domain_index;
		score(11)[row] = hit.domain_bit_score;
		score(12)[row] = hit.domain_bias;
		score(13)[row] = hit.domain_log_pvalue;
		score(14)[row] = hit.domain_pvalue;
		score(15)[row] = hit.domain_i_evalue;
		if (hit.domain_c_evalue) {
			score(16)[row] = *hit.domain_c_evalue;
		} else {
			FlatVector::ValidityMutable(output.data[16]).SetInvalid(row);
		}
		score(17)[row] = hit.domain_mean_posterior;
		bigint(18)[row] = hit.hmm_start;
		bigint(19)[row] = hit.hmm_stop;
		bigint(20)[row] = hit.position;
		bigint(21)[row] = hit.stop_position;
		bigint(22)[row] = hit.envelope_position;
		bigint(23)[row] = hit.envelope_stop_position;
	}
	lstate.emitted += count;
	output.SetChildCardinality(count);
}

TableFunction SearchSequencesHmmsearchTableFunction::GetFunction() {
	TableFunction tf("search_sequences_hmmsearch", {LogicalType::VARCHAR, LogicalType::VARCHAR}, Execute, Bind,
	                 InitGlobal, InitLocal);
	tf.GetSignature().GetParameter(0).SetName("sequences");
	tf.GetSignature().GetParameter(1).SetName("models");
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
	CreateTableFunctionInfo info(GetFunction());
	info.on_conflict = OnCreateConflict::ALTER_ON_CONFLICT;
	info.descriptions.push_back(::miint::reference::search_sequences_hmmsearch());
	loader.RegisterFunction(std::move(info));
}

} // namespace duckdb
