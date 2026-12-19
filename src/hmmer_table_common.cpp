#include "hmmer_table_common.hpp"

#include "catalog_utils.hpp"
#include "id_column_utils.hpp"
#include "miint_named_parameter.hpp"
#include "read_hmm.hpp"
#include "table_function_common.hpp"
#include "tree_function_utils.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/parallel/task_executor.hpp"
#include "duckdb/parallel/task_scheduler.hpp"

#include <algorithm>
#include <optional>
#include <utility>

namespace duckdb {
namespace hmmer_table {

namespace {

using miint::hmmer::FloatList;
using miint::hmmer::FloatLists;
using miint::hmmer::Model;
using miint::hmmer::ModelRow;
using miint::hmmer::RangeWork;
using miint::hmmer::TRANSITION_FIELDS;
using miint::hmmer::TransitionsRow;

// The columns of the models table a search reads (the ones BuildModel reads),
// in read_hmm's order but the last, which only nhmmer's search reads. Each must
// have read_hmm's type.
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
	MAX_INSTANCE_LENGTH,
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
    "max_instance_length",
};
static_assert(sizeof(MODEL_COLUMNS) / sizeof(MODEL_COLUMNS[0]) == MODEL_COLUMN_COUNT, "a name per ModelColumn");

// How many of MODEL_COLUMNS, from the first, <which> search reads.
idx_t ColumnCount(ModelColumns which) {
	return which == ModelColumns::NHMMER ? MODEL_COLUMN_COUNT : MAX_INSTANCE_LENGTH;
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

// Row <i> of a STRUCT of read_hmm's transitions type, whose fields come in
// TRANSITION_FIELDS' order (CheckModelsTable checks the type is read_hmm's).
std::optional<TransitionsRow> TransitionsAt(const RecursiveUnifiedVectorFormat &format, idx_t i) {
	const idx_t at = format.unified.sel->get_index(i);
	if (!format.unified.validity.RowIsValid(at)) {
		return std::nullopt;
	}
	D_ASSERT(format.children.size() == std::size(TRANSITION_FIELDS));
	TransitionsRow row;
	for (idx_t f = 0; f < std::size(TRANSITION_FIELDS); f++) {
		row.*TRANSITION_FIELDS[f].value = ValueAt<float>(format.children[f].unified, at);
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
	if (columns.size() > MAX_INSTANCE_LENGTH) {
		row.max_instance_length = ValueAt<int64_t>(columns[MAX_INSTANCE_LENGTH].unified, i);
	}
	return row;
}

// One of ForEachItem's tasks: takes items from the shared counter until none
// are left, checking for an interrupt before each.
class ItemsTask : public BaseExecutorTask {
public:
	ItemsTask(TaskExecutor &executor, ClientContext &context, std::atomic<size_t> &next, size_t n,
	          const RangeWork &work)
	    : BaseExecutorTask(executor), context(context), next(next), n(n), work(work) {
	}

	void ExecuteTask() override {
		for (size_t i = next++; i < n; i = next++) {
			context.InterruptCheck();
			work(i, i + 1);
		}
	}

	string TaskType() const override {
		return "SearchSetupTask";
	}

private:
	ClientContext &context;
	std::atomic<size_t> &next;
	const size_t n;
	const RangeWork &work;
};

// The cutoff parameter's value.
miint::hmmer::Cutoff ParseCutoff(const char *fn, const Value &value) {
	const std::string cutoff = StringValue::Get(value);
	if (cutoff == "gathering") {
		return miint::hmmer::Cutoff::GATHERING;
	}
	if (cutoff == "trusted") {
		return miint::hmmer::Cutoff::TRUSTED;
	}
	if (cutoff == "noise") {
		return miint::hmmer::Cutoff::NOISE;
	}
	throw BinderException("%s: cutoff must be 'gathering', 'trusted' or 'noise' (got '%s')", fn, cutoff);
}

} // namespace

std::string RelationName(const char *fn, TableFunctionBindInput &input, idx_t i, const char *what) {
	if (input.inputs[i].IsNull()) {
		throw BinderException("%s: the %s table name must not be NULL", fn, what);
	}
	std::string name = StringValue::Get(input.inputs[i]);
	RejectCTERelationName(input, name);
	return name;
}

const Value *Parameter(const char *fn, TableFunctionBindInput &input, const char *name) {
	auto it = input.named_parameters.find(Identifier(name));
	if (it == input.named_parameters.end()) {
		return nullptr;
	}
	if (it->second.IsNull()) {
		throw BinderException("%s: %s must not be NULL", fn, name);
	}
	return &it->second;
}

void AddPipelineParameters(TableFunction &tf) {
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
}

void ParsePipelineOptions(const char *fn, TableFunctionBindInput &input, miint::hmmer::PipelineOptions &options) {
	if (const Value *value = Parameter(fn, input, "seed")) {
		options.seed = value->GetValue<int32_t>();
	}
	SetFromParameter(fn, input, "max_evalue", options.max_evalue);
	SetFromParameter(fn, input, "min_bit_score", options.min_bit_score);
	SetFromParameter(fn, input, "include_max_evalue", options.include_max_evalue);
	SetFromParameter(fn, input, "include_min_bit_score", options.include_min_bit_score);
	if (const Value *value = Parameter(fn, input, "cutoff")) {
		options.cutoff = ParseCutoff(fn, *value);
	}
	SetFromParameter(fn, input, "max_sensitivity", options.max_sensitivity);
	SetFromParameter(fn, input, "msv_threshold", options.msv_threshold);
	SetFromParameter(fn, input, "viterbi_threshold", options.viterbi_threshold);
	SetFromParameter(fn, input, "forward_threshold", options.forward_threshold);
	SetFromParameter(fn, input, "bias_filter", options.bias_filter);
	SetFromParameter(fn, input, "null2", options.null2);
}

void DeclareColumns(const std::vector<OutputColumn> &columns, vector<LogicalType> &return_types,
                    vector<Identifier> &names) {
	vector<string> column_names;
	for (const auto &column : columns) {
		column_names.push_back(column.name);
		return_types.push_back(column.type);
	}
	names = StringsToIdentifiers(column_names);
}

void CheckModelsTable(const char *fn, ClientContext &context, const std::string &models, ModelColumns which) {
	const auto columns = GetTableOrViewColumns(context, models, "Models table");
	for (idx_t c = 0; c < ColumnCount(which); c++) {
		const char *column = MODEL_COLUMNS[c];
		LogicalType type;
		if (!FindColumnType(columns, column, type)) {
			throw BinderException("%s: models table '%s' has no column '%s'", fn, models, column);
		}
		const LogicalType expected = ReadHmmTableFunction::ColumnType(column);
		if (type != expected) {
			throw BinderException("%s: column '%s' of models table '%s' is %s; read_hmm's is %s", fn, column, models,
			                      type.ToString(), expected.ToString());
		}
	}
}

void BindRelations(const char *fn, ClientContext &context, TableFunctionBindInput &input, ModelColumns which,
                   SearchBindData &data) {
	data.sequences = RelationName(fn, input, 0, "sequences");
	data.models = RelationName(fn, input, 1, "models");
	data.schema = ValidateSequenceTableSchema(context, data.sequences, /*allow_bigint=*/true);
	data.schema.has_qual1 = false;
	data.schema.has_qual2 = false;
	CheckModelsTable(fn, context, data.models, which);
}

void CheckOptions(const char *fn, const std::function<void()> &check) {
	try {
		check();
	} catch (const std::invalid_argument &e) {
		throw BinderException("%s: %s", fn, e.what());
	}
}

void ThrowModelsError(const char *fn, const std::string &models, const std::string &what) {
	throw InvalidInputException("%s: models table '%s': %s", fn, models, what);
}

void RefuseSequence2(const char *fn, const miint::SequenceRecordBatch &batch, idx_t row) {
	if (batch.is_paired && !batch.sequences2[row].empty()) {
		throw InvalidInputException("%s: sequence '%s' has a sequence2; a search takes one sequence per row", fn,
		                            batch.read_ids[row]);
	}
}

void RethrowForSequence(const char *fn, const std::string &read_id) {
	try {
		throw;
	} catch (const miint::hmmer::SequenceError &e) {
		throw InvalidInputException("%s: sequence '%s' %s", fn, read_id, e.what());
	} catch (const Exception &) {
		throw; // an interrupt check's: a cancel or the deadline, not the sequence's
	} catch (const std::runtime_error &e) {
		throw InvalidInputException("%s: sequence '%s': %s", fn, read_id, e.what());
	}
}

void ForEachItem(ClientContext &context, size_t n, const RangeWork &work) {
	// Before the executor, whose destructor waits for the tasks that use it.
	std::atomic<size_t> next {0};
	TaskExecutor executor(context);
	const auto threads = NumericCast<idx_t>(TaskScheduler::GetScheduler(context).NumberOfThreads());
	vector<unique_ptr<BaseExecutorTask>> tasks;
	for (idx_t t = 0; t < std::min<idx_t>(threads, n); t++) {
		tasks.push_back(make_uniq<ItemsTask>(executor, context, next, n, work));
	}
	executor.ScheduleTasks(std::move(tasks));
	executor.WorkOnTasks();
}

std::vector<Model> ReadModels(const char *fn, ClientContext &context, const std::string &models_table,
                              ModelColumns which) {
	std::vector<std::pair<std::string, LogicalType>> read;
	for (idx_t c = 0; c < ColumnCount(which); c++) {
		read.emplace_back(MODEL_COLUMNS[c], ReadHmmTableFunction::ColumnType(MODEL_COLUMNS[c]));
	}
	std::vector<Model> models;
	std::vector<RecursiveUnifiedVectorFormat> columns(ColumnCount(which));
	auto consume = [&](DataChunk &chunk) {
		for (idx_t c = 0; c < columns.size(); c++) {
			columns[c] = RecursiveUnifiedVectorFormat();
			Vector::RecursiveToUnifiedFormat(chunk.data[c], columns[c]);
		}
		std::vector<std::optional<Model>> built(chunk.size());
		std::vector<std::string> errors(chunk.size());
		ForEachItem(context, chunk.size(), [&](size_t begin, size_t end) {
			for (size_t i = begin; i < end; i++) {
				try {
					built[i].emplace(miint::hmmer::BuildModel(RowAt(columns, i)));
				} catch (const miint::hmmer::ModelRowError &e) {
					errors[i] = e.what();
				}
			}
		});
		for (idx_t i = 0; i < chunk.size(); i++) {
			if (!built[i]) {
				ThrowModelsError(fn, models_table, errors[i]);
			}
			models.push_back(std::move(*built[i]));
		}
	};
	ReadRelation(context, fn, models_table, read, consume, "models table");
	return models;
}

void SearchTasks::Fail(const std::exception &e) {
	failed = true;
	std::lock_guard<std::mutex> guard(lock);
	if (!error.HasError()) {
		error = ErrorData(e);
	}
	running--;
}

namespace {

// On the scan's first call, hands DuckDB the tasks and returns true when the
// scan is to return (SearchFinished).
bool StartSearchTasks(ClientContext &context, TableFunctionInput &input, SearchTasks &tasks,
                      const std::function<unique_ptr<AsyncTask>()> &make_task) {
	if (tasks.started) {
		return false;
	}
	tasks.started = true;
	const auto threads = NumericCast<idx_t>(TaskScheduler::GetScheduler(context).NumberOfThreads());
	vector<unique_ptr<AsyncTask>> search_tasks;
	for (idx_t i = 0; i < threads; i++) {
		search_tasks.push_back(make_task());
	}
	tasks.running = threads;
	AsyncResult search(std::move(search_tasks));
	// DuckDB schedules the tasks and calls again once they have all finished,
	// or one has failed; where the scan can't wait, it runs them here first.
	return input.HandleBlocked(search);
}

void CheckSearched(const char *fn, SearchTasks &tasks) {
	ErrorData error;
	{
		std::lock_guard<std::mutex> guard(tasks.lock);
		if (!tasks.error.HasError() && tasks.running == 0) {
			return;
		}
		error = tasks.error;
	}
	if (!error.HasError()) {
		throw InternalException("%s: the scan resumed before its search tasks finished", fn);
	}
	error.Throw();
}

} // namespace

bool SearchFinished(const char *fn, ClientContext &context, TableFunctionInput &input, SearchTasks &tasks,
                    const std::function<unique_ptr<AsyncTask>()> &make_task, const std::function<void()> &finish) {
	if (StartSearchTasks(context, input, tasks, make_task)) {
		return false;
	}
	if (!tasks.finished) {
		CheckSearched(fn, tasks);
		finish();
		tasks.finished = true;
	}
	return true;
}

void EmitModelAndTarget(DataChunk &output, idx_t row, const char *name, const char *accession,
                        const std::string &read_id, const LogicalType &read_id_type) {
	SetResultTextCell(output.data[0], row, name);
	SetResultTextCell(output.data[1], row,
	                  accession ? std::optional<std::string_view>(accession) : std::optional<std::string_view>());
	EmitIdCell(output.data[2], row, read_id, read_id_type);
}

} // namespace hmmer_table
} // namespace duckdb
