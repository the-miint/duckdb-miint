#include "build_hmm.hpp"

#include "HmmerBuild.hpp"
#include "HmmerProfile.hpp"
#include "catalog_utils.hpp"
#include "function_reference.hpp"
#include "hmm_columns.hpp"
#include "hmmer_table_common.hpp"
#include "id_column_utils.hpp"
#include "miint_named_parameter.hpp"
#include "miint_streaming_query.hpp"
#include "tree_function_utils.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/parallel/task_executor.hpp"
#include "duckdb/parallel/task_scheduler.hpp"

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace duckdb {

namespace {

using miint::hmmer::Alignment;
using miint::hmmer::BuildError;
using miint::hmmer::BuildOptions;
using miint::hmmer::EffectiveWeighting;
using miint::hmmer::Prior;
using miint::hmmer::ProfileBuilder;
using miint::hmmer::ProfileHmm;
using miint::hmmer::Weighting;

constexpr const char *FN = "build_hmm";

struct BindData : public TableFunctionData {
	std::string msa_table;
	LogicalType read_id_type;
	// The one model's name, or none when the table has an hmm_name column.
	std::optional<std::string> name;
	BuildOptions options;
};

// --- Bind ---

// Sets <out> from the named parameter when it is given: one of <choices>' texts, in this case.
template <class T>
void SetFromChoice(TableFunctionBindInput &input, const char *name,
                   const std::vector<std::pair<const char *, T>> &choices, std::optional<T> &out) {
	const Value *value = hmmer_table::Parameter(FN, input, name);
	if (!value) {
		return;
	}
	const std::string given = StringValue::Get(*value);
	std::string expected;
	for (size_t i = 0; i < choices.size(); i++) {
		if (given == choices[i].first) {
			out = choices[i].second;
			return;
		}
		expected += (i == 0 ? "'" : i + 1 == choices.size() ? " or '" : ", '") + std::string(choices[i].first) + "'";
	}
	throw BinderException("%s: %s must be %s (got '%s')", FN, name, expected, given);
}

BuildOptions ParseOptions(TableFunctionBindInput &input) {
	BuildOptions options;
	const Value *alphabet = hmmer_table::Parameter(FN, input, "alphabet");
	if (!alphabet) {
		throw BinderException("%s: alphabet is required (amino, DNA or RNA): build_hmm never guesses it", FN);
	}
	options.alphabet = StringValue::Get(*alphabet);
	const auto set = [&input](const char *name, auto &out) {
		hmmer_table::SetFromParameter(FN, input, name, out);
	};
	set("symbol_fraction", options.symbol_fraction);
	set("fragment_threshold", options.fragment_threshold);
	SetFromChoice<Weighting>(input, "weighting",
	                         {{"pb", Weighting::POSITION_BASED},
	                          {"gsc", Weighting::GSC},
	                          {"blosum", Weighting::BLOSUM},
	                          {"none", Weighting::NONE}},
	                         options.weighting);
	set("weighting_identity", options.weighting_identity);
	SetFromChoice<EffectiveWeighting>(input, "effective_weighting",
	                                  {{"entropy", EffectiveWeighting::ENTROPY},
	                                   {"cluster", EffectiveWeighting::CLUSTER},
	                                   {"none", EffectiveWeighting::NONE}},
	                                  options.effective_weighting);
	set("effective_sequence_count", options.effective_sequence_count);
	set("relative_entropy", options.relative_entropy);
	set("entropy_sigma", options.entropy_sigma);
	set("cluster_identity", options.cluster_identity);
	SetFromChoice<Prior>(input, "prior",
	                     {{"default", Prior::DEFAULT}, {"none", Prior::NONE}, {"laplace", Prior::LAPLACE}},
	                     options.prior);
	set("single_matrix", options.single_matrix);
	set("matrix", options.matrix);
	set("gap_open", options.gap_open);
	set("gap_extend", options.gap_extend);
	set("msv_length", options.msv_length);
	set("msv_count", options.msv_count);
	set("viterbi_length", options.viterbi_length);
	set("viterbi_count", options.viterbi_count);
	set("forward_length", options.forward_length);
	set("forward_count", options.forward_count);
	set("forward_tail_mass", options.forward_tail_mass);
	set("seed", options.seed);
	set("window_beta", options.window_beta);
	set("window_length", options.window_length);
	set("max_insert_length", options.max_insert_length);
	hmmer_table::CheckOptions(FN, [&] { miint::hmmer::CheckBuildOptions(options); });
	return options;
}

[[noreturn]] void ThrowColumnType(const BindData &data, const char *column, const LogicalType &type,
                                  const char *expected) {
	throw BinderException("%s: column '%s' of msa table '%s' is %s; it must be %s", FN, column, data.msa_table,
	                      type.ToString(), expected);
}

// Checks the table's columns; true when it has an hmm_name.
bool CheckColumns(ClientContext &context, BindData &data) {
	const auto columns = GetTableOrViewColumns(context, data.msa_table, "MSA table");
	const auto required = [&](const char *column) {
		LogicalType type;
		if (!FindColumnType(columns, column, type)) {
			throw BinderException("%s: msa table '%s' has no column '%s'", FN, data.msa_table, column);
		}
		return type;
	};
	data.read_id_type = required("read_id");
	if (!IsAllowedIdType(data.read_id_type)) {
		ThrowColumnType(data, "read_id", data.read_id_type, "VARCHAR, BIGINT or UUID");
	}
	const LogicalType sequence_type = required("aligned_sequence");
	if (sequence_type != LogicalType::VARCHAR) {
		ThrowColumnType(data, "aligned_sequence", sequence_type, "VARCHAR");
	}
	LogicalType name_type;
	if (!FindColumnType(columns, "hmm_name", name_type)) {
		return false;
	}
	if (name_type != LogicalType::VARCHAR) {
		ThrowColumnType(data, "hmm_name", name_type, "VARCHAR");
	}
	return true;
}

// --- Reading the alignments ---

// The table's alignments, one at a time, in the order its rows are read: a model's rows are the ones in a run of one
// hmm_name, or all of them without that column. One streamed read, which holds a chunk of rows besides the alignment
// being gathered.
class AlignmentReader {
public:
	AlignmentReader(ClientContext &context, const BindData &bind)
	    : context(context), bind(bind), conn(MakeReadOnlyHelperConnection(context)) {
		std::vector<std::pair<std::string, LogicalType>> columns {{"read_id", bind.read_id_type},
		                                                          {"aligned_sequence", LogicalType::VARCHAR}};
		std::string sql = "SELECT read_id, aligned_sequence";
		if (!bind.name) {
			columns.emplace_back("hmm_name", LogicalType::VARCHAR);
			sql += ", hmm_name";
		}
		stream = SubmitStream(conn, sql + " FROM " + SQLIdentifier::ToString(bind.msa_table));
		CheckRead();
		const auto &types = stream->GetTypes();
		for (size_t i = 0; i < columns.size(); i++) {
			CheckBoundType(FN, "msa table '" + bind.msa_table + "'", columns[i].first, types[i], columns[i].second);
		}
	}

	// The next model's alignment, or none when the rows have run out. Throws for a row no alignment can hold.
	std::optional<Alignment> Next() {
		if (!FindRow()) {
			return std::nullopt;
		}
		Alignment alignment;
		alignment.name = StartModel();
		do {
			if (!bind.name && (name_nulls[row] || names[row] != alignment.name)) {
				break; // another model's row, or one with no name: the next call's
			}
			AddRow(alignment);
			row++;
		} while (FindRow());
		return alignment;
	}

private:
	void CheckRead() {
		if (stream->HasError()) {
			throw InvalidInputException("%s: failed to read '%s': %s", FN, bind.msa_table, stream->GetError());
		}
	}

	// Makes <row> a row of the chunk held, reading the next chunk when it is past this one. False when the rows have
	// run out.
	bool FindRow() {
		if (row < read_ids.size()) {
			return true;
		}
		if (all_read) {
			return false;
		}
		row = 0;
		read_ids.clear();
		context.InterruptCheck();
		const auto chunk = stream->Fetch();
		// A read that fails part-way ends the stream like a finished one; only the error tells.
		CheckRead();
		if (!chunk || chunk->size() == 0) {
			all_read = true;
			return false;
		}
		ExtractIdColumnAsStrings(*chunk, 0, bind.read_id_type, read_ids, read_id_nulls);
		ExtractIdColumnAsStrings(*chunk, 1, LogicalType::VARCHAR, sequences, sequence_nulls);
		if (!bind.name) {
			ExtractIdColumnAsStrings(*chunk, 2, LogicalType::VARCHAR, names, name_nulls);
		}
		return true;
	}

	// The name of the model <row> starts, checked.
	std::string StartModel() {
		if (bind.name) {
			return *bind.name;
		}
		if (name_nulls[row]) {
			ThrowForName("is NULL");
		}
		const std::string &name = names[row];
		if (name.empty()) {
			ThrowForName("is empty");
		}
		try {
			miint::hmmer::CheckModelName(name);
		} catch (const std::invalid_argument &e) {
			// Its message starts with "name".
			ThrowForSequence(std::string("hmm_") + e.what());
		}
		if (!started.insert(name).second) {
			throw InvalidInputException("%s: model '%s' resumes after model '%s': group each model's rows together, in "
			                            "its alignment's order",
			                            FN, name, previous);
		}
		previous = name;
		return name;
	}

	[[noreturn]] void ThrowForName(const char *what) {
		ThrowForSequence(std::string("hmm_name ") + what);
	}

	// For a row whose model has no name to give.
	[[noreturn]] void ThrowForSequence(const std::string &what) {
		if (read_id_nulls[row]) {
			throw InvalidInputException("%s: a sequence whose read_id is NULL: %s", FN, what);
		}
		throw InvalidInputException("%s: sequence '%s': %s", FN, read_ids[row], what);
	}

	void AddRow(Alignment &alignment) {
		if (read_id_nulls[row]) {
			throw InvalidInputException("%s: model '%s': read_id is NULL (the model's sequence %llu)", FN,
			                            alignment.name, alignment.sequences.size() + 1);
		}
		if (sequence_nulls[row]) {
			throw InvalidInputException("%s: model '%s', sequence '%s': aligned_sequence is NULL", FN, alignment.name,
			                            read_ids[row]);
		}
		alignment.sequences.push_back({std::move(read_ids[row]), std::move(sequences[row])});
	}

	ClientContext &context;
	const BindData &bind;
	Connection conn;
	unique_ptr<StreamingQuery> stream;

	// The chunk held, a value and whether it is NULL per row, and the next row to take.
	std::vector<std::string> read_ids, sequences, names;
	std::vector<bool> read_id_nulls, sequence_nulls, name_nulls;
	size_t row = 0;
	bool all_read = false;

	std::unordered_set<std::string> started; // the models whose first row was read
	std::string previous;                    // the last of them
};

// --- Building the models ---

// What the scan and the builds it schedules share. The scan runs on one thread. It reads an alignment at a time and
// schedules each one's build, so many at a time, and outputs the models as they finish; while it has neither to do, it
// runs a build itself.
//
// The query fails with the error of the first model in the order read that has one, whichever is found first: the
// models before a failed one were scheduled before it, and they are built before the scan throws. An interrupt or the
// deadline is no model's error. It stops the TaskExecutor, which keeps it.
struct GlobalState : public GlobalTableFunctionState {
	GlobalState(ClientContext &context, const BindData &bind)
	    : context(context), options(bind.options),
	      // hmmbuild loads the matrix before it reads an alignment, so a builder is made whether or not there is one.
	      builders(1), max_running(2 * NumericCast<idx_t>(TaskScheduler::GetScheduler(context).NumberOfThreads())),
	      executor(context) {
		builders[0] = MakeBuilder();
		reader = make_uniq<AlignmentReader>(context, bind);
	}

	std::unique_ptr<ProfileBuilder> MakeBuilder() const {
		try {
			return std::make_unique<ProfileBuilder>(options);
		} catch (const BuildError &e) {
			throw InvalidInputException("%s: %s", FN, e.what());
		}
	}

	std::unique_ptr<ProfileBuilder> TakeBuilder() {
		{
			std::lock_guard<std::mutex> guard(lock);
			if (!builders.empty()) {
				auto builder = std::move(builders.back());
				builders.pop_back();
				return builder;
			}
		}
		return MakeBuilder();
	}

	// Under the lock: keeps <error>, model <index>'s, if it is the first in the order read.
	void Fail(idx_t index, ErrorData error) {
		if (!failure.HasError() || index < failed_index) {
			failure = std::move(error);
			failed_index = index;
		}
	}

	ClientContext &context;
	const BuildOptions options;

	std::mutex lock; // for the members down to failed_index
	std::condition_variable build_finished;
	std::vector<std::unique_ptr<ProfileBuilder>> builders; // the ones no build is using
	idx_t running = 0;                                     // models scheduled and not finished
	std::vector<ProfileHmm> models;                        // finished and not yet output
	ErrorData failure;
	idx_t failed_index = 0;

	// The scan's own.
	const idx_t max_running;
	unique_ptr<AlignmentReader> reader;
	idx_t scheduled = 0; // models, which numbers them in the order read
	bool all_read = false;

	// Last, so that it is destroyed first: it waits for the builds that use the rest.
	TaskExecutor executor;
};

ProfileHmm BuildModel(ProfileBuilder &builder, const Alignment &alignment) {
	try {
		return builder.Build(alignment);
	} catch (const BuildError &e) {
		if (e.Sequence()) {
			throw InvalidInputException("%s: model '%s', sequence '%s': %s", FN, alignment.name,
			                            alignment.sequences[*e.Sequence()].name, e.what());
		}
		throw InvalidInputException("%s: model '%s': %s", FN, alignment.name, e.what());
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: %s", FN, e.what());
	}
}

class BuildTask : public BaseExecutorTask {
public:
	BuildTask(TaskExecutor &executor, GlobalState &state, idx_t index, Alignment alignment)
	    : BaseExecutorTask(executor), state(state), index(index), alignment(std::move(alignment)) {
	}

	void ExecuteTask() override {
		state.context.BlockingInterruptCheck();
		std::optional<ProfileHmm> model;
		std::unique_ptr<ProfileBuilder> builder;
		ErrorData error;
		if (IsNeeded()) {
			try {
				builder = state.TakeBuilder();
				model = BuildModel(*builder, alignment);
			} catch (const std::exception &e) {
				error = ErrorData(e);
			}
		}
		{
			std::lock_guard<std::mutex> guard(state.lock);
			state.running--;
			if (model) {
				state.models.push_back(std::move(*model));
				state.builders.push_back(std::move(builder));
			} else if (error.HasError()) {
				state.Fail(index, std::move(error));
			}
		}
		state.build_finished.notify_one();
	}

	string TaskType() const override {
		return "BuildHmmTask";
	}

private:
	// Not once a model read before this one has failed: the query fails with that one's error.
	bool IsNeeded() {
		std::lock_guard<std::mutex> guard(state.lock);
		return !state.failure.HasError() || index < state.failed_index;
	}

	GlobalState &state;
	const idx_t index;
	const Alignment alignment;
};

// Reads the next alignment and schedules its build. A row no alignment can hold is the failure of the model it would
// be in, so that a model read before it which fails is still the one reported.
void ReadAndSchedule(GlobalState &state) {
	std::optional<Alignment> alignment;
	try {
		alignment = state.reader->Next();
	} catch (const InterruptException &) {
		throw;
	} catch (const std::exception &e) {
		std::lock_guard<std::mutex> guard(state.lock);
		state.Fail(state.scheduled, ErrorData(e));
		return;
	}
	if (!alignment) {
		state.all_read = true;
		return;
	}
	auto task = make_uniq<BuildTask>(state.executor, state, state.scheduled, std::move(*alignment));
	state.scheduled++;
	{
		std::lock_guard<std::mutex> guard(state.lock);
		state.running++;
	}
	state.executor.ScheduleTask(std::move(task));
}

// Runs a scheduled build no thread has taken, or waits for one to finish.
void BuildOrWait(GlobalState &state, idx_t running) {
	shared_ptr<Task> task;
	if (state.executor.GetTask(task)) {
		task->Execute(TaskExecutionMode::PROCESS_ALL);
		return;
	}
	// Not for longer: an interrupted build doesn't count itself finished, and the scan checks for an interrupt too.
	std::unique_lock<std::mutex> guard(state.lock);
	state.build_finished.wait_for(guard, std::chrono::milliseconds(50), [&] { return state.running != running; });
}

} // namespace

unique_ptr<FunctionData> BuildHmmTableFunction::Bind(ClientContext &context, TableFunctionBindInput &input,
                                                     vector<LogicalType> &return_types, vector<Identifier> &names) {
	auto data = make_uniq<BindData>();
	data->msa_table = hmmer_table::RelationName(FN, input, 0, "msa");
	const bool has_names = CheckColumns(context, *data);
	hmmer_table::SetFromParameter(FN, input, "name", data->name);
	if (has_names && data->name) {
		throw BinderException("%s: name and an hmm_name column exclude each other: the column names each model", FN);
	}
	if (!has_names && !data->name) {
		throw BinderException("%s: name is required without an hmm_name column: HMMER names every model", FN);
	}
	if (data->name) {
		hmmer_table::CheckOptions(FN, [&] { miint::hmmer::CheckModelName(*data->name); });
	}
	data->options = ParseOptions(input);
	hmm_columns::Declare(return_types, names);
	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> BuildHmmTableFunction::InitGlobal(ClientContext &context,
                                                                       TableFunctionInitInput &input) {
	return make_uniq<GlobalState>(context, input.bind_data->Cast<BindData>());
}

void BuildHmmTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &state = data_p.global_state->Cast<GlobalState>();
	while (true) {
		context.BlockingInterruptCheck();
		if (state.executor.HasError()) {
			state.executor.ThrowError();
		}
		std::vector<ProfileHmm> models;
		idx_t running;
		bool failed;
		{
			std::lock_guard<std::mutex> guard(state.lock);
			running = state.running;
			failed = state.failure.HasError();
			if (failed && running == 0) {
				state.failure.Throw();
			}
			if (!failed) {
				const auto count = std::min<size_t>(STANDARD_VECTOR_SIZE, state.models.size());
				const auto first = state.models.end() - static_cast<std::ptrdiff_t>(count);
				models.assign(std::make_move_iterator(first), std::make_move_iterator(state.models.end()));
				state.models.erase(first, state.models.end());
			}
		}
		if (!models.empty()) {
			for (idx_t row = 0; row < models.size(); row++) {
				hmm_columns::WriteRow(output, row, models[row]);
			}
			output.SetChildCardinality(models.size());
			return;
		}
		if (!failed && !state.all_read && running < state.max_running) {
			ReadAndSchedule(state);
		} else if (running > 0) {
			BuildOrWait(state, running);
		} else if (!failed) {
			output.SetChildCardinality(0);
			return;
		}
	}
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
