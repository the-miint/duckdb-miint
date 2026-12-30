#pragma once

#include "HmmerModel.hpp"
#include "HmmerSearch.hpp"
#include "SequenceRecord.hpp"
#include "catalog_utils.hpp"
#include "sequence_table_reader.hpp"
#include "duckdb/common/error_data.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/parallel/async_result.hpp"

#include <atomic>
#include <exception>
#include <functional>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// What the HMMER table functions share: the searches, so that they take their
// inputs and parameters, set up, search and fail alike, and build_hmm, which
// takes its table and parameters as they do. <fn>, where a function takes it, is
// the table function's name, which starts each error message.

namespace duckdb {
namespace hmmer_table {

// The relation name the positional argument <i> gives; <what> names it in the
// error ("sequences", "models").
std::string RelationName(const char *fn, TableFunctionBindInput &input, idx_t i, const char *what);

// A named parameter's value, or null when it isn't given. A NULL is refused.
const Value *Parameter(const char *fn, TableFunctionBindInput &input, const char *name);

// Sets <out> to the named parameter's value when it is given (Parameter).
template <class T>
void SetFromParameter(const char *fn, TableFunctionBindInput &input, const char *name, std::optional<T> &out) {
	if (const Value *value = Parameter(fn, input, name)) {
		out = value->GetValue<T>();
	}
}

// Sets <out> from the named parameter when it is given (Parameter): one of <choices>' texts, in this case.
template <class T, class Out>
void SetFromChoice(const char *fn, TableFunctionBindInput &input, const char *name,
                   const std::vector<std::pair<const char *, T>> &choices, Out &out) {
	const Value *value = Parameter(fn, input, name);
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
	throw BinderException("%s: %s must be %s (got '%s')", fn, name, expected, given);
}

// The type of a column the function needs of a relation, whose <columns> these are, at bind; <kind> names the
// relation in the error ("models table").
LogicalType RequiredColumnType(const char *fn, const TableOrViewColumns &columns, const char *kind,
                               const std::string &relation, const char *column);

// Registers the named parameters of the options both searches take
// (miint::hmmer::PipelineOptions), after the function's own.
void AddPipelineParameters(TableFunction &tf);

// Sets <options> from each of AddPipelineParameters' parameters that is given;
// 'cutoff' is 'gathering', 'trusted' or 'noise'. The caller checks the options
// as its search does.
void ParsePipelineOptions(const char *fn, TableFunctionBindInput &input, miint::hmmer::PipelineOptions &options);

// A column of a search's output.
struct OutputColumn {
	const char *name;
	LogicalType type;
};

// Declares <columns>, in order, as the function's output.
void DeclareColumns(const std::vector<OutputColumn> &columns, vector<LogicalType> &return_types,
                    vector<Identifier> &names);

// The columns of the models table a search reads, each with read_hmm's type:
// hmmsearch's are the ones BuildModel reads but max_instance_length, which
// only nhmmer's reads (it sizes nhmmer's windows).
enum class ModelColumns { HMMSEARCH, NHMMER };

// Checks, at bind, that the models table has each column <which> search reads,
// with read_hmm's type.
void CheckModelsTable(const char *fn, ClientContext &context, const std::string &models, ModelColumns which);

// What a search's bind holds of its two relations.
struct SearchBindData : public TableFunctionData {
	std::string sequences;
	std::string models;
	// The sequences': read_id and sequence1 are searched; sequence2 is read only
	// to refuse a row that has one.
	SequenceTableSchema schema;
};

// Sets <data> from the function's two relation arguments, at bind: checks the
// sequences' schema, and that the models table has the columns <which> search
// reads (CheckModelsTable).
void BindRelations(const char *fn, ClientContext &context, TableFunctionBindInput &input, ModelColumns which,
                   SearchBindData &data);

// Runs <check> on a search's options at bind: a std::invalid_argument it throws
// fails the query as the function's BinderException.
void CheckOptions(const char *fn, const std::function<void()> &check);

// Throws InvalidInputException "<fn>: models table '<models>': <what>".
[[noreturn]] void ThrowModelsError(const char *fn, const std::string &models, const std::string &what);

// Every model of the models table, each row checked and built from the columns
// <which> search reads. One streamed read: only a chunk of rows is held at a
// time, besides the models. A chunk's rows are built across threads, each row's
// error kept in its place, so that the first bad row in the table's order is
// the one reported.
std::vector<miint::hmmer::Model> ReadModels(const char *fn, ClientContext &context, const std::string &models_table,
                                            ModelColumns which);

// Throws when row <row> of <batch> has a sequence2: a search takes one sequence
// per row. The stream gives a NULL sequence2 as empty.
void RefuseSequence2(const char *fn, const miint::SequenceRecordBatch &batch, idx_t row);

// Throws again, from a catch block, the exception a search of the sequence
// <read_id> threw, as the function's: a SequenceError as "sequence '<read_id>'
// <what>" and another std::runtime_error as "sequence '<read_id>': <what>",
// each an InvalidInputException; a DuckDB exception (an interrupt check's: a
// cancel or the deadline, not the sequence's) and anything else as it is.
[[noreturn]] void RethrowForSequence(const char *fn, const std::string &read_id);

// Runs <work> over [0, n), one item at a time, on DuckDB's threads (the calling
// one too), checking for an interrupt before each item; throws the first error
// once every task has stopped. Models differ in size by hundreds of times
// (Pfam's run from 7 to 2443 nodes), so items are handed out one by one rather
// than in equal ranges.
void ForEachItem(ClientContext &context, size_t n, const miint::hmmer::RangeWork &work);

// The search's <Models>, set up with <options> from every model of the models
// table (ReadModels) across DuckDB's threads (ForEachItem), or null when the
// table has no rows. A model the search refuses, as <Models>' constructor says
// with a std::invalid_argument, on this thread or another, fails the query as
// ThrowModelsError.
template <class Models, class Options>
unique_ptr<Models> SetUpModels(const char *fn, ClientContext &context, const std::string &models_table,
                               ModelColumns which, const Options &options) {
	std::vector<miint::hmmer::Model> models = ReadModels(fn, context, models_table, which);
	if (models.empty()) {
		return nullptr;
	}
	// On a ForEachItem thread, the refusal becomes the function's error there,
	// so that DuckDB keeps it as it is.
	const auto for_each = [&](size_t n, const miint::hmmer::RangeWork &work) {
		ForEachItem(context, n, [&](size_t begin, size_t end) {
			try {
				work(begin, end);
			} catch (const std::invalid_argument &e) {
				ThrowModelsError(fn, models_table, e.what());
			}
		});
	};
	try {
		return make_uniq<Models>(std::move(models), options, for_each);
	} catch (const std::invalid_argument &e) {
		ThrowModelsError(fn, models_table, e.what());
	}
}

// What a search's tasks share with its scan. The search runs as tasks on
// DuckDB's scheduler, one per thread, whatever the sink
// (docs/internals/duckdb-engine-notes.md, "A table function's async tasks").
// Each task hands its results to the scan's state when its work runs out; once
// all have, the scan finishes the search and outputs its rows.
struct SearchTasks {
	std::mutex lock;   // held by a task handing its results over
	idx_t running = 0; // tasks not finished
	ErrorData error;   // the first task's failure
	// Set at a task's failure, before DuckDB wakes the scan, which it does
	// while the other tasks may still be searching: they stop at their next
	// unit of work.
	std::atomic<bool> failed {false};
	// The scan's own; it runs on one thread.
	bool started = false;
	bool finished = false;

	// Records <e> as the search's failure if it is the first, and its task as
	// finished.
	void Fail(const std::exception &e);
};

// One of a search's tasks, whose results are a <Results>: Search() runs it, then
// HandOver() gives its results to the scan's state, under the tasks' lock. A
// failure in either is recorded as the search's (SearchTasks::Fail). DuckDB
// frees the scan's state only once every task has ended.
template <class Results>
class SearchTask : public AsyncTask {
public:
	explicit SearchTask(SearchTasks &tasks) : tasks(tasks) {
	}

	void Execute() final {
		try {
			Results results = Search();
			std::lock_guard<std::mutex> guard(tasks.lock);
			HandOver(results);
			tasks.running--;
		} catch (const std::exception &e) {
			tasks.Fail(e);
			throw;
		}
	}

protected:
	virtual Results Search() = 0;
	virtual void HandOver(Results &results) = 0;

	SearchTasks &tasks;
};

// The scan's work before its rows. On its first call, hands DuckDB one task
// per thread, each from <make_task>, and returns false: the scan returns, and
// DuckDB calls it again once the tasks have all finished, or one has failed.
// Then (or at once, where the scan can't wait and DuckDB ran the tasks there)
// throws the first task's failure, or runs <finish> on the rows every task has
// handed over, and returns true, as on every later call.
bool SearchFinished(const char *fn, ClientContext &context, TableFunctionInput &input, SearchTasks &tasks,
                    const std::function<unique_ptr<AsyncTask>()> &make_task, const std::function<void()> &finish);

// Sets row <row>'s first three columns, which every search outputs: the model's
// name and accession (NULL when it has none), and the target's read_id, of
// <read_id_type>.
void EmitModelAndTarget(DataChunk &output, idx_t row, const char *name, const char *accession,
                        const std::string &read_id, const LogicalType &read_id_type);

} // namespace hmmer_table
} // namespace duckdb
