#pragma once

#include "HmmerModel.hpp"
#include "HmmerSearch.hpp"
#include "SequenceRecord.hpp"
#include "duckdb/common/error_data.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/parallel/async_result.hpp"

#include <atomic>
#include <exception>
#include <functional>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

// What the HMMER search table functions share: the relation and parameter
// checks, the parameters both take, the output's declaration, the models
// table, setup across DuckDB's threads, a sequence's errors, and the search's
// async tasks. <fn>,
// where a function takes it, is the table function's name, which starts each
// error message.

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
	bool started = false; // the scan's own; it runs on one thread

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

// On the scan's first call, hands DuckDB one task per thread, each from
// <make_task>, and returns true: the scan returns, and DuckDB calls it again
// once the tasks have all finished, or one has failed. Returns false on every
// later call, and on the first when the scan can't wait and DuckDB ran the
// tasks there; CheckSearched then says how they ended.
bool StartSearchTasks(ClientContext &context, TableFunctionInput &input, SearchTasks &tasks,
                      const std::function<unique_ptr<AsyncTask>()> &make_task);

// Throws the first task's failure. Otherwise every task has handed its results
// over.
void CheckSearched(const char *fn, SearchTasks &tasks);

} // namespace hmmer_table
} // namespace duckdb
