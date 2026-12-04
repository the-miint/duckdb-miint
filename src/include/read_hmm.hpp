#pragma once

#include "line_file_scan.hpp"
#include "duckdb/main/extension/extension_loader.hpp"

#include <cstdint>
#include <string>

namespace duckdb {

// read_hmm(path): one row per profile HMM in a HMMER text file (HMMER3/a to HMMER3/f, or
// HMMER2.0): the whole model, its header, E-value statistics, probabilities and per-node
// lines, as typed columns.
class ReadHmmTableFunction {
public:
	struct LocalState : public LineScanLocalState {
		// The current file's model being read: its lines so far, each ending in '\n', from its
		// first line that is neither blank nor a comment. Empty between models.
		std::string record;
		// The file line `record` starts at.
		uint64_t record_start = 1;
		// The models of the current file read so far.
		uint64_t models_read = 0;
	};

	static unique_ptr<FunctionData> Bind(ClientContext &context, TableFunctionBindInput &input,
	                                     vector<LogicalType> &return_types, vector<Identifier> &names);
	static unique_ptr<LocalTableFunctionState> InitLocal(ExecutionContext &context, TableFunctionInitInput &input,
	                                                     GlobalTableFunctionState *global_state);
	static void Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output);

	// The type of read_hmm's column <name>. Throws InternalException if it has none.
	static LogicalType ColumnType(const std::string &name);

	static void Register(ExtensionLoader &loader);
};

} // namespace duckdb
