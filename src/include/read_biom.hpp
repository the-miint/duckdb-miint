#pragma once
#include "BIOMReader.hpp"
#include "remote_file_helper.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/typedefs.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/common/vector_size.hpp"
#include "duckdb/function/function.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/main/extension/extension_loader.hpp"

namespace duckdb {
class ReadBIOMTableFunction {
public:
	struct Data : public TableFunctionData {
		std::vector<std::string> biom_paths;
		bool include_filepath;
		bool include_index;

		std::vector<std::string> names;
		std::vector<LogicalType> types;
		std::vector<miint::BIOMTableField> fields;

		Data(const std::vector<std::string> &paths, bool include_fp, bool include_idx)
		    : biom_paths(paths), include_filepath(include_fp), include_index(include_idx),
		      names({"sample_id", "feature_id", "value"}), types({LogicalType::VARCHAR,  // sample_id
		                                                          LogicalType::VARCHAR,  // feature_id
		                                                          LogicalType::DOUBLE}), // value
		      fields(
		          {miint::BIOMTableField::SAMPLE_ID, miint::BIOMTableField::FEATURE_ID, miint::BIOMTableField::VALUE}) {
			if (include_index) {
				names.emplace_back("sample_index");
				types.emplace_back(LogicalType::INTEGER);
				names.emplace_back("feature_index");
				types.emplace_back(LogicalType::INTEGER);
			}
			if (include_filepath) {
				names.emplace_back("filepath");
				types.emplace_back(LogicalType::VARCHAR);
			}
		}
	};

	struct GlobalState : public GlobalTableFunctionState {
		mutex lock; // Guards current_file_idx for the work-claim cursor
		// HDF5 calls take miint::g_hdf5_mutex, not this lock: it must serialize every instance in the process.
		std::vector<std::string> filepaths;    // Original paths (for include_filepath)
		std::vector<std::string> local_paths;  // Resolved local paths (for BIOMReader)
		miint::ResolvedFileSet resolved_files; // RAII cleanup for temp files
		size_t current_file_idx;
		std::vector<idx_t> column_ids; // the bound column each output column holds (projection pushdown)
		bool include_index = false;

		idx_t MaxThreads() const override {
			// Use conservative fixed-thread approach with 4 threads
			// Each thread processes complete files sequentially from shared queue
			// Bounded parallelism prevents excessive memory usage
			return 4;
		}

		GlobalState(const std::vector<std::string> &original_paths, miint::ResolvedFileSet resolved)
		    : filepaths(original_paths), resolved_files(std::move(resolved)), current_file_idx(0) {
			for (const auto &rf : resolved_files.Files()) {
				local_paths.push_back(rf.local_path);
			}
		}
	};

	//! The table in a BIOM 2.x HDF5 file. `path` is the name the user gave (for errors); `local_path` the file
	//! read. With `include_index`, a table with more ids on an axis than its INTEGER positions can number is
	//! refused.
	static miint::BIOMTable ReadBIOMFile(const std::string &path, const std::string &local_path, bool include_index);

	struct LocalState : public LocalTableFunctionState {
		std::string path; // Original path (for include_filepath display)
		miint::BIOMTable table;
		size_t current_row = 0;
		size_t total_rows = 0;
		bool done = false;

		bool GetNextFile(GlobalState &global_state) {
			std::string local_path;
			{
				std::lock_guard<std::mutex> guard(global_state.lock);

				if (global_state.current_file_idx >= global_state.filepaths.size()) {
					done = true;
					return false;
				}

				path = global_state.filepaths[global_state.current_file_idx];
				local_path = global_state.local_paths[global_state.current_file_idx];
				global_state.current_file_idx++;
			}

			table = ReadBIOMFile(path, local_path, global_state.include_index);

			total_rows = table.nnz();
			current_row = 0;

			return true;
		}
	};

	static unique_ptr<FunctionData> Bind(ClientContext &context, TableFunctionBindInput &input,
	                                     vector<LogicalType> &return_types, vector<Identifier> &names);

	static unique_ptr<GlobalTableFunctionState> InitGlobal(ClientContext &context, TableFunctionInitInput &input);
	static unique_ptr<LocalTableFunctionState> InitLocal(ExecutionContext &context, TableFunctionInitInput &input,
	                                                     GlobalTableFunctionState *global_state);

	static void Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output);

	static void SetResultVector(Vector &result_vector, const miint::BIOMTableField &field,
	                            const miint::BIOMTable &record, size_t current_row, size_t n_rows);
	static void SetResultVectorString(Vector &result_vector, const miint::BIOMTableField &field,
	                                  const miint::BIOMTable &record, size_t current_row, size_t n_rows);
	static void SetResultVectorDouble(Vector &result_vector, const miint::BIOMTableField &field,
	                                  const miint::BIOMTable &record, size_t current_row, size_t n_rows);
	static void SetResultVectorFilepath(Vector &result_vector, const std::string &filepath, size_t num_records);

	static void SetResultVectorIndex(Vector &result_vector, const std::vector<size_t> &indices, size_t current_row,
	                                 size_t n_rows);

	static TableFunction GetFunction();
	static void Register(ExtensionLoader &loader);
};
}; // namespace duckdb
