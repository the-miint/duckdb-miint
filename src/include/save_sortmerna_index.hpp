#pragma once
#include "SortMeRNAAligner.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/main/extension/extension_loader.hpp"
#include <string>
#include <vector>

namespace duckdb {

// save_sortmerna_index(ref_path, index_dir [, seed_win_len]): copy one FASTA
// file into an empty directory and build its SortMeRNA index there, for the
// `index` parameter of align_sortmerna / align_sortmerna_rrna.
class SaveSortMeRNAIndexTableFunction {
public:
	struct Data : public TableFunctionData {
		std::string ref_path;
		std::string index_dir;
		miint::SortMeRNAConfig config;
	};

	struct GlobalState : public GlobalTableFunctionState {
		std::vector<std::string> files;
		bool done = false;

		idx_t MaxThreads() const override {
			return 1;
		}
	};

	static unique_ptr<FunctionData> Bind(ClientContext &context, TableFunctionBindInput &input,
	                                     vector<LogicalType> &return_types, vector<Identifier> &names);
	static unique_ptr<GlobalTableFunctionState> InitGlobal(ClientContext &context, TableFunctionInitInput &input);
	static void Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output);
	static void Register(ExtensionLoader &loader);
};

} // namespace duckdb
