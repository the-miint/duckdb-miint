#pragma once
#include "MzMLReader.hpp"
#include "mass_spec_scan.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/typedefs.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/function/function.hpp"
#include "duckdb/function/table_function.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/main/extension/extension_loader.hpp"
#include <vector>

namespace duckdb {
class ReadMzMLChromatogramsTableFunction {
public:
	struct Data : public TableFunctionData {
		std::vector<std::string> file_paths;
		bool include_filepath;

		std::vector<std::string> names;
		std::vector<LogicalType> types;

		Data(const std::vector<std::string> &paths, bool include_fp)
		    : file_paths(paths), include_filepath(include_fp),
		      names({"chromatogram_index", "chromatogram_id", "chromatogram_type", "precursor_mz", "product_mz",
		             "time_array", "intensity_array"}),
		      types({LogicalType::INTEGER, LogicalType::VARCHAR, LogicalType::VARCHAR, LogicalType::DOUBLE,
		             LogicalType::DOUBLE, LogicalType::LIST(LogicalType::DOUBLE),
		             LogicalType::LIST(LogicalType::DOUBLE)}) {
			if (include_filepath) {
				names.emplace_back("filepath");
				types.emplace_back(LogicalType::VARCHAR);
			}
		};
	};

	using GlobalState = MassSpecGlobalState<miint::MzMLReader>;
	using LocalState = MassSpecLocalState;

	static unique_ptr<GlobalTableFunctionState> InitGlobal(ClientContext &context, TableFunctionInitInput &input);

	static unique_ptr<LocalTableFunctionState> InitLocal(ExecutionContext &context, TableFunctionInitInput &input,
	                                                     GlobalTableFunctionState *global_state);

	static void Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output);

	static TableFunction GetFunction();
	static void Register(ExtensionLoader &loader);
};
} // namespace duckdb
