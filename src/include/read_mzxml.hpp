#pragma once
#include "MzXMLReader.hpp"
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
class ReadMzXMLTableFunction {
public:
	struct Data : public TableFunctionData {
		std::vector<std::string> file_paths;
		bool include_filepath;

		std::vector<std::string> names;
		std::vector<LogicalType> types;

		Data(const std::vector<std::string> &paths, bool include_fp)
		    : file_paths(paths), include_filepath(include_fp), names({"spectrum_index",
		                                                              "spectrum_id",
		                                                              "scan_number",
		                                                              "ms_level",
		                                                              "retention_time",
		                                                              "spectrum_type",
		                                                              "polarity",
		                                                              "base_peak_mz",
		                                                              "base_peak_intensity",
		                                                              "total_ion_current",
		                                                              "lowest_mz",
		                                                              "highest_mz",
		                                                              "default_array_length",
		                                                              "precursor_mz",
		                                                              "precursor_charge",
		                                                              "precursor_intensity",
		                                                              "isolation_window_target",
		                                                              "isolation_window_lower",
		                                                              "isolation_window_upper",
		                                                              "activation_method",
		                                                              "collision_energy",
		                                                              "mz_array",
		                                                              "intensity_array",
		                                                              "filter_string",
		                                                              "scan_window_lower",
		                                                              "scan_window_upper",
		                                                              "ms1_scan_index"}),
		      types({LogicalType::INTEGER,
		             LogicalType::VARCHAR,
		             LogicalType::INTEGER,
		             LogicalType::INTEGER,
		             LogicalType::DOUBLE,
		             LogicalType::VARCHAR,
		             LogicalType::VARCHAR,
		             LogicalType::DOUBLE,
		             LogicalType::DOUBLE,
		             LogicalType::DOUBLE,
		             LogicalType::DOUBLE,
		             LogicalType::DOUBLE,
		             LogicalType::INTEGER,
		             LogicalType::DOUBLE,
		             LogicalType::INTEGER,
		             LogicalType::DOUBLE,
		             LogicalType::DOUBLE,
		             LogicalType::DOUBLE,
		             LogicalType::DOUBLE,
		             LogicalType::VARCHAR,
		             LogicalType::DOUBLE,
		             LogicalType::LIST(LogicalType::DOUBLE),
		             LogicalType::LIST(LogicalType::DOUBLE),
		             LogicalType::VARCHAR,
		             LogicalType::DOUBLE,
		             LogicalType::DOUBLE,
		             LogicalType::INTEGER}) {
			if (include_filepath) {
				names.emplace_back("filepath");
				types.emplace_back(LogicalType::VARCHAR);
			}
		};
	};

	using GlobalState = MassSpecGlobalState<miint::MzXMLReader>;
	using LocalState = MassSpecLocalState;

	static unique_ptr<GlobalTableFunctionState> InitGlobal(ClientContext &context, TableFunctionInitInput &input);

	static unique_ptr<LocalTableFunctionState> InitLocal(ExecutionContext &context, TableFunctionInitInput &input,
	                                                     GlobalTableFunctionState *global_state);

	static void Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output);

	static TableFunction GetFunction();
	static void Register(ExtensionLoader &loader);
};
} // namespace duckdb
