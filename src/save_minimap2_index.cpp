#include "save_minimap2_index.hpp"
#include "remote_file_helper.hpp"
#include "catalog_utils.hpp"
#include "sequence_table_reader.hpp"
#include "duckdb/common/error_data.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/main/extension/extension_loader.hpp"
#include "miint_named_parameter.hpp"

namespace duckdb {

unique_ptr<FunctionData> SaveMinimap2IndexTableFunction::Bind(ClientContext &context, TableFunctionBindInput &input,
                                                              vector<LogicalType> &return_types,
                                                              vector<Identifier> &names) {
	auto data = make_uniq<Data>();

	// Required positional parameters: subject_table, output_path
	if (input.inputs.size() < 2) {
		throw BinderException("save_minimap2_index requires subject_table and output_path parameters");
	}

	data->subject_table = input.inputs[0].ToString();
	RejectCTERelationName(input, data->subject_table);
	data->output_path = input.inputs[1].ToString();

	// Validate subject table exists and has correct schema; capture for the
	// reader (subject id_type drives VARCHAR/BIGINT dispatch).
	auto subject_schema = ValidateSequenceTableSchema(context, data->subject_table, /*allow_bigint=*/true);

	// Parse optional named parameters (same as align_minimap2)
	auto preset_param = input.named_parameters.find("preset");
	if (preset_param != input.named_parameters.end() && !preset_param->second.IsNull()) {
		data->config.preset = preset_param->second.ToString();
	}

	auto k_param = input.named_parameters.find("k");
	if (k_param != input.named_parameters.end() && !k_param->second.IsNull()) {
		data->config.k = k_param->second.GetValue<int32_t>();
	}

	auto w_param = input.named_parameters.find("w");
	if (w_param != input.named_parameters.end() && !w_param->second.IsNull()) {
		data->config.w = w_param->second.GetValue<int32_t>();
	}

	// Load subjects at bind time
	data->subjects = ReadSubjectTable(context, data->subject_table, subject_schema);

	if (data->subjects.empty()) {
		throw BinderException("Subject table '%s' is empty. Cannot save index for empty subject set.",
		                      data->subject_table);
	}

	// Set output schema
	for (const auto &name : data->names) {
		names.emplace_back(name);
	}
	for (const auto &type : data->types) {
		return_types.emplace_back(type);
	}

	return data;
}

unique_ptr<GlobalTableFunctionState> SaveMinimap2IndexTableFunction::InitGlobal(ClientContext &context,
                                                                                TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<Data>();
	auto gstate = make_uniq<GlobalState>();

	// Create aligner with config
	auto aligner = std::make_unique<miint::Minimap2Aligner>(data.config);

	// Build index from subjects
	try {
		aligner->build_index(data.subjects);
	} catch (const std::exception &e) {
		throw IOException("Failed to build minimap2 index: %s", e.what());
	}

	// Save index to file
	try {
		miint::LocalOutput output(FileSystem::GetFileSystem(context), context, data.output_path);
		aligner->save_index(output.Path());
		output.Commit();
	} catch (const std::exception &e) {
		throw IOException("Failed to save minimap2 index to '%s': %s", data.output_path, ErrorData(e).RawMessage());
	}

	return gstate;
}

unique_ptr<LocalTableFunctionState> SaveMinimap2IndexTableFunction::InitLocal(ExecutionContext &context,
                                                                              TableFunctionInitInput &input,
                                                                              GlobalTableFunctionState *global_state) {
	return make_uniq<LocalState>();
}

void SaveMinimap2IndexTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind_data = data_p.bind_data->Cast<Data>();
	auto &global_state = data_p.global_state->Cast<GlobalState>();

	// Return single row with success information
	if (global_state.done) {
		output.SetChildCardinality(0);
		return;
	}

	// Set output values
	output.data[0].SetValue(0, Value::BOOLEAN(true));                                           // success
	output.data[1].SetValue(0, Value(bind_data.output_path));                                   // index_path
	output.data[2].SetValue(0, Value::BIGINT(static_cast<int64_t>(bind_data.subjects.size()))); // num_subjects

	output.SetChildCardinality(1);
	global_state.done = true;
}

TableFunction SaveMinimap2IndexTableFunction::GetFunction() {
	auto tf = TableFunction("save_minimap2_index", {LogicalType::VARCHAR, LogicalType::VARCHAR}, Execute, Bind,
	                        InitGlobal, InitLocal);

	// Named parameters (same options as align_minimap2 for index building)
	AddNamedParameter(tf, "preset", LogicalType::VARCHAR);
	AddNamedParameter(tf, "k", LogicalType::INTEGER);
	AddNamedParameter(tf, "w", LogicalType::INTEGER);

	return tf;
}

void SaveMinimap2IndexTableFunction::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(GetFunction());
}

} // namespace duckdb
