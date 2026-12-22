#include "save_sortmerna_index.hpp"
#include "duckdb/common/exception.hpp"
#include "miint_named_parameter.hpp"

#include <algorithm>
#include <filesystem>

namespace duckdb {

unique_ptr<FunctionData> SaveSortMeRNAIndexTableFunction::Bind(ClientContext &context, TableFunctionBindInput &input,
                                                               vector<LogicalType> &return_types,
                                                               vector<Identifier> &names) {
	auto data = make_uniq<Data>();
	if (input.inputs[0].IsNull() || input.inputs[1].IsNull()) {
		throw BinderException("save_sortmerna_index: ref_path and index_dir must not be NULL");
	}
	data->ref_path = input.inputs[0].ToString();
	data->index_dir = input.inputs[1].ToString();
	if (data->ref_path.empty() || data->index_dir.empty()) {
		throw BinderException("save_sortmerna_index: ref_path and index_dir must not be empty");
	}
	auto win = input.named_parameters.find("seed_win_len");
	if (win != input.named_parameters.end() && !win->second.IsNull()) {
		data->config.seed_win_len = win->second.GetValue<uint32_t>();
	}

	names.emplace_back("success");
	return_types.emplace_back(LogicalType::BOOLEAN);
	names.emplace_back("index_path");
	return_types.emplace_back(LogicalType::VARCHAR);
	names.emplace_back("files");
	return_types.emplace_back(LogicalType::LIST(LogicalType::VARCHAR));
	return data;
}

unique_ptr<GlobalTableFunctionState> SaveSortMeRNAIndexTableFunction::InitGlobal(ClientContext &context,
                                                                                 TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<Data>();
	auto gstate = make_uniq<GlobalState>();
	try {
		miint::SortMeRNAAligner::build_index(data.config, data.ref_path, data.index_dir);
	} catch (const std::exception &e) {
		throw IOException("save_sortmerna_index: failed to build the index of '%s' in '%s': %s", data.ref_path,
		                  data.index_dir, e.what());
	}
	// The directory was empty: it holds the index files, then the reference.
	const auto ref = miint::SortMeRNAAligner::index_reference(data.index_dir);
	for (const auto &entry : std::filesystem::directory_iterator(data.index_dir)) {
		if (entry.path().generic_string() != ref) {
			gstate->files.push_back(entry.path().generic_string());
		}
	}
	std::sort(gstate->files.begin(), gstate->files.end());
	gstate->files.push_back(ref);
	return gstate;
}

void SaveSortMeRNAIndexTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &data = data_p.bind_data->Cast<Data>();
	auto &gstate = data_p.global_state->Cast<GlobalState>();
	if (gstate.done) {
		output.SetChildCardinality(0);
		return;
	}
	vector<Value> files;
	for (const auto &f : gstate.files) {
		files.emplace_back(f);
	}
	output.data[0].SetValue(0, Value::BOOLEAN(true));
	output.data[1].SetValue(0, Value(data.index_dir)); // what align_sortmerna's index takes
	output.data[2].SetValue(0, Value::LIST(LogicalType::VARCHAR, std::move(files)));
	output.SetChildCardinality(1);
	gstate.done = true;
}

void SaveSortMeRNAIndexTableFunction::Register(ExtensionLoader &loader) {
	TableFunction tf("save_sortmerna_index", {LogicalType::VARCHAR, LogicalType::VARCHAR}, Execute, Bind, InitGlobal);
	AddNamedParameter(tf, "seed_win_len", LogicalType::UINTEGER);
	loader.RegisterFunction(tf);
}

} // namespace duckdb
