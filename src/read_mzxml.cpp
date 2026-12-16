#include "MzXMLReader.hpp"
#include "function_reference.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/common/vector_size.hpp"
#include "duckdb/main/extension/extension_loader.hpp"
#include <read_mzxml.hpp>
#include "miint_named_parameter.hpp"

namespace duckdb {

unique_ptr<GlobalTableFunctionState> ReadMzXMLTableFunction::InitGlobal(ClientContext &context,
                                                                        TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<Data>();
	auto &fs = FileSystem::GetFileSystem(context);
	return duckdb::make_uniq<GlobalState>(data.file_paths, fs);
}

unique_ptr<LocalTableFunctionState> ReadMzXMLTableFunction::InitLocal(ExecutionContext &context,
                                                                      TableFunctionInitInput &input,
                                                                      GlobalTableFunctionState *global_state) {
	return duckdb::make_uniq<LocalState>();
}

void ReadMzXMLTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind_data = data_p.bind_data->Cast<Data>();
	ScanMassSpecFiles<miint::MzXMLReader>(
	    data_p, output,
	    [](miint::MzXMLReader &reader, idx_t n, uint64_t max_bytes) { return reader.read_spectra(n, max_bytes); },
	    [&](DataChunk &out, const miint::MzMLSpectrumBatch &batch, const std::string &filepath) {
		    PopulateSpectrumBatchOutput(out, batch, bind_data.include_filepath, filepath);
	    });
}

TableFunction ReadMzXMLTableFunction::GetFunction() {
	auto tf = TableFunction("read_mzxml", {LogicalType::ANY}, Execute, BindMassSpec<Data>, InitGlobal, InitLocal);
	AddNamedParameter(tf, "include_filepath", LogicalType::BOOLEAN);
	tf.get_partition_data = ScanBatchIndex::GetPartitionData<MassSpecLocalState>;
	return tf;
}

void ReadMzXMLTableFunction::Register(ExtensionLoader &loader) {
	::miint::reference::Register(loader, GetFunction());
}
} // namespace duckdb
