#include "MzMLReader.hpp"
#include "function_reference.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/common/vector_size.hpp"
#include "duckdb/main/extension/extension_loader.hpp"
#include <read_mzml_chromatograms.hpp>
#include "miint_named_parameter.hpp"

namespace duckdb {

unique_ptr<GlobalTableFunctionState> ReadMzMLChromatogramsTableFunction::InitGlobal(ClientContext &context,
                                                                                    TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<Data>();
	auto &fs = FileSystem::GetFileSystem(context);
	return duckdb::make_uniq<GlobalState>(data.file_paths, fs);
}

unique_ptr<LocalTableFunctionState>
ReadMzMLChromatogramsTableFunction::InitLocal(ExecutionContext &context, TableFunctionInitInput &input,
                                              GlobalTableFunctionState *global_state) {
	return duckdb::make_uniq<LocalState>();
}

static void PopulateChromatogramBatchOutput(DataChunk &output, const miint::MzMLChromatogramBatch &batch,
                                            bool include_filepath, const std::string &filepath) {
	size_t col = 0;

	// chromatogram_index (INTEGER, NOT NULL)
	SetResultVectorInt32(output.data[col++], batch.chromatogram_index);

	// chromatogram_id (VARCHAR, NOT NULL)
	SetResultVectorString(output.data[col++], batch.chromatogram_id);

	// chromatogram_type (VARCHAR, nullable — empty string maps to NULL)
	SetResultVectorStringNullable(output.data[col++], batch.chromatogram_type);

	// precursor_mz (DOUBLE, nullable)
	SetResultVectorDoubleNullable(output.data[col++], batch.precursor_mz, batch.precursor_mz_valid);

	// product_mz (DOUBLE, nullable)
	SetResultVectorDoubleNullable(output.data[col++], batch.product_mz, batch.product_mz_valid);

	// time_array (LIST(DOUBLE))
	SetResultVectorListDouble(output.data[col++], batch.time_array);

	// intensity_array (LIST(DOUBLE))
	SetResultVectorListDouble(output.data[col++], batch.intensity_array);

	if (include_filepath) {
		SetResultVectorFilepath(output.data[col++], filepath);
	}

	output.SetChildCardinality(batch.size());
}

void ReadMzMLChromatogramsTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p,
                                                 DataChunk &output) {
	auto &bind_data = data_p.bind_data->Cast<Data>();
	ScanMassSpecFiles<miint::MzMLReader>(
	    data_p, output,
	    [](miint::MzMLReader &reader, idx_t n, uint64_t max_bytes) { return reader.read_chromatograms(n, max_bytes); },
	    [&](DataChunk &out, const miint::MzMLChromatogramBatch &batch, const std::string &filepath) {
		    PopulateChromatogramBatchOutput(out, batch, bind_data.include_filepath, filepath);
	    });
}

TableFunction ReadMzMLChromatogramsTableFunction::GetFunction() {
	auto tf = TableFunction("read_mzml_chromatograms", {LogicalType::ANY}, Execute, BindMassSpec<Data>, InitGlobal,
	                        InitLocal);
	AddNamedParameter(tf, "include_filepath", LogicalType::BOOLEAN);
	tf.get_partition_data = ScanBatchIndex::GetPartitionData<MassSpecLocalState>;
	return tf;
}

void ReadMzMLChromatogramsTableFunction::Register(ExtensionLoader &loader) {
	::miint::reference::Register(loader, GetFunction());
}
} // namespace duckdb
