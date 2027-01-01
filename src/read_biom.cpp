#include "read_biom.hpp"
#include "function_reference.hpp"
#include "BIOMReader.hpp"
#include "remote_file_helper.hpp"
#include "table_function_common.hpp"
#include <tuple>
#include "duckdb.h"
#include "duckdb/catalog/catalog.hpp"
#include "duckdb/catalog/catalog_entry/table_catalog_entry.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/common/types.hpp"
#include "duckdb/common/vector_size.hpp"
#include "duckdb/common/vector/constant_vector.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/common/vector/string_vector.hpp"
#include "miint_named_parameter.hpp"

#include <algorithm>
#include <limits>

namespace duckdb {

namespace {

// What `read(local_path)` reads from the BIOM 2.x HDF5 table in `local_path`, named `path` in `fn`'s errors. The
// recorder holds the HDF5 mutex, and a reader's destructor closes HDF5 handles, so the reading happens inside the
// recorder's scope.
template <class Read>
auto ReadBIOMHdf5(const char *fn, const std::string &path, const std::string &local_path, Read read)
    -> decltype(read(local_path)) {
	miint::Hdf5FailureRecorder hdf5_failure;
	try {
		if (!miint::BIOMReader::IsBIOM(local_path)) {
			throw IOException("File is not a BIOM file: " + path);
		}
		return read(local_path);
	} catch (const std::bad_alloc &) {
		throw;
	} catch (const IOException &) {
		throw;
	} catch (const std::exception &e) {
		throw IOException("%s: cannot read '%s': %s", fn, path, hdf5_failure.Explain(e.what()));
	}
}

// Refuses a table with more ids on either axis than an INTEGER position can number
void CheckPositionsFitInteger(const char *fn, const std::string &path, size_t n_samples, size_t n_features) {
	constexpr auto max_ids = static_cast<size_t>(std::numeric_limits<int32_t>::max());
	if (std::max(n_samples, n_features) > max_ids) {
		throw InvalidInputException("%s: '%s' has more than %d sample or feature ids, past the INTEGER positions "
		                            "that number them",
		                            fn, path, std::numeric_limits<int32_t>::max());
	}
}

} // namespace

miint::BIOMTable ReadBIOMTableFunction::ReadBIOMFile(const std::string &path, const std::string &local_path,
                                                     bool include_index) {
	auto table = ReadBIOMHdf5("read_biom", path, local_path,
	                          [](const std::string &file) { return miint::BIOMReader(file).read(); });
	if (include_index) {
		CheckPositionsFitInteger("read_biom", path, table.SampleIDs().size(), table.FeatureIDs().size());
	}
	return table;
}

unique_ptr<FunctionData> ReadBIOMTableFunction::Bind(ClientContext &context, TableFunctionBindInput &input,
                                                     vector<LogicalType> &return_types, vector<Identifier> &names) {
	FileSystem &fs = FileSystem::GetFileSystem(context);

	// A VARCHAR path or glob, or a VARCHAR[] of literal paths. HDF5 cannot read a pipe, so stdin is refused, and a
	// local file must exist; what is in it is checked when it is read (LocalState::GetNextFile)
	auto biom_paths = ExpandFilePathsNoStdin(fs, context, input.inputs[0], "read_biom");

	bool include_filepath = ParseIncludeFilepathParameter(input.named_parameters);
	bool include_index = false;
	for (const auto &kv : input.named_parameters) {
		if (StringUtil::Lower(kv.first.GetIdentifierName()) == "include_index") {
			if (kv.second.IsNull()) {
				throw BinderException("read_biom: include_index cannot be NULL");
			}
			include_index = kv.second.GetValue<bool>();
		}
	}

	auto data = duckdb::make_uniq<Data>(biom_paths, include_filepath, include_index);

	for (auto &name : data->names) {
		names.emplace_back(name);
	}
	for (auto &type : data->types) {
		return_types.emplace_back(type);
	}
	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> ReadBIOMTableFunction::InitGlobal(ClientContext &context,
                                                                       TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<Data>();
	auto &fs = FileSystem::GetFileSystem(context);

	// Resolve remote paths to local temp files
	auto resolved = miint::RemoteFileHelper::ResolveAllToLocal(fs, context, data.biom_paths);

	auto gstate = duckdb::make_uniq<GlobalState>(data.biom_paths, std::move(resolved));
	gstate->include_index = data.include_index;
	for (const auto &index : input.column_indexes) {
		gstate->column_ids.push_back(index.GetPrimaryIndex());
	}
	return std::move(gstate);
}

unique_ptr<LocalTableFunctionState> ReadBIOMTableFunction::InitLocal(ExecutionContext &context,
                                                                     TableFunctionInitInput &input,
                                                                     GlobalTableFunctionState *global_state) {
	auto local_state = make_uniq<LocalState>();
	auto &gstate = global_state->Cast<GlobalState>();

	// Each thread grabs its first file
	local_state->GetNextFile(gstate);

	return local_state;
}

void ReadBIOMTableFunction::SetResultVector(Vector &result_vector, const miint::BIOMTableField &field,
                                            const miint::BIOMTable &record, size_t current_row, size_t n_rows) {
	switch (field) {
	case miint::BIOMTableField::SAMPLE_ID:
	case miint::BIOMTableField::FEATURE_ID:
		SetResultVectorString(result_vector, field, record, current_row, n_rows);
		break;
	case miint::BIOMTableField::VALUE:
		SetResultVectorDouble(result_vector, field, record, current_row, n_rows);
		break;
	default:
		throw NotImplementedException("field not supported");
	}
}

void ReadBIOMTableFunction::SetResultVectorString(Vector &result_vector, const miint::BIOMTableField &field,
                                                  const miint::BIOMTable &record, size_t current_row, size_t n_rows) {
	auto result_data = FlatVector::GetDataMutable<string_t>(result_vector);

	const auto &indices =
	    (field == miint::BIOMTableField::SAMPLE_ID) ? record.COOSampleIndices() : record.COOFeatureIndices();
	const auto &ordered_ids = (field == miint::BIOMTableField::SAMPLE_ID) ? record.SampleIDs() : record.FeatureIDs();

	for (size_t i = 0; i < n_rows; i++) {
		auto index = indices[current_row + i];
		result_data[i] = StringVector::AddString(result_vector, ordered_ids[index]);
	}
}

void ReadBIOMTableFunction::SetResultVectorDouble(Vector &result_vector, const miint::BIOMTableField &field,
                                                  const miint::BIOMTable &record, size_t current_row, size_t n_rows) {
	auto result_data = FlatVector::GetDataMutable<double>(result_vector);
	auto &data = record.COOValues();

	for (size_t i = 0; i < n_rows; i++) {
		result_data[i] = data[current_row + i];
	}
}

void ReadBIOMTableFunction::SetResultVectorIndex(Vector &result_vector, const std::vector<size_t> &indices,
                                                 size_t current_row, size_t n_rows) {
	auto result_data = FlatVector::GetDataMutable<int32_t>(result_vector);
	for (size_t i = 0; i < n_rows; i++) {
		result_data[i] = static_cast<int32_t>(indices[current_row + i]);
	}
}

void ReadBIOMTableFunction::SetResultVectorFilepath(Vector &result_vector, const std::string &filepath,
                                                    size_t num_records) {
	result_vector.SetVectorType(VectorType::CONSTANT_VECTOR);
	auto result_data = ConstantVector::GetData<string_t>(result_vector);
	*result_data = StringVector::AddString(result_vector, filepath);
}

void ReadBIOMTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind_data = data_p.bind_data->Cast<Data>();
	auto &global_state = data_p.global_state->Cast<GlobalState>();
	auto &local_state = data_p.local_state->Cast<LocalState>();

	// Check if we need to load the next file
	while (local_state.current_row >= local_state.total_rows) {
		// Current file is exhausted, try to get next file
		bool got_file = local_state.GetNextFile(global_state);
		if (!got_file) {
			// No more files to process
			output.SetChildCardinality(0);
			return;
		}
		// GetNextFile resets current_row to 0 and loads new table
	}

	// Calculate how many rows we can emit in this chunk
	size_t n_rows =
	    std::min(local_state.current_row + STANDARD_VECTOR_SIZE, local_state.total_rows) - local_state.current_row;

	// Bound columns: the fields, then sample_index and feature_index, then filepath. Only the columns the query
	// reads are filled (count(*) asks for the first, as there are no virtual columns).
	const idx_t n_fields = bind_data.fields.size();
	const idx_t index_end = n_fields + (bind_data.include_index ? 2 : 0);
	const auto &table = local_state.table;
	for (idx_t c = 0; c < global_state.column_ids.size(); c++) {
		const idx_t id = global_state.column_ids[c];
		auto &result_vector = output.data[c];
		if (id < n_fields) {
			SetResultVector(result_vector, bind_data.fields[id], table, local_state.current_row, n_rows);
		} else if (id < index_end) {
			// include_index: the cell's position in its file's sample or feature id list
			const auto &indices = id == n_fields ? table.COOSampleIndices() : table.COOFeatureIndices();
			SetResultVectorIndex(result_vector, indices, local_state.current_row, n_rows);
		} else {
			D_ASSERT(bind_data.include_filepath && id == index_end);
			SetResultVectorFilepath(result_vector, local_state.path, n_rows);
		}
	}

	output.SetChildCardinality(n_rows);
	local_state.current_row += n_rows;
}

TableFunction ReadBIOMTableFunction::GetFunction() {
	auto tf = TableFunction("read_biom", {LogicalType::ANY}, Execute, Bind, InitGlobal);
	tf.projection_pushdown = true;
	AddNamedParameter(tf, "include_filepath", LogicalType::BOOLEAN);
	AddNamedParameter(tf, "include_index", LogicalType::BOOLEAN);
	tf.init_local = InitLocal;
	return tf;
}

namespace {

// read_biom_ids(path): every id of one BIOM table in its file's order, both axes, empty ones included --
// what read_biom's include_index positions refer to
struct BIOMIdsData : public TableFunctionData {
	std::string path;
};

struct BIOMIdsState : public GlobalTableFunctionState {
	std::vector<std::string> sample_ids;
	std::vector<std::string> feature_ids;
	size_t cursor = 0; // over samples, then features
};

unique_ptr<FunctionData> BIOMIdsBind(ClientContext &context, TableFunctionBindInput &input,
                                     vector<LogicalType> &return_types, vector<Identifier> &names) {
	auto &fs = FileSystem::GetFileSystem(context);
	// expanded and checked as read_biom's path is (NULL refused; a file: URI, a leading ~, a glob; not stdin; a
	// local file that exists), which must name one table
	const auto paths = ExpandFilePathsNoStdin(fs, context, input.inputs[0], "read_biom_ids");
	const auto pattern = input.inputs[0].ToString();
	if (paths.size() != 1) {
		throw InvalidInputException("read_biom_ids: '%s' matches %llu files; it lists the ids of one table", pattern,
		                            static_cast<uint64_t>(paths.size()));
	}
	auto data = make_uniq<BIOMIdsData>();
	data->path = paths[0];
	names.emplace_back("axis");
	return_types.emplace_back(LogicalType::VARCHAR);
	names.emplace_back("position");
	return_types.emplace_back(LogicalType::INTEGER);
	names.emplace_back("id");
	return_types.emplace_back(LogicalType::VARCHAR);
	return std::move(data);
}

unique_ptr<GlobalTableFunctionState> BIOMIdsInit(ClientContext &context, TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<BIOMIdsData>();
	auto &fs = FileSystem::GetFileSystem(context);
	auto resolved = miint::RemoteFileHelper::ResolveAllToLocal(fs, context, {data.path});
	auto state = make_uniq<BIOMIdsState>();
	// the id datasets alone, not the matrix
	std::tie(state->sample_ids, state->feature_ids) =
	    ReadBIOMHdf5("read_biom_ids", data.path, resolved.Files()[0].local_path,
	                 [](const std::string &file) { return miint::BIOMReader(file).ReadIds(); });
	CheckPositionsFitInteger("read_biom_ids", data.path, state->sample_ids.size(), state->feature_ids.size());
	return std::move(state);
}

void BIOMIdsExecute(ClientContext &, TableFunctionInput &input, DataChunk &output) {
	auto &state = input.global_state->Cast<BIOMIdsState>();
	const size_t n_samples = state.sample_ids.size();
	const size_t total = n_samples + state.feature_ids.size();
	const size_t n = std::min<size_t>(STANDARD_VECTOR_SIZE, total - state.cursor);
	auto axis = FlatVector::GetDataMutable<string_t>(output.data[0]);
	auto position = FlatVector::GetDataMutable<int32_t>(output.data[1]);
	auto id = FlatVector::GetDataMutable<string_t>(output.data[2]);
	for (size_t i = 0; i < n; ++i) {
		const size_t k = state.cursor + i;
		const bool sample = k < n_samples;
		axis[i] = string_t(sample ? "sample" : "observation");
		position[i] = static_cast<int32_t>(sample ? k : k - n_samples);
		id[i] =
		    StringVector::AddString(output.data[2], sample ? state.sample_ids[k] : state.feature_ids[k - n_samples]);
	}
	state.cursor += n;
	output.SetChildCardinality(n);
}

} // namespace

void ReadBIOMTableFunction::Register(ExtensionLoader &loader) {
	::miint::reference::Register(loader, GetFunction());
	::miint::reference::Register(
	    loader, TableFunction("read_biom_ids", {LogicalType::VARCHAR}, BIOMIdsExecute, BIOMIdsBind, BIOMIdsInit));
}
}; // namespace duckdb
