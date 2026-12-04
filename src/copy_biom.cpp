#include "copy_biom.hpp"
#include "copy_format_common.hpp"
#include "BIOMReader.hpp"
#include "BIOMTable.hpp"
#include "id_column_utils.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/file_system.hpp"
#include "duckdb/common/vector_operations/generic_executor.hpp"
#include "duckdb/execution/operator/persistent/physical_copy_to_file.hpp"
#include "duckdb/function/copy_function.hpp"
#include "H5Cpp.h"
#include <chrono>
#include <iomanip>
#include <sstream>
#include <limits>
#include <vector>

namespace duckdb {

//===--------------------------------------------------------------------===//
// Bind Data
//===--------------------------------------------------------------------===//
struct BiomCopyBindData : public FunctionData {
	string file_path;
	string id = "No Table ID";
	string generated_by = "miint";
	bool use_compression = true; // Default to gzip compression
	vector<string> names;
	idx_t feature_id_idx = DConstants::INVALID_INDEX;
	idx_t sample_id_idx = DConstants::INVALID_INDEX;
	idx_t value_idx = DConstants::INVALID_INDEX;
	LogicalType feature_id_type;
	LogicalType sample_id_type;

	unique_ptr<FunctionData> Copy() const override {
		auto result = make_uniq<BiomCopyBindData>();
		result->file_path = file_path;
		result->id = id;
		result->generated_by = generated_by;
		result->use_compression = use_compression;
		result->names = names;
		result->feature_id_idx = feature_id_idx;
		result->sample_id_idx = sample_id_idx;
		result->value_idx = value_idx;
		result->feature_id_type = feature_id_type;
		result->sample_id_type = sample_id_type;
		return result;
	}

	bool Equals(const FunctionData &other_p) const override {
		auto &other = other_p.Cast<BiomCopyBindData>();
		return file_path == other.file_path && id == other.id && generated_by == other.generated_by &&
		       use_compression == other.use_compression && names == other.names &&
		       feature_id_idx == other.feature_id_idx && sample_id_idx == other.sample_id_idx &&
		       value_idx == other.value_idx && feature_id_type == other.feature_id_type &&
		       sample_id_type == other.sample_id_type;
	}
};

//===--------------------------------------------------------------------===//
// Bind
//===--------------------------------------------------------------------===//
static unique_ptr<FunctionData> BiomCopyBind(ClientContext &context, CopyFunctionBindInput &input,
                                             const vector<Identifier> &names, const vector<LogicalType> &sql_types) {
	auto result = make_uniq<BiomCopyBindData>();
	result->file_path = input.info.file_path;
	result->names = IdentifiersToStrings(names);
	RefuseRemoteCopyTarget("BIOM", result->file_path);

	// Check if file already exists - fail early before any computation
	auto &fs = FileSystem::GetFileSystem(context);
	if (fs.FileExists(result->file_path)) {
		throw IOException("COPY FORMAT BIOM: Cannot overwrite existing file '%s'. Delete it first or choose a "
		                  "different path.",
		                  result->file_path);
	}

	// Find required columns
	for (idx_t i = 0; i < names.size(); i++) {
		if (names[i] == "feature_id") {
			result->feature_id_idx = i;
		} else if (names[i] == "sample_id") {
			result->sample_id_idx = i;
		} else if (names[i] == "value") {
			result->value_idx = i;
		}
	}

	// Validate required columns exist
	if (result->feature_id_idx == DConstants::INVALID_INDEX) {
		throw BinderException("COPY FORMAT BIOM requires 'feature_id' column");
	}
	if (result->sample_id_idx == DConstants::INVALID_INDEX) {
		throw BinderException("COPY FORMAT BIOM requires 'sample_id' column");
	}
	if (result->value_idx == DConstants::INVALID_INDEX) {
		throw BinderException("COPY FORMAT BIOM requires 'value' column");
	}

	// feature_id and sample_id are ids, so they take the id types and are written as their text
	for (auto idx : {result->feature_id_idx, result->sample_id_idx}) {
		if (!IsAllowedIdType(sql_types[idx])) {
			throw BinderException("COPY FORMAT BIOM: column '%s' must be %s, got %s", result->names[idx],
			                      AllowedIdTypeList(), sql_types[idx].ToString());
		}
	}
	if (sql_types[result->value_idx].id() != LogicalTypeId::DOUBLE) {
		throw BinderException("COPY FORMAT BIOM: column 'value' must be DOUBLE, got %s",
		                      sql_types[result->value_idx].ToString());
	}
	result->feature_id_type = sql_types[result->feature_id_idx];
	result->sample_id_type = sql_types[result->sample_id_idx];

	// Parse optional parameters
	for (auto &option : input.info.options) {
		auto &key = option.first;
		auto &values = option.second;

		if (key == "compression") {
			result->use_compression = CompressionValueIsGzip(values[0]);
		} else if (key == "id") {
			result->id = values[0].ToString();
		} else if (key == "generated_by") {
			result->generated_by = values[0].ToString();
		} else {
			ThrowUnreadCopyOption("BIOM", key);
		}
	}

	return result;
}

//===--------------------------------------------------------------------===//
// Global State
//===--------------------------------------------------------------------===//
struct BiomCopyGlobalState : public GlobalFunctionData {
	// The target as DuckDB resolved it for this COPY (a file: URI becomes its local path).
	string file_path;
	// Whether a file already at file_path is replaced rather than refused
	bool replace_existing = false;
	mutex lock;
	// Incremental dictionary building for optimal performance
	unordered_map<string, int32_t> feature_map;
	unordered_map<string, int32_t> sample_map;
	vector<string> feature_ids_ordered;
	vector<string> sample_ids_ordered;
	// Store integer indices instead of strings
	vector<size_t> feature_indices;
	vector<size_t> sample_indices;
	vector<double> values;
};

static unique_ptr<GlobalFunctionData> BiomCopyInitializeGlobal(ClientContext &context, FunctionData &bind_data,
                                                               const string &file_path) {
	auto gstate = make_uniq<BiomCopyGlobalState>();
	gstate->file_path = file_path;
	return gstate;
}

// EXECUTE need not bind a prepared COPY again (DuckDB does not for a query that reads no table), so the bind
// check can miss a file made after PREPARE. Only OVERWRITE_OR_IGNORE into a directory replaces a file, as that
// option asks.
static void BiomCopyInitializeOperator(GlobalFunctionData &gstate_p, const PhysicalOperator &op_p) {
	auto &op = op_p.Cast<PhysicalCopyToFile>();
	// DuckDB would rename the temporary file over the target, whatever is there by then
	if (op.use_tmp_file) {
		throw InvalidInputException("COPY FORMAT BIOM: cannot write '%s' with USE_TMP_FILE true: BIOM never replaces "
		                            "its target",
		                            op.file_path);
	}
	gstate_p.Cast<BiomCopyGlobalState>().replace_existing =
	    (op.partition_output || op.per_thread_output) &&
	    op.overwrite_mode == CopyOverwriteMode::COPY_OVERWRITE_OR_IGNORE;
}

//===--------------------------------------------------------------------===//
// Local State
//===--------------------------------------------------------------------===//
struct BiomCopyLocalState : public LocalFunctionData {
	// Store strings locally - dictionary building happens in Combine
	vector<string> local_feature_ids;
	vector<string> local_sample_ids;
	vector<double> local_values;
	// One chunk's ids as text, reused across chunks
	vector<string> chunk_feature_ids;
	vector<bool> chunk_feature_nulls;
	vector<string> chunk_sample_ids;
	vector<bool> chunk_sample_nulls;
};

static unique_ptr<LocalFunctionData> BiomCopyInitializeLocal(ExecutionContext &context, FunctionData &bind_data) {
	auto lstate = make_uniq<BiomCopyLocalState>();
	return lstate;
}

//===--------------------------------------------------------------------===//
// Sink
//===--------------------------------------------------------------------===//
static void BiomCopySink(ExecutionContext &context, FunctionData &bind_data, GlobalFunctionData &gstate_p,
                         LocalFunctionData &lstate_p, DataChunk &input) {
	auto &fdata = bind_data.Cast<BiomCopyBindData>();
	auto &gstate = gstate_p.Cast<BiomCopyGlobalState>();
	auto &lstate = lstate_p.Cast<BiomCopyLocalState>();

	// Process each row
	ExtractIdColumnAsStrings(input, fdata.feature_id_idx, fdata.feature_id_type, lstate.chunk_feature_ids,
	                         lstate.chunk_feature_nulls);
	ExtractIdColumnAsStrings(input, fdata.sample_id_idx, fdata.sample_id_type, lstate.chunk_sample_ids,
	                         lstate.chunk_sample_nulls);

	UnifiedVectorFormat value_data;
	input.data[fdata.value_idx].ToUnifiedFormat(value_data);
	auto value_doubles = UnifiedVectorFormat::GetData<double>(value_data);

	for (idx_t row = 0; row < input.size(); row++) {
		auto value_idx = value_data.sel->get_index(row);

		// Check for NULLs
		if (lstate.chunk_feature_nulls[row]) {
			throw InvalidInputException("COPY FORMAT BIOM: NULL values not allowed in feature_id column");
		}
		if (lstate.chunk_sample_nulls[row]) {
			throw InvalidInputException("COPY FORMAT BIOM: NULL values not allowed in sample_id column");
		}
		if (!value_data.validity.RowIsValid(value_idx)) {
			throw InvalidInputException("COPY FORMAT BIOM: NULL values not allowed in value column");
		}

		// Get values
		string &feature_id = lstate.chunk_feature_ids[row];
		string &sample_id = lstate.chunk_sample_ids[row];
		double value = value_doubles[value_idx];

		// Validate feature_id and sample_id are not empty
		if (feature_id.empty()) {
			throw InvalidInputException("COPY FORMAT BIOM: empty feature_id not allowed");
		}
		if (sample_id.empty()) {
			throw InvalidInputException("COPY FORMAT BIOM: empty sample_id not allowed");
		}

		// Store in local state (no locking needed - each thread has its own local state)
		lstate.local_feature_ids.push_back(std::move(feature_id));
		lstate.local_sample_ids.push_back(std::move(sample_id));
		lstate.local_values.push_back(value);
	}
}

//===--------------------------------------------------------------------===//
// Combine
//===--------------------------------------------------------------------===//
static void BiomCopyCombine(ExecutionContext &context, FunctionData &bind_data, GlobalFunctionData &gstate_p,
                            LocalFunctionData &lstate_p) {
	auto &gstate = gstate_p.Cast<BiomCopyGlobalState>();
	auto &lstate = lstate_p.Cast<BiomCopyLocalState>();

	// Convert local strings to indices using global dictionaries
	// Lock only during dictionary updates and global state append
	lock_guard<mutex> glock(gstate.lock);

	idx_t n = lstate.local_feature_ids.size();
	vector<size_t> local_feature_indices;
	vector<size_t> local_sample_indices;
	local_feature_indices.reserve(n);
	local_sample_indices.reserve(n);

	for (idx_t i = 0; i < n; i++) {
		const auto &feature_id = lstate.local_feature_ids[i];
		const auto &sample_id = lstate.local_sample_ids[i];

		// Look up or insert feature_id
		auto feature_it = gstate.feature_map.find(feature_id);
		int32_t feature_index;
		if (feature_it == gstate.feature_map.end()) {
			feature_index = static_cast<int32_t>(gstate.feature_ids_ordered.size());
			gstate.feature_map[feature_id] = feature_index;
			gstate.feature_ids_ordered.push_back(feature_id);
		} else {
			feature_index = feature_it->second;
		}

		// Look up or insert sample_id
		auto sample_it = gstate.sample_map.find(sample_id);
		int32_t sample_index;
		if (sample_it == gstate.sample_map.end()) {
			sample_index = static_cast<int32_t>(gstate.sample_ids_ordered.size());
			gstate.sample_map[sample_id] = sample_index;
			gstate.sample_ids_ordered.push_back(sample_id);
		} else {
			sample_index = sample_it->second;
		}

		local_feature_indices.push_back(static_cast<size_t>(feature_index));
		local_sample_indices.push_back(static_cast<size_t>(sample_index));
	}

	// Append local indices to global
	gstate.feature_indices.insert(gstate.feature_indices.end(), local_feature_indices.begin(),
	                              local_feature_indices.end());
	gstate.sample_indices.insert(gstate.sample_indices.end(), local_sample_indices.begin(), local_sample_indices.end());
	gstate.values.insert(gstate.values.end(), lstate.local_values.begin(), lstate.local_values.end());
}

//===--------------------------------------------------------------------===//
// HDF5 Writing Helpers
//===--------------------------------------------------------------------===//
// Each dataset is closed by an explicit close(), which throws: HDF5 can hold a dataset's data until it closes,
// and a destructor's close would drop that write's failure.
static string GetCurrentTimestamp() {
	auto now = std::chrono::system_clock::now();
	auto time_t_now = std::chrono::system_clock::to_time_t(now);
	auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(now.time_since_epoch()) % 1000;

	std::ostringstream oss;
	oss << std::put_time(std::gmtime(&time_t_now), "%Y-%m-%dT%H:%M:%S");
	oss << "." << std::setfill('0') << std::setw(6) << (ms.count() * 1000); // Convert ms to microseconds
	return oss.str();
}

static void WriteRootAttributes(H5::H5File &file, size_t nnz, size_t n_features, size_t n_samples, const string &id,
                                const string &generated_by) {
	H5::Group root = file.openGroup("/");

	// creation-date
	string creation_date = GetCurrentTimestamp();
	H5::StrType str_type(H5::PredType::C_S1, creation_date.size());
	H5::DataSpace scalar_space(H5S_SCALAR);
	H5::Attribute attr_date = root.createAttribute("creation-date", str_type, scalar_space);
	attr_date.write(str_type, creation_date);

	// format-url
	string format_url = "http://biom-format.org";
	H5::StrType url_type(H5::PredType::C_S1, format_url.size());
	H5::Attribute attr_url = root.createAttribute("format-url", url_type, scalar_space);
	attr_url.write(url_type, format_url);

	// format-version
	hsize_t dims[1] = {2};
	H5::DataSpace version_space(1, dims);
	H5::Attribute attr_version = root.createAttribute("format-version", H5::PredType::NATIVE_INT, version_space);
	int version[2] = {2, 1};
	attr_version.write(H5::PredType::NATIVE_INT, version);

	// generated-by
	H5::StrType gen_type(H5::PredType::C_S1, generated_by.size());
	H5::Attribute attr_gen = root.createAttribute("generated-by", gen_type, scalar_space);
	attr_gen.write(gen_type, generated_by);

	// id
	H5::StrType id_type(H5::PredType::C_S1, id.size());
	H5::Attribute attr_id = root.createAttribute("id", id_type, scalar_space);
	attr_id.write(id_type, id);

	// nnz
	H5::Attribute attr_nnz = root.createAttribute("nnz", H5::PredType::NATIVE_INT64, scalar_space);
	int64_t nnz_val = static_cast<int64_t>(nnz);
	attr_nnz.write(H5::PredType::NATIVE_INT64, &nnz_val);

	// shape
	H5::DataSpace shape_space(1, dims);
	H5::Attribute attr_shape = root.createAttribute("shape", H5::PredType::NATIVE_INT64, shape_space);
	int64_t shape[2] = {static_cast<int64_t>(n_features), static_cast<int64_t>(n_samples)};
	attr_shape.write(H5::PredType::NATIVE_INT64, shape);

	// type: a label, not a claim about what the table holds. `biom validate-table` refuses an empty type and any
	// outside the BIOM spec's list, generic "Table" included.
	string type_str = "OTU table";
	H5::StrType type_type(H5::PredType::C_S1, type_str.size());
	H5::Attribute attr_type = root.createAttribute("type", type_type, scalar_space);
	attr_type.write(type_type, type_str);
}

static void WriteStringDataset(H5::Group &group, const string &name, const std::vector<std::string> &data,
                               bool use_compression) {
	if (data.empty()) {
		// Write empty dataset
		hsize_t dims[1] = {0};
		H5::DataSpace dataspace(1, dims);
		H5::StrType datatype(H5::PredType::C_S1, H5T_VARIABLE);
		group.createDataSet(name, datatype, dataspace).close();
		return;
	}

	// Create variable-length string type
	H5::StrType datatype(H5::PredType::C_S1, H5T_VARIABLE);

	// Create dataspace
	hsize_t dims[1] = {data.size()};
	H5::DataSpace dataspace(1, dims);

	// Create dataset with optional compression
	H5::DSetCreatPropList plist;
	if (use_compression && data.size() > 0) {
		hsize_t chunk_dims[1] = {std::min(data.size(), size_t(65536))};
		plist.setChunk(1, chunk_dims);
		plist.setDeflate(4); // gzip compression level 4 (h5py/BIOM default)
	}

	H5::DataSet dataset = group.createDataSet(name, datatype, dataspace, plist);

	// Convert to char* array for HDF5
	std::vector<const char *> c_strs(data.size());
	for (size_t i = 0; i < data.size(); i++) {
		c_strs[i] = data[i].c_str();
	}

	dataset.write(c_strs.data(), datatype);
	dataset.close();
}

template <typename T>
static void WriteNumericDataset(H5::Group &group, const string &name, const std::vector<T> &data,
                                const H5::DataType &dtype, bool use_compression) {
	if (data.empty()) {
		// Write empty dataset
		hsize_t dims[1] = {0};
		H5::DataSpace dataspace(1, dims);
		group.createDataSet(name, dtype, dataspace).close();
		return;
	}

	hsize_t dims[1] = {data.size()};
	H5::DataSpace dataspace(1, dims);

	// Create dataset with optional compression
	H5::DSetCreatPropList plist;
	if (use_compression && data.size() > 0) {
		hsize_t chunk_dims[1] = {std::min(data.size(), size_t(65536))};
		plist.setChunk(1, chunk_dims);
		plist.setDeflate(4); // gzip compression level 4 (h5py/BIOM default)
	}

	H5::DataSet dataset = group.createDataSet(name, dtype, dataspace, plist);
	dataset.write(data.data(), dtype);
	dataset.close();
}

//===--------------------------------------------------------------------===//
// Finalize
//===--------------------------------------------------------------------===//
static void BiomCopyFinalize(ClientContext &context, FunctionData &bind_data, GlobalFunctionData &gstate_p) {
	auto &fdata = bind_data.Cast<BiomCopyBindData>();
	auto &gstate = gstate_p.Cast<BiomCopyGlobalState>();

	// Create BIOMTable using pre-computed integer indices and dictionaries
	// This skips the expensive string hashing that the old constructor did
	miint::BIOMTable table(gstate.feature_indices, gstate.sample_indices, gstate.values,
	                       std::move(gstate.feature_ids_ordered), std::move(gstate.sample_ids_ordered));

	auto n_features = table.NumFeatures();
	auto n_samples = table.NumSamples();
	auto nnz = table.nnz();

	// Validate int32 range
	if (n_features > static_cast<size_t>(std::numeric_limits<int32_t>::max())) {
		throw InvalidInputException("COPY FORMAT BIOM: Too many features (>2.1B), exceeds int32_t limit");
	}
	if (n_samples > static_cast<size_t>(std::numeric_limits<int32_t>::max())) {
		throw InvalidInputException("COPY FORMAT BIOM: Too many samples (>2.1B), exceeds int32_t limit");
	}

	// Convert to CSR and CSC
	auto csr = table.ToCSR(); // observation/matrix
	auto csc = table.ToCSC(); // sample/matrix

	// The recorder holds miint::g_hdf5_mutex (BIOMReader.hpp) until it goes, so every HDF5 call below, the
	// destructors that close the file and its objects included, runs under it: a partitioned or per-thread COPY
	// finalizes several BIOM files at once, and other queries may be reading BIOM files. One BIOM write
	// therefore holds up every other BIOM read and write until it is done.
	miint::Hdf5FailureRecorder hdf5_failure;

	// HDF5 throws H5::Exception, which is not a std::exception, so it is rethrown naming the file and why
	// rather than reaching DuckDB as an unknown exception.
	try {
#ifdef __EMSCRIPTEN__
		// In the browser, files belong to DuckDB (duckdb-wasm serves them), not to the C library HDF5 writes
		// through: the file is built in memory and its bytes are written through DuckDB's file system below.
		// duckdb-wasm cannot open a file exclusively (it makes a new file one byte long, and an exclusive open
		// keeps that byte), so a target made since bind is refused here, as native H5F_ACC_EXCL refuses it, though
		// not atomically.
		auto &fs = FileSystem::GetFileSystem(context);
		if (!gstate.replace_existing && fs.FileExists(gstate.file_path)) {
			throw IOException("COPY FORMAT BIOM: cannot write '%s': File exists", gstate.file_path);
		}
		H5::FileAccPropList in_memory;
		in_memory.setCore(1 << 20, false);
		H5::H5File file(gstate.file_path, H5F_ACC_TRUNC, H5::FileCreatPropList::DEFAULT, in_memory);
#else
		H5::H5File file(gstate.file_path, gstate.replace_existing ? H5F_ACC_TRUNC : H5F_ACC_EXCL);
#endif

		// Write root attributes
		WriteRootAttributes(file, nnz, n_features, n_samples, fdata.id, fdata.generated_by);

		// Create groups. Each is closed at once, and the datasets are written by their full paths.
		for (auto group :
		     {"/observation", "/observation/matrix", "/observation/metadata", "/observation/group-metadata", "/sample",
		      "/sample/matrix", "/sample/metadata", "/sample/group-metadata"}) {
			file.createGroup(group).close();
		}

		// Write observation (feature) IDs
		WriteStringDataset(file, miint::OBS_IDS, table.FeatureIDs(), fdata.use_compression);

		// Write observation/matrix (CSR)
		WriteNumericDataset(file, miint::OBS_DATA, csr.data, H5::PredType::NATIVE_DOUBLE, fdata.use_compression);
		WriteNumericDataset(file, miint::OBS_INDICES, csr.indices, H5::PredType::NATIVE_INT32, fdata.use_compression);
		WriteNumericDataset(file, miint::OBS_INDPTR, csr.indptr, H5::PredType::NATIVE_INT32, fdata.use_compression);

		// Write sample IDs
		WriteStringDataset(file, miint::SAMPLE_IDS, table.SampleIDs(), fdata.use_compression);

		// Write sample/matrix (CSC)
		WriteNumericDataset(file, miint::SAMPLE_DATA, csc.data, H5::PredType::NATIVE_DOUBLE, fdata.use_compression);
		WriteNumericDataset(file, miint::SAMPLE_INDICES, csc.indices, H5::PredType::NATIVE_INT32,
		                    fdata.use_compression);
		WriteNumericDataset(file, miint::SAMPLE_INDPTR, csc.indptr, H5::PredType::NATIVE_INT32, fdata.use_compression);

#ifdef __EMSCRIPTEN__
		// The in-memory file's bytes, once HDF5 has written everything it holds
		file.flush(H5F_SCOPE_GLOBAL);
		auto size = H5Fget_file_image(file.getId(), nullptr, 0);
		if (size < 0) {
			throw H5::FileIException("H5Fget_file_image", "H5Fget_file_image failed");
		}
		std::vector<char> image(static_cast<size_t>(size));
		if (H5Fget_file_image(file.getId(), image.data(), image.size()) != size) {
			throw H5::FileIException("H5Fget_file_image", "H5Fget_file_image failed");
		}
		file.close();
		auto out = fs.OpenFile(gstate.file_path, FileFlags::FILE_FLAGS_WRITE | FileFlags::FILE_FLAGS_FILE_CREATE_NEW);
		out->Write(image.data(), image.size());
		out->Close();
#else
		// Every object in the file is closed by now, so this close writes what HDF5 still holds, and a failure
		// throws here; with an object open, HDF5 would put the write off until that object's destructor.
		file.close();
#endif
	} catch (const H5::Exception &e) {
		// The call the exception names, and the cause the recorder took as the first HDF5 call failed
		throw IOException("COPY FORMAT BIOM: cannot write '%s': %s", gstate.file_path,
		                  hdf5_failure.Explain(e.getDetailMsg()));
	}
}

//===--------------------------------------------------------------------===//
// Register Function
//===--------------------------------------------------------------------===//
static void BiomCopyOptions(ClientContext &context, CopyOptionsInput &input) {
	DeclareCopyOption(input, "compression", LogicalType::VARCHAR);
	DeclareCopyOption(input, "id", LogicalType::VARCHAR);
	DeclareCopyOption(input, "generated_by", LogicalType::VARCHAR);
}

CopyFunction CopyBiomFunction::GetFunction() {
	CopyFunction func("biom");
	func.extension = "biom";
	func.copy_options = BiomCopyOptions;
	func.copy_to_bind = BiomCopyBind;
	func.copy_to_initialize_local = BiomCopyInitializeLocal;
	func.copy_to_initialize_global = BiomCopyInitializeGlobal;
	func.copy_to_sink = BiomCopySink;
	func.copy_to_combine = BiomCopyCombine;
	func.copy_to_finalize = BiomCopyFinalize;
	func.initialize_operator = BiomCopyInitializeOperator;
	return func;
}

void CopyBiomFunction::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(GetFunction());
}

} // namespace duckdb
