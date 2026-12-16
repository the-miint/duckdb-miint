#include "copy_fastx_common.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/numeric_utils.hpp"
#include "duckdb/common/types.hpp" // ListType, LogicalTypeId (column type validation)
#include "duckdb/parallel/task_scheduler.hpp"

namespace duckdb {

//===--------------------------------------------------------------------===//
// Format Writer Helper Functions
//===--------------------------------------------------------------------===//
// Write a buffer's contents to the file in <= 1 GiB slices. Caller must hold the global lock. This
// guards every CopyFileHandle::Write backend, not just one: the remote-gzip fallback goes through
// DuckDB's MiniZStreamWrapper, which casts the write size to unsigned int and throws "Information
// loss on integer cast" on a single >4 GiB write; chunking keeps that (and any 32-bit limit in the
// bgzf/BufferedFileWriter backends) safe regardless of how much the MemoryStream accumulated.
static void WriteStreamInSlices(CopyFileHandle &file, MemoryStream &stream) {
	constexpr idx_t MAX_WRITE_CHUNK = 1ULL * 1024 * 1024 * 1024; // 1 GiB
	const_data_ptr_t data = stream.GetData();
	idx_t remaining = stream.GetPosition();
	idx_t offset = 0;
	while (remaining > 0) {
		idx_t to_write = remaining < MAX_WRITE_CHUNK ? remaining : MAX_WRITE_CHUNK;
		file.Write(data + offset, to_write);
		offset += to_write;
		remaining -= to_write;
	}
}

// The R2 file, created on the first R2 write across all threads. This is what keeps an all-single-end
// dataset from producing an empty R2 file in split mode. Caller must hold the global lock.
static CopyFileHandle &GetR2File(SequenceCopyGlobalState &gstate) {
	if (!gstate.file_r2) {
		gstate.file_r2 = make_uniq<CopyFileHandle>(*gstate.fs, gstate.r2_path, gstate.compression,
		                                           gstate.compression_threads, gstate.compression_level);
	}
	return *gstate.file_r2;
}

void WriteSequenceStream(SequenceCopyGlobalState &gstate, SequenceStream stream, MemoryStream &data) {
	if (data.GetPosition() == 0) {
		return;
	}
	WriteStreamInSlices(stream == SequenceStream::R1 ? *gstate.file_r1 : GetR2File(gstate), data);
}

string SubstituteOrientation(const string &path, const string &orientation) {
	return StringUtil::Replace(path, "{ORIENTATION}", orientation);
}

bool HasOrientationPlaceholder(const string &path) {
	return path.find("{ORIENTATION}") != string::npos;
}

//===--------------------------------------------------------------------===//
// ColumnIndices Implementation
//===--------------------------------------------------------------------===//
void ColumnIndices::FindIndices(const vector<string> &names) {
	for (idx_t i = 0; i < names.size(); i++) {
		auto &name = names[i];
		if (name == "read_id")
			read_id_idx = i;
		else if (name == "sequence_index")
			sequence_index_idx = i;
		else if (name == "comment")
			comment_idx = i;
		else if (name == "sequence1")
			sequence1_idx = i;
		else if (name == "sequence2")
			sequence2_idx = i;
		else if (name == "qual1")
			qual1_idx = i;
		else if (name == "qual2")
			qual2_idx = i;
	}
}

//===--------------------------------------------------------------------===//
// CommonCopyParameters Implementation
//===--------------------------------------------------------------------===//
void CommonCopyParameters::ParseFromOptions(const identifier_map_t<vector<Value>> &options, const string &file_path) {
	Value compression_param;
	const vector<Value> *compression_level_values = nullptr;

	for (auto &option : options) {
		if (option.first == "interleave") {
			interleave = CopyOptionFlag(option.second);
		} else if (option.first == "id_as_sequence_index") {
			id_as_sequence_index = CopyOptionFlag(option.second);
		} else if (option.first == "include_comment") {
			include_comment = CopyOptionFlag(option.second);
		} else if (option.first == "compression") {
			compression_param = option.second[0];
		} else if (option.first == "compression_level") {
			compression_level_values = &option.second;
		}
	}

	compression = DetectCompressionType(file_path, compression_param);
	if (compression_level_values) {
		compression_level = GzipCompressionLevel(*compression_level_values, compression, file_path);
	}
}

void DeclareSequenceCopyOptions(CopyOptionsInput &input) {
	DeclareCopyOption(input, "interleave", LogicalType::BOOLEAN);
	DeclareCopyOption(input, "id_as_sequence_index", LogicalType::BOOLEAN);
	DeclareCopyOption(input, "include_comment", LogicalType::BOOLEAN);
	DeclareCopyOption(input, "compression", LogicalType::VARCHAR);
	DeclareCompressionLevelCopyOption(input);
}

//===--------------------------------------------------------------------===//
// Common Validation Functions
//===--------------------------------------------------------------------===//
LogicalType BindRequiredColumns(const ColumnIndices &indices, const vector<LogicalType> &sql_types,
                                bool id_as_sequence_index, const string &format_name) {
	const bool has_read_id = indices.read_id_idx != DConstants::INVALID_INDEX;
	if (!has_read_id && !id_as_sequence_index) {
		throw BinderException("COPY FORMAT %s requires 'read_id' column", format_name);
	}
	if (indices.sequence1_idx == DConstants::INVALID_INDEX) {
		throw BinderException("COPY FORMAT %s requires 'sequence1' column", format_name);
	}
	if (!has_read_id) {
		return LogicalType();
	}
	const auto &read_id_type = sql_types[indices.read_id_idx];
	if (!IsAllowedIdType(read_id_type)) {
		throw BinderException("Column 'read_id' must be %s", AllowedIdTypeList());
	}
	return read_id_type;
}

// Local helpers keep the per-column checks to one line each at the call site below, so
// adding a column to ColumnIndices makes the missing check obvious rather than silent.
static void RequireVarchar(const vector<LogicalType> &sql_types, idx_t idx, const char *col_name) {
	if (idx == DConstants::INVALID_INDEX) {
		return;
	}
	if (sql_types[idx].id() != LogicalTypeId::VARCHAR) {
		throw BinderException("Column '%s' must be VARCHAR", col_name);
	}
}

static void RequireUtinyintList(const vector<LogicalType> &sql_types, idx_t idx, const char *col_name) {
	if (idx == DConstants::INVALID_INDEX) {
		return;
	}
	if (sql_types[idx].id() != LogicalTypeId::LIST ||
	    ListType::GetChildType(sql_types[idx]).id() != LogicalTypeId::UTINYINT) {
		throw BinderException("Column '%s' must be UTINYINT[]", col_name);
	}
}

void ValidateSequenceColumnTypes(const ColumnIndices &indices, const vector<LogicalType> &sql_types,
                                 bool validate_quals, bool validate_comment, bool validate_sequence_index) {
	// Always read when present.
	RequireVarchar(sql_types, indices.sequence1_idx, "sequence1");
	RequireVarchar(sql_types, indices.sequence2_idx, "sequence2");

	// Read only when the corresponding option turned them on.
	if (validate_comment) {
		RequireVarchar(sql_types, indices.comment_idx, "comment");
	}
	if (validate_sequence_index && indices.sequence_index_idx != DConstants::INVALID_INDEX &&
	    sql_types[indices.sequence_index_idx].id() != LogicalTypeId::BIGINT) {
		// Read as int64_t with no dispatch, so it must be exactly BIGINT.
		throw BinderException("Column 'sequence_index' must be BIGINT");
	}

	if (validate_quals) {
		RequireUtinyintList(sql_types, indices.qual1_idx, "qual1");
		RequireUtinyintList(sql_types, indices.qual2_idx, "qual2");
	}
}

void ResolveOutputMode(const string &file_path, bool interleave, bool &out_split_output) {
	// The {ORIENTATION} placeholder is the split-vs-single switch. INTERLEAVE=true means "one file
	// with R1/R2 alternating", which is the opposite of split output -- so the two are contradictory.
	bool has_orientation = HasOrientationPlaceholder(file_path);
	if (has_orientation && interleave) {
		throw BinderException(
		    "Cannot combine the {ORIENTATION} placeholder with INTERLEAVE=true: use {ORIENTATION} in the path "
		    "to write split R1/R2 files, or INTERLEAVE=true (without {ORIENTATION}) to interleave R1/R2 into a "
		    "single file");
	}
	out_split_output = has_orientation;
}

void ValidateSequenceIndexParameter(bool id_as_sequence_index, bool has_sequence_index) {
	if (id_as_sequence_index && !has_sequence_index) {
		throw BinderException("ID_AS_SEQUENCE_INDEX=true requires 'sequence_index' column");
	}
}

//===--------------------------------------------------------------------===//
// Shared Sequence Copy Functions
//===--------------------------------------------------------------------===//

unique_ptr<GlobalFunctionData> SequenceCopyInitializeGlobal(ClientContext &context, FunctionData &bind_data,
                                                            const string &file_path) {
	auto &fdata = bind_data.Cast<SequenceCopyBindData>();
	auto &fs = FileSystem::GetFileSystem(context);

	auto gstate = make_uniq<SequenceCopyGlobalState>();
	gstate->fs = &fs;
	gstate->compression = fdata.compression;
	// Follow DuckDB's configured thread count for bgzf compression workers (only matters for the
	// gzip path; ignored for uncompressed output). Split output opens two bgzf pools (R1 + R2), so
	// halve the budget to avoid running ~2N deflate workers on an N-core host.
	int db_threads = NumericCast<int>(TaskScheduler::GetScheduler(context).NumberOfThreads());
	gstate->compression_threads = (fdata.split_output && db_threads > 1) ? db_threads / 2 : db_threads;

	// R1 is always written. SubstituteOrientation is a no-op when {ORIENTATION} is absent, so this
	// resolves to the raw path for single-file/interleaved output and to the R1 file in split mode.
	gstate->compression_level = fdata.compression_level;
	string path_r1 = SubstituteOrientation(file_path, "R1");
	gstate->file_r1 = make_uniq<CopyFileHandle>(fs, path_r1, fdata.compression, gstate->compression_threads,
	                                            gstate->compression_level);

	if (fdata.split_output) {
		// R2 file is created lazily on the first non-NULL R2 record (see GetR2File), so a
		// single-end dataset written with {ORIENTATION} never produces an empty R2 file.
		gstate->r2_path = SubstituteOrientation(file_path, "R2");
	}

	return gstate;
}

void SequenceCopyFinalize(ClientContext &context, FunctionData &bind_data, GlobalFunctionData &gstate_p) {
	auto &gstate = gstate_p.Cast<SequenceCopyGlobalState>();
	lock_guard<mutex> glock(gstate.lock);

	// A single COPY must be either all single-end or all paired-end. Seeing both means the input
	// mixed paired and unpaired records, which would silently misalign split/interleaved output.
	if (gstate.saw_paired && gstate.saw_single) {
		throw InvalidInputException(
		    "Inconsistent paired-end data: some records have sequence2 set and others do not. A single COPY must "
		    "be either all single-end or all paired-end.");
	}

	if (gstate.file_r1) {
		gstate.file_r1->Close();
	}
	if (gstate.file_r2) {
		gstate.file_r2->Close();
	}
}

string SequenceChunkReader::RecordName(idx_t row) const {
	if (HasReadId(row)) {
		string buf;
		const char *ptr;
		idx_t size;
		ResolveSequenceRecordId(read_id_data, row, fdata.read_id_type, buf, ptr, size);
		return ReadIdName(string(ptr, size));
	}
	int64_t sequence_index;
	if (fdata.id_as_sequence_index && SequenceIndex(row, sequence_index)) {
		return "sequence_index " + to_string(sequence_index);
	}
	return NULL_READ_ID_NAME;
}

} // namespace duckdb
