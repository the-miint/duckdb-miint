#pragma once

#include "copy_format_common.hpp"

#include <type_traits>

namespace duckdb {

//===--------------------------------------------------------------------===//
// COPY FORMAT FASTA and FASTQ
//===--------------------------------------------------------------------===//
// What the two writers share. Each format's own bind and records are in copy_fasta.cpp and copy_fastq.cpp; what they
// share with the other writers (such as SequenceCopyPlan, SequenceCopyFormatFunction and QualColumn) is in
// copy_format_common.hpp.

// FASTQ/FASTA gzip level when COMPRESSION_LEVEL is not given. COPY usually writes whole read sets,
// such as every read that survives a host filter; there, level 1 compressed about three times as fast
// as level 6 (wall time of a COPY from read_fastx; 10 M pairs of 150 bp reads, split R1/R2 output,
// 8 threads, libdeflate) and wrote files about 9% larger.
constexpr int SEQUENCE_DEFAULT_GZIP_LEVEL = 1;

string SubstituteOrientation(const string &path, const string &orientation);
bool HasOrientationPlaceholder(const string &path);

//===--------------------------------------------------------------------===//
// Common Column Index Finder
//===--------------------------------------------------------------------===//
struct ColumnIndices {
	idx_t read_id_idx = DConstants::INVALID_INDEX;
	idx_t sequence_index_idx = DConstants::INVALID_INDEX;
	idx_t comment_idx = DConstants::INVALID_INDEX;
	idx_t sequence1_idx = DConstants::INVALID_INDEX;
	idx_t sequence2_idx = DConstants::INVALID_INDEX;
	idx_t qual1_idx = DConstants::INVALID_INDEX;
	idx_t qual2_idx = DConstants::INVALID_INDEX;

	void FindIndices(const vector<string> &names);
};

//===--------------------------------------------------------------------===//
// Common Parameter Parsing
//===--------------------------------------------------------------------===//
struct CommonCopyParameters {
	bool interleave = false;
	bool id_as_sequence_index = false;
	bool include_comment = false;
	FileCompressionType compression = FileCompressionType::UNCOMPRESSED;
	int compression_level = SEQUENCE_DEFAULT_GZIP_LEVEL;

	void ParseFromOptions(const identifier_map_t<vector<Value>> &options, const string &file_path);
};

//! The options COPY FORMAT FASTQ and FASTA share, for their copy_options.
void DeclareSequenceCopyOptions(CopyOptionsInput &input);

//===--------------------------------------------------------------------===//
// Common Validation Functions
//===--------------------------------------------------------------------===//
// Checks the columns that name and hold each record: sequence1 is required, and read_id unless ID_AS_SEQUENCE_INDEX
// writes the sequence_index in its place. Returns read_id's type, VARCHAR, BIGINT or UUID (mirrors COPY FORMAT SAM;
// ValidateSequenceColumnTypes says why types are checked at bind), or INVALID without a read_id column. Call it after
// the COPY options are parsed.
LogicalType BindRequiredColumns(const ColumnIndices &indices, const vector<LogicalType> &sql_types,
                                bool id_as_sequence_index, const string &format_name);

// Validate the storage type of every column the FASTA/FASTQ writers read with a typed
// accessor: sequence1/sequence2/comment via GetData<string_t>, sequence_index via
// GetData<int64_t>, and (FASTQ only) qual1/qual2 via FlatVector::GetData<uint8_t> on the
// list child (an INTEGER[] qual1, which [40 for _ in range(n)] yields, is the usual
// mistake). Those reads perform no type dispatch, so a mismatched column type is not a
// wrong answer -- it trips a DuckDB assertion, which is an internal error that
// invalidates the database for the rest of the session, burying the real cause under a
// cascade of "database has been invalidated" failures.
//
// Validating at bind turns that into a clean BinderException naming the column and the
// expected type. This mirrors the read_id check each writer already performs and the
// checks COPY FORMAT UBAM makes in its bind (UBAMCopyBind); the message wording is kept
// identical to UBAM's so the two never drift.
//
// Only columns the given writer actually reads for this query are validated, because a
// column that is present but never read is harmless and rejecting it would break queries
// that work today (e.g. a stray non-BIGINT sequence_index surviving a SELECT *):
//   - validate_quals          false for FASTA, which ignores qual columns entirely
//   - validate_comment        pass include_comment; comment is only read when it is set
//   - validate_sequence_index pass id_as_sequence_index; likewise
// sequence1/sequence2 are always read when present, so they are always validated.
// Consequently this must be called after the COPY options have been parsed.
//
// read_id is checked by BindRequiredColumns, which returns its type.
void ValidateSequenceColumnTypes(const ColumnIndices &indices, const vector<LogicalType> &sql_types,
                                 bool validate_quals, bool validate_comment, bool validate_sequence_index);
// Resolves the output structure from the path + INTERLEAVE option. The presence of the
// {ORIENTATION} placeholder is the split-vs-single switch: when present, R1/R2 are written to
// separate files; when absent, output is a single file (interleaved iff INTERLEAVE=true).
// Sets out_split_output. Throws on the one contradictory combination ({ORIENTATION}+INTERLEAVE=true).
void ResolveOutputMode(const string &file_path, bool interleave, bool &out_split_output);
void ValidateSequenceIndexParameter(bool id_as_sequence_index, bool has_sequence_index);

//===--------------------------------------------------------------------===//
// Shared Sequence Copy Structures (FASTA/FASTQ)
//===--------------------------------------------------------------------===//

// Base bind data for sequence formats (FASTA/FASTQ)
struct SequenceCopyBindData : public FunctionData {
	bool interleave = false; // INTERLEAVE=true: write R1/R2 records alternating into one file
	bool id_as_sequence_index = false;
	bool include_comment = false;
	FileCompressionType compression = FileCompressionType::UNCOMPRESSED;
	int compression_level = SEQUENCE_DEFAULT_GZIP_LEVEL; // COMPRESSION_LEVEL, for local gzip output
	string file_path;
	// Whether the input *schema* carries R2 columns (sequence2 [+ qual2 for FASTQ]). This does
	// NOT mean the data is paired -- read_fastx always emits these columns (NULL for single-end).
	// Whether a given record is paired is decided per-row at write time from R2 NULL-ness.
	bool has_r2_columns = false;
	// Whether the output path contains the {ORIENTATION} placeholder, i.e. split R1/R2 files.
	bool split_output = false;
	vector<string> names;
	ColumnIndices indices; // Pre-computed column indices
	// SQL type of the read_id column, captured at bind (VARCHAR / BIGINT / UUID).
	// The writers dispatch on this so BIGINT/UUID ids are stringified rather than
	// (incorrectly) read as string_t -- see ResolveSequenceRecordId.
	LogicalType read_id_type;

	// Subclasses implement Copy() and Equals(), and are their FORMAT's BindData (see SequenceCopyWriterFunction).
};

// Shared global state for sequence formats (100% identical for FASTA/FASTQ)
struct SequenceCopyGlobalState : public GlobalFunctionData {
	mutex lock;
	unique_ptr<CopyFileHandle> file_r1;
	unique_ptr<CopyFileHandle> file_r2; // split mode only; created lazily on first R2 write
	// Deferred R2-file creation parameters (split mode). The R2 file is only created once a
	// non-NULL R2 record is actually written, so an all-single-end dataset never produces an
	// empty R2 file even when {ORIENTATION} is used.
	FileSystem *fs = nullptr;
	string r2_path;
	FileCompressionType compression = FileCompressionType::UNCOMPRESSED;
	// Worker threads for bgzf gzip compression (follows DuckDB's thread count) and the gzip level;
	// captured at global-init so the lazily-created R2 file uses the same values.
	int compression_threads = 1;
	int compression_level = SEQUENCE_DEFAULT_GZIP_LEVEL;
	// Consistency tracking across all threads: a single COPY must be either all single-end or
	// all paired-end. Both set true -> inconsistent input (checked at finalize).
	bool saw_paired = false;
	bool saw_single = false;
};

//===--------------------------------------------------------------------===//
// Shared Sequence Copy Functions
//===--------------------------------------------------------------------===//

// The writers' copy_to_initialize_global: opens the R1 file (the R2 file opens on its first record).
unique_ptr<GlobalFunctionData> SequenceCopyInitializeGlobal(ClientContext &context, FunctionData &bind_data,
                                                            const string &file_path);

// The writers' copy_to_finalize: refuses a mix of paired and single-end records, and closes the files.
void SequenceCopyFinalize(ClientContext &context, FunctionData &bind_data, GlobalFunctionData &gstate);

// Where a record's text goes, named for the {ORIENTATION} files: R1 (which also takes the R2 records of interleaved
// output) or R2 (split output only).
enum class SequenceStream : uint8_t { R1, R2 };

// A batch as prepare_batch leaves it for flush_batch: its text for each file, formatted, or (when that would exceed
// SEQUENCE_DEFER_FORMAT_BYTES) the rows themselves. The paired/single flags travel with the batch to the global state.
struct SequenceBatchData : public PreparedBatchData {
	// Each file's text: a buffer of exactly its size, written through a stream that does not own it (an owning
	// MemoryStream needs a power-of-two capacity).
	AllocatedData r1_data;
	AllocatedData r2_data;
	unique_ptr<MemoryStream> r1;
	unique_ptr<MemoryStream> r2;
	unique_ptr<ColumnDataCollection> deferred;
	bool saw_paired = false;
	bool saw_single = false;
};

// Writes `data` to the R1 or R2 file, creating the R2 file on its first write. Caller holds gstate.lock.
void WriteSequenceStream(SequenceCopyGlobalState &gstate, SequenceStream stream, MemoryStream &data);

// The columns FASTA and FASTQ read alike, for one chunk: the id (read_id, or sequence_index with ID_AS_SEQUENCE_INDEX),
// comment, sequence1 and sequence2, with the checks and the R2 routing the two writers share. Each writer's Visit
// adds its own columns (FASTQ's qualities).
class SequenceChunkReader {
public:
	SequenceChunkReader(const SequenceCopyBindData &fdata_p, DataChunk &input) : fdata(fdata_p) {
		auto &indices = fdata.indices;
		has_read_id_column = indices.read_id_idx != DConstants::INVALID_INDEX; // optional with ID_AS_SEQUENCE_INDEX
		if (has_read_id_column) {
			input.data[indices.read_id_idx].ToUnifiedFormat(read_id_data);
		}
		if (fdata.id_as_sequence_index) {
			input.data[indices.sequence_index_idx].ToUnifiedFormat(sequence_index_data);
		}
		has_comment = fdata.include_comment && indices.comment_idx != DConstants::INVALID_INDEX;
		if (has_comment) {
			input.data[indices.comment_idx].ToUnifiedFormat(comment_data);
		}
		input.data[indices.sequence1_idx].ToUnifiedFormat(seq1_data);
		if (fdata.has_r2_columns) {
			input.data[indices.sequence2_idx].ToUnifiedFormat(seq2_data);
		}
	}

	// The row's header: the id written for it and its comment (none when there is no comment, or it is NULL). The id
	// stays valid until the next call. A NULL id is an error: the read_id, or the sequence_index with
	// ID_AS_SEQUENCE_INDEX, where the read_id, not written, may be NULL or left out.
	void Header(idx_t row, const char *&id, idx_t &id_size, const char *&comment, idx_t &comment_size) {
		if (fdata.id_as_sequence_index) {
			int64_t sequence_index;
			if (!SequenceIndex(row, sequence_index)) {
				ThrowNull("sequence_index", row);
			}
			id_buf = to_string(sequence_index);
			id = id_buf.data();
			id_size = id_buf.size();
		} else {
			if (!HasReadId(row)) {
				ThrowNullReadId();
			}
			ResolveSequenceRecordId(read_id_data, row, fdata.read_id_type, id_buf, id, id_size);
		}
		comment = nullptr;
		comment_size = 0;
		if (has_comment) {
			auto comment_row = comment_data.sel->get_index(row);
			if (comment_data.validity.RowIsValid(comment_row)) {
				auto comment_strings = UnifiedVectorFormat::GetData<string_t>(comment_data);
				comment = comment_strings[comment_row].GetData();
				comment_size = comment_strings[comment_row].GetSize();
			}
		}
	}

	// sequence1; NULL is an error. A reference into the vector: a string of up to 12 bytes is stored inside the
	// string_t, so a copy's GetData() would not outlive the copy.
	const string_t &Sequence1(idx_t row) const {
		auto seq1_row = seq1_data.sel->get_index(row);
		if (!seq1_data.validity.RowIsValid(seq1_row)) {
			ThrowNull("sequence1", row);
		}
		return UnifiedVectorFormat::GetData<string_t>(seq1_data)[seq1_row];
	}

	// Whether the row has a sequence2 (false without R2 columns).
	bool HasSequence2(idx_t row) const {
		return fdata.has_r2_columns && seq2_data.validity.RowIsValid(seq2_data.sel->get_index(row));
	}

	// sequence2, for a row HasSequence2 accepted. A reference into the vector, as Sequence1.
	const string_t &Sequence2(idx_t row) const {
		auto seq2_row = seq2_data.sel->get_index(row);
		D_ASSERT(fdata.has_r2_columns && seq2_data.validity.RowIsValid(seq2_row));
		return UnifiedVectorFormat::GetData<string_t>(seq2_data)[seq2_row];
	}

	// Records whether the row is paired (`paired`, as the writer decides it) and returns in `stream` where its R2
	// record goes. Returns false for a single-end row. A paired row with nowhere to put R2 (single-file output) is an
	// error.
	bool RouteR2(idx_t row, bool paired, SequenceBatchData &batch, SequenceStream &stream) const {
		if (!fdata.has_r2_columns) {
			return false;
		}
		if (!paired) {
			batch.saw_single = true;
			return false;
		}
		batch.saw_paired = true;
		if (!fdata.split_output && !fdata.interleave) {
			throw InvalidInputException(
			    "Record %s has paired-end data (sequence2 is set) but the output is a single file. Use the "
			    "{ORIENTATION} placeholder in the output path to write split R1/R2 files, or set INTERLEAVE=true to "
			    "interleave R1/R2 into one file.",
			    RecordName(row));
		}
		stream = fdata.split_output ? SequenceStream::R2 : SequenceStream::R1;
		return true;
	}

	// How a data error names the row's record: ReadIdName of its read_id; with ID_AS_SEQUENCE_INDEX and no read_id
	// (NULL, or no column), "sequence_index <n>", the id the record is written under (NULL_READ_ID_NAME when it has
	// neither).
	string RecordName(idx_t row) const;

	// The data error for a NULL in `column`, naming the row's record.
	[[noreturn]] void ThrowNull(const char *column, idx_t row) const {
		ThrowNullColumn(column, RecordName(row));
	}

private:
	// Whether the row has a read_id: false without a read_id column.
	bool HasReadId(idx_t row) const {
		return has_read_id_column && read_id_data.validity.RowIsValid(read_id_data.sel->get_index(row));
	}

	// The row's sequence_index (with ID_AS_SEQUENCE_INDEX only); false when it is NULL.
	bool SequenceIndex(idx_t row, int64_t &value) const {
		D_ASSERT(fdata.id_as_sequence_index); // else sequence_index_data was never set
		auto seq_idx_row = sequence_index_data.sel->get_index(row);
		if (!sequence_index_data.validity.RowIsValid(seq_idx_row)) {
			return false;
		}
		value = UnifiedVectorFormat::GetData<int64_t>(sequence_index_data)[seq_idx_row];
		return true;
	}

	const SequenceCopyBindData &fdata;
	UnifiedVectorFormat read_id_data, sequence_index_data, comment_data, seq1_data, seq2_data;
	bool has_read_id_column;
	bool has_comment;
	string id_buf; // a BIGINT/UUID read_id or a sequence_index as text
};

// FASTA and FASTQ differ only in how rows become records and records become text, which FORMAT supplies:
//   FORMAT::Record              one record's fields
//   Visit(chunk, batch, emit)   checks each row, calls emit(stream, record) for its records in output order, and
//                               sets batch.saw_paired / saw_single
//   Size(record)                the record's exact length as text
//   Write(stream, record)       appends the record's text; may raise a data error (FASTQ: a score past '~')
//   Check(record)               raises the data error Write would, without writing
// prepare_batch runs concurrently and may be handed another output file's global state (PARTITION_BY), so it reads only
// the bind data.
template <class FORMAT>
unique_ptr<PreparedBatchData> SequencePrepareBatch(ClientContext &context, FORMAT &format,
                                                   unique_ptr<ColumnDataCollection> collection) {
	auto batch = make_uniq<SequenceBatchData>();
	// Pass 1 checks every row and sizes each file's text. Data errors are raised in prepare_batch, on the preparing
	// thread: here, or by Write in pass 2.
	idx_t r1_size = 0;
	idx_t r2_size = 0;
	for (auto &chunk : collection->Chunks()) {
		format.Visit(chunk, *batch, [&](SequenceStream stream, const typename FORMAT::Record &record) {
			(stream == SequenceStream::R1 ? r1_size : r2_size) += format.Size(record);
		});
	}
	if (r1_size + r2_size > SEQUENCE_DEFER_FORMAT_BYTES) {
		// Write runs in flush_batch for this batch, so the errors it would raise are raised now.
		for (auto &chunk : collection->Chunks()) {
			format.Visit(chunk, *batch,
			             [&](SequenceStream, const typename FORMAT::Record &record) { format.Check(record); });
		}
		batch->deferred = std::move(collection);
		return std::move(batch);
	}
	// Pass 2 formats into buffers of exactly that size.
	auto &allocator = Allocator::Get(context);
	if (r1_size > 0) {
		batch->r1_data = allocator.Allocate(r1_size);
		batch->r1 = make_uniq<MemoryStream>(batch->r1_data.get(), r1_size);
	}
	if (r2_size > 0) {
		batch->r2_data = allocator.Allocate(r2_size);
		batch->r2 = make_uniq<MemoryStream>(batch->r2_data.get(), r2_size);
	}
	for (auto &chunk : collection->Chunks()) {
		format.Visit(chunk, *batch, [&](SequenceStream stream, const typename FORMAT::Record &record) {
			auto &out = stream == SequenceStream::R1 ? batch->r1 : batch->r2;
			D_ASSERT(out); // pass 1 gave this file's text a size, so it has a buffer
			format.Write(*out, record);
		});
	}
	// Size() and Write() must agree. Text longer than its size fails in WriteData; this catches text that is shorter.
	if ((batch->r1 && batch->r1->GetPosition() != r1_size) || (batch->r2 && batch->r2->GetPosition() != r2_size)) {
		throw InternalException("FASTA/FASTQ record text is shorter than its computed size");
	}
	return std::move(batch);
}

// flush_batch: writes the batch's text to the R1 and R2 files under the global lock. DuckDB calls it for one batch at a
// time per file, in input order when order is kept.
template <class FORMAT>
void SequenceFlushBatch(ClientContext &context, SequenceCopyGlobalState &gstate, SequenceBatchData &batch,
                        FORMAT &format) {
	lock_guard<mutex> glock(gstate.lock);
	if (batch.deferred) {
		FormatWriterState r1(context, DEFAULT_COPY_FLUSH_SIZE);
		FormatWriterState r2(context, DEFAULT_COPY_FLUSH_SIZE);
		for (auto &chunk : batch.deferred->Chunks()) {
			format.Visit(chunk, batch, [&](SequenceStream stream, const typename FORMAT::Record &record) {
				auto &writer = stream == SequenceStream::R1 ? r1 : r2;
				format.Write(*writer.stream, record);
				if (writer.stream->GetPosition() >= writer.flush_size) {
					WriteSequenceStream(gstate, stream, *writer.stream);
					writer.Reset();
				}
			});
		}
		WriteSequenceStream(gstate, SequenceStream::R1, *r1.stream);
		WriteSequenceStream(gstate, SequenceStream::R2, *r2.stream);
	} else {
		if (batch.r1) {
			WriteSequenceStream(gstate, SequenceStream::R1, *batch.r1);
		}
		if (batch.r2) {
			WriteSequenceStream(gstate, SequenceStream::R2, *batch.r2);
		}
	}
	gstate.saw_paired |= batch.saw_paired;
	gstate.saw_single |= batch.saw_single;
}

//===--------------------------------------------------------------------===//
// Registering FASTA and FASTQ
//===--------------------------------------------------------------------===//
// Each format is two registrations: the public one, through SequenceCopyFormatFunction (copy_format_common.hpp), and
// the writer, which differs between FASTA and FASTQ only in what this takes.

// The COPY format `writer_format` ("_miint_fasta"): the writer of format `name`, with its extension. The template
// parameter FORMAT is the one SequencePrepareBatch takes, and FORMAT::BindData what `bind` returns. Named directly,
// the writer writes without the default batch cap.
template <class FORMAT>
CopyFunction SequenceCopyWriterFunction(const char *name, const char *writer_format, copy_options_t options,
                                        copy_to_bind_t bind) {
	// The writer's callbacks read the bind data as both FORMAT::BindData and SequenceCopyBindData.
	static_assert(std::is_base_of<SequenceCopyBindData, typename FORMAT::BindData>::value,
	              "FORMAT::BindData must derive from SequenceCopyBindData");
	CopyFunction func(writer_format);
	func.copy_options = options;
	func.copy_to_bind = bind;
	func.copy_to_initialize_global = SequenceCopyInitializeGlobal;
	func.copy_to_finalize = SequenceCopyFinalize;
	func.execution_mode = SequenceCopyExecutionMode;
	// Reads only the bind data: see SequencePrepareBatch.
	func.prepare_batch = [](ClientContext &context, FunctionData &bind_data, GlobalFunctionData &,
	                        unique_ptr<ColumnDataCollection> rows) -> unique_ptr<PreparedBatchData> {
		FORMAT format(bind_data.Cast<typename FORMAT::BindData>());
		return SequencePrepareBatch(context, format, std::move(rows));
	};
	func.flush_batch = [](ClientContext &context, FunctionData &bind_data, GlobalFunctionData &gstate,
	                      PreparedBatchData &batch) {
		FORMAT format(bind_data.Cast<typename FORMAT::BindData>());
		SequenceFlushBatch(context, gstate.Cast<SequenceCopyGlobalState>(), batch.Cast<SequenceBatchData>(), format);
	};
	func.extension = name;
	return func;
}

} // namespace duckdb
