#pragma once

#include "duckdb/function/copy_function.hpp"
#include "duckdb/common/file_system.hpp"
#include "duckdb/common/serializer/buffered_file_writer.hpp"
#include "duckdb/common/serializer/memory_stream.hpp"
#include "duckdb/common/enums/file_compression_type.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/common/vector/list_vector.hpp"
#include "duckdb/common/types/column/column_data_collection.hpp"
#include "duckdb/planner/bound_statement.hpp"
// ResolveSequenceRecordId is header-inline (hot path) so it needs the id codec,
// UUID::ToString, AllowedIdTypeList, exception types, and UnifiedVectorFormat --
// id_column_utils.hpp transitively provides all of them.
#include "id_column_utils.hpp"
#include "copy_option_parsing.hpp"

// htslib's BGZF handle; defined in <htslib/bgzf.h>, only included in the .cpp.
struct BGZF;
// htslib's file, header and BAM record (<htslib/sam.h>), for the BAM record writers below; only included in the .cpp.
struct htsFile;
struct sam_hdr_t;
struct bam1_t;

namespace duckdb {

class Binder;
class CopyStatement;

//===--------------------------------------------------------------------===//
// Constants
//===--------------------------------------------------------------------===//
constexpr idx_t DEFAULT_COPY_FLUSH_SIZE = 1024 * 1024; // 1MB default buffer size
// The batch cap SequenceCopyPlan adds when the statement gives none (ROW_GROUP_SIZE,
// ROW_GROUP_SIZE_BYTES). DuckDB flushes a batch once it holds at least this many rows, or once it reaches this many
// bytes; only the byte cap cuts an input chunk. The bytes bound the memory a batch of long records takes; the rows
// gather small input chunks. 8 MB rather than more: with order kept one thread copies, formats and writes every batch,
// and FORMAT FASTA of a genome set from 2-record Parquet files ran 7% slower with 64 MB batches than with 8 MB ones (8
// threads, three runs each, spread 3%); Revio HiFi reads agreed. Smaller batches also hold less memory.
constexpr idx_t SEQUENCE_DEFAULT_BATCH_ROWS = 64;
constexpr const char *SEQUENCE_DEFAULT_BATCH_BYTES = "8MB";
// A batch whose output is larger than this is formatted in flush_batch and written out each time
// DEFAULT_COPY_FLUSH_SIZE has gathered, rather than formatted into one buffer when it is prepared: that buffer would
// sit outside DuckDB's memory_limit. A record larger than DEFAULT_COPY_FLUSH_SIZE is still held whole. FASTA/FASTQ
// defer the whole batch; the writers on RecordPrepareBatch keep the records that fit and defer the rest.
constexpr idx_t SEQUENCE_DEFER_FORMAT_BYTES = 64ULL * 1024 * 1024;

//===--------------------------------------------------------------------===//
// File Handle Wrapper (handles both compressed and uncompressed)
//===--------------------------------------------------------------------===//
class CopyFileHandle {
public:
	// compression_threads > 1 enables htslib bgzf multithreaded compression for
	// LOCAL gzip output (bgzf is gzip-compatible and bgzf_mt preserves block
	// order). Uncompressed output and remote (scheme://) gzip targets keep the
	// BufferedFileWriter path. compression_level applies to local gzip output only; it has no
	// default, so no caller silently gets a level it did not choose.
	CopyFileHandle(FileSystem &fs, const string &path, FileCompressionType compression, int compression_threads,
	               int compression_level);
	~CopyFileHandle();

	void Write(const_data_ptr_t data, idx_t size);
	void WriteString(const string &data);
	void Close();

private:
	// Exactly one is active for the handle's lifetime: bgzf_file for local gzip (htslib bgzf),
	// file_writer for uncompressed output and the remote-gzip fallback.
	unique_ptr<BufferedFileWriter> file_writer;
	struct ::BGZF *bgzf_file = nullptr;
};

//===--------------------------------------------------------------------===//
// Format Writer State (a buffer written out every flush_size bytes)
//===--------------------------------------------------------------------===//
struct FormatWriterState {
	FormatWriterState(ClientContext &context, idx_t flush_size);
	~FormatWriterState();

	void Reset();

	idx_t flush_size;
	unique_ptr<MemoryStream> stream;
};

//===--------------------------------------------------------------------===//
// Common Helper Functions
//===--------------------------------------------------------------------===//
// COMPRESSION for the formats that write text: the value given, or, with none (a NULL compression_param),
// gzip for a path ending in .gz. A format whose COMPRESSION takes other values checks its own.
FileCompressionType DetectCompressionType(const string &file_path, const Value &compression_param);
// Whether a COMPRESSION value names gzip: 'gzip' or 'gz', in any case.
bool IsGzipCompressionName(const string &name);
// A COMPRESSION value of a format that writes gzip or nothing: true for 'gzip' or 'gz', false for 'none' or
// 'uncompressed', in any case; any other value is refused.
bool CompressionValueIsGzip(const Value &compression);

//! Files DuckDB names itself (PARTITION_BY, PER_THREAD_OUTPUT) end in .gz when the output is gzip, as DuckDB's CSV
//! writer names its own; an extension that already ends in .gz is kept.
void AddGzipFileExtension(CopyFunctionBindInput &input, FileCompressionType compression);

//! COMPRESSION_LEVEL for output written through CopyFileHandle. Refused where it would be ignored:
//! uncompressed output, and remote targets, which DuckDB's gzip writer compresses at its own level.
int GzipCompressionLevel(const vector<Value> &values, FileCompressionType compression, const string &file_path);

// Resolve a read_id cell to (out_ptr, out_size), dispatching on the SQL type
// captured at bind (VARCHAR / BIGINT / UUID). VARCHAR is zero-copy into the DuckDB
// string heap; BIGINT/UUID are stringified into `buf` (a caller-owned buffer reused
// across rows). The caller is responsible for NULL handling before calling. Shared
// by every writer that takes a read_id, so id-type support lives in one place. Inline: this
// is on the per-record write path, so the VARCHAR fast path stays call-free.
inline void ResolveSequenceRecordId(const UnifiedVectorFormat &read_id_data, idx_t row, const LogicalType &read_id_type,
                                    string &buf, const char *&out_ptr, idx_t &out_size) {
	auto idx = read_id_data.sel->get_index(row);
	switch (read_id_type.id()) {
	case LogicalTypeId::VARCHAR: {
		// Zero-copy: point directly into the DuckDB string heap (hot path).
		auto data = UnifiedVectorFormat::GetData<string_t>(read_id_data);
		out_ptr = data[idx].GetData();
		out_size = data[idx].GetSize();
		return;
	}
	case LogicalTypeId::BIGINT: {
		auto data = UnifiedVectorFormat::GetData<int64_t>(read_id_data);
		buf = ::miint::FormatIdFromInt64(data[idx]);
		out_ptr = buf.data();
		out_size = buf.size();
		return;
	}
	case LogicalTypeId::UUID: {
		auto data = UnifiedVectorFormat::GetData<hugeint_t>(read_id_data);
		buf = UUID::ToString(data[idx]);
		out_ptr = buf.data();
		out_size = buf.size();
		return;
	}
	default:
		// Bind validates the type via IsAllowedIdType, so this is unreachable.
		throw InternalException("ResolveSequenceRecordId: unsupported read_id type '%s' (must be %s)",
		                        read_id_type.ToString(), AllowedIdTypeList());
	}
}

//===--------------------------------------------------------------------===//
// Sequence Copy on DuckDB's Batch API
//===--------------------------------------------------------------------===//
// Each format here is two registrations: the public one ("fasta") declares the options, the extension and a plan
// callback, SequenceCopyPlan, which rebinds the statement as the writer ("_miint_fasta"). See
// docs/internals/architecture.md, "Record writers on DuckDB's batch API". FASTA/FASTQ's batch data and prepare/flush
// are in copy_fastx_common.hpp; RecordPrepareBatch and RecordFlushBatch, for the other writers, follow under "Record
// Writers".

// REGULAR when insertion order is kept, PARALLEL when it is not; never BATCH (see the architecture notes).
CopyFunctionExecutionMode SequenceCopyExecutionMode(bool preserve_insertion_order, bool supports_batch_index);

// The public registration's plan callback: adds ROW_GROUP_SIZE and ROW_GROUP_SIZE_BYTES where absent, binds the
// statement as `writer_format`, and turns insertion order off unless the query has an ORDER BY or the COPY gives
// PRESERVE_ORDER.
BoundStatement SequenceCopyPlan(Binder &binder, CopyStatement &stmt, const string &writer_format);

// The public registration of COPY format `name` ("fasta"): the options, `plan` (which calls SequenceCopyPlan to rebind
// the statement as the writer) and `extension`, which ends the names of the files EXPORT DATABASE writes.
CopyFunction SequenceCopyFormatFunction(const char *name, const char *extension, copy_options_t options,
                                        copy_to_plan_t plan);

// How a data error names a record by its read_id: "read_id '<id>'", or NULL_READ_ID_NAME for a NULL one (SAM writes it
// as '*', which is also a name a user can give).
static constexpr const char *NULL_READ_ID_NAME = "read_id NULL";
inline string ReadIdName(const string &read_id) {
	return "read_id '" + read_id + "'";
}

// The same for row `row` of a read_id column.
inline string ReadIdName(const UnifiedVectorFormat &read_id_data, idx_t row, const LogicalType &read_id_type) {
	if (!read_id_data.validity.RowIsValid(read_id_data.sel->get_index(row))) {
		return NULL_READ_ID_NAME;
	}
	string buf;
	const char *ptr;
	idx_t size;
	ResolveSequenceRecordId(read_id_data, row, read_id_type, buf, ptr, size);
	return ReadIdName(string(ptr, size));
}

// The data error for a NULL read_id where the record is written under it (FASTA/FASTQ without ID_AS_SEQUENCE_INDEX,
// UBAM).
[[noreturn]] inline void ThrowNullReadId() {
	throw InvalidInputException("NULL value in read_id column");
}

// The data error for a NULL in `column`, naming the record as `record` (ReadIdName, unless the writer names it by
// another id).
[[noreturn]] inline void ThrowNullColumn(const char *column, const string &record) {
	throw InvalidInputException("NULL value in %s column (%s)", column, record);
}

// A UTINYINT[] quality column of one chunk: raw Phred scores, one per base, none NULL.
struct QualColumn {
	UnifiedVectorFormat data;
	const uint8_t *scores = nullptr;
	const ValidityMask *score_validity = nullptr;
	// Whether any score in the chunk is NULL, found 64 scores at a time; only then are a read's scores checked.
	bool has_null_score = false;

	void Init(Vector &quals) {
		quals.ToUnifiedFormat(data);
		auto &child = ListVector::GetChildMutable(quals);
		scores = FlatVector::GetData<uint8_t>(child);
		score_validity = &FlatVector::Validity(child);
		has_null_score = !score_validity->CheckAllValid(ListVector::GetListSize(quals));
	}

	// The scores of row `qual_row` (a list cell that is not NULL), checked against a sequence of `seq_size` bases: one
	// score per base, and none NULL. Errors name `column` and the read, `record()` (as ThrowNullColumn's `record`),
	// called only for an error; `suffix` follows the read in the length error (" (R2)" for FASTQ's mate).
	template <class RECORD>
	const list_entry_t &Check(idx_t qual_row, idx_t seq_size, const char *column, const char *suffix,
	                          RECORD &&record) const {
		auto &entry = UnifiedVectorFormat::GetData<list_entry_t>(data)[qual_row];
		if (entry.length != seq_size) {
			throw InvalidInputException("Quality score length (%llu) does not match sequence length (%llu) for %s%s",
			                            entry.length, seq_size, record(), suffix);
		}
		if (has_null_score) {
			for (idx_t k = 0; k < entry.length; k++) {
				if (!score_validity->RowIsValid(entry.offset + k)) {
					throw InvalidInputException("NULL quality score in %s (%s)", column, record());
				}
			}
		}
		return entry;
	}
};

//===--------------------------------------------------------------------===//
// One-Stream Record Writers on DuckDB's Batch API
//===--------------------------------------------------------------------===//
// These writers write one stream of records, each built from one row. A record's size is known only once it is
// built, so a batch's records are kept as they are built, up to SEQUENCE_DEFER_FORMAT_BYTES; the rows after that are
// built again in flush_batch. DuckDB caps a batch by its input rows, and SEQUENCE_DATA's reads are not part of them,
// so a batch of small SAM/BAM rows can make records of any size.

// A batch's records in output order, each starting on an 8-byte boundary (a BAM record's fields are read as integers).
// Kept in blocks, so a record never moves once built.
class RecordBuffer {
public:
	explicit RecordBuffer(Allocator &allocator_p) : allocator(allocator_p) {
	}

	// Room for the next record, of `size` bytes, valid until the buffer is next changed.
	data_ptr_t Reserve(idx_t size);
	// Drops the last record.
	void PopBack();
	// Drops every record and frees their memory.
	void Clear();

	// The records' bytes, not counting the padding between them.
	idx_t Size() const {
		return size;
	}
	idx_t Count() const {
		return records.size();
	}

	// Calls `fun(data, size)` for each record, in order.
	template <class FUN>
	void ForEach(FUN &&fun) const {
		for (auto &record : records) {
			fun(const_data_ptr_t(blocks[record.block].data.get() + record.offset), record.size);
		}
	}

private:
	struct Block {
		AllocatedData data;
		idx_t used;
	};
	struct Record {
		idx_t block;
		idx_t offset;
		idx_t size;
	};

	Allocator &allocator;
	vector<Block> blocks;
	vector<Record> records;
	idx_t size = 0;
};

// A batch as prepare_batch leaves it for flush_batch: the records built, and, when they would have passed
// SEQUENCE_DEFER_FORMAT_BYTES, the batch's rows, of which those from `deferred_from` on are still to be built.
struct RecordBatchData : public PreparedBatchData {
	explicit RecordBatchData(Allocator &allocator) : records(allocator) {
	}

	RecordBuffer records;
	unique_ptr<ColumnDataCollection> deferred;
	idx_t deferred_from = 0; // a row index across the collection's chunks
};

// A failed write or close of a SAM, BAM or uBAM file, naming the format, the file and the call. Callers clear errno
// before the call, so a reason is given only when the call set one; a write on htslib's own threads sets none on this
// one.
[[noreturn]] void ThrowCopyWriteFailed(const char *format, const string &file_path, const char *call);

// The longest read name a BAM record holds: l_read_name is one byte, and counts the terminating NUL. SAM text holds no
// more.
constexpr idx_t BAM_MAX_READ_NAME_BYTES = 254;

// Refuses a read name a BAM record cannot hold as given: an empty one, which htslib's bam_set1 writes as '*', and one
// longer than BAM_MAX_READ_NAME_BYTES, which it refuses without saying why (this names the read).
inline void CheckBAMReadName(const char *name, idx_t size) {
	if (size == 0) {
		throw InvalidInputException("Column 'read_id' is empty, and a BAM record cannot hold an empty name");
	}
	if (size > BAM_MAX_READ_NAME_BYTES) {
		throw InvalidInputException("Column 'read_id' is %llu bytes for %s, past %llu, the longest a BAM record holds",
		                            size, ReadIdName(string(name, size)), BAM_MAX_READ_NAME_BYTES);
	}
}

// BAM and UBAM store a record as its bam1_t's core, then its data, which starts on the 8-byte boundary a RecordBuffer
// gives the record.
void StoreBAMRecord(const bam1_t &record, RecordBuffer &out);

// Writes a record StoreBAMRecord stored, through sam_write1 itself on a bam1_t over the stored bytes: htslib has no
// call that serializes a bam1_t to bytes, and bam_write1 ends a BGZF block before a record that does not fit, so the
// bytes are those of writing each record with sam_write1, whatever the batches. A failure names `format` and
// `file_path`. Caller holds the file's lock.
void WriteBAMRecord(htsFile *fp, const sam_hdr_t *header, const_data_ptr_t data, idx_t size, const char *format,
                    const string &file_path);

// Closes a SAM, BAM or UBAM file the COPY wrote, which the caller has released, and fails the COPY when the close
// fails, naming `format` and `file_path` (why a writer checks sam_close: embedded-tools.md, htslib). Caller holds the
// file's lock.
void CloseSAMCopyFile(htsFile *fp, const char *format, const string &file_path);

// What a writer supplies, ENCODER:
//   SetChunk(chunk)      the chunk the next rows are in
//   Encode(row, out)     checks the row and appends its record to `out` (out.Reserve); raises its data errors
//   Check(row)           raises the data errors Encode would, without building the record's bytes
// The encoder reads only what is the same for every output file (architecture.md, "Record writers on DuckDB's batch
// API", Invariants).
template <class ENCODER>
unique_ptr<PreparedBatchData> RecordPrepareBatch(ClientContext &context, ENCODER &encoder,
                                                 unique_ptr<ColumnDataCollection> rows) {
	auto batch = make_uniq<RecordBatchData>(Allocator::Get(context));
	bool deferring = false;
	idx_t row_index = 0;
	for (auto &chunk : rows->Chunks()) {
		encoder.SetChunk(chunk);
		for (idx_t row = 0; row < chunk.size(); row++, row_index++) {
			if (deferring) {
				// Built in flush_batch, so its errors are raised now.
				encoder.Check(row);
				continue;
			}
			encoder.Encode(row, batch->records);
			if (batch->records.Size() > SEQUENCE_DEFER_FORMAT_BYTES) {
				// Keep what fits: this record and the rest of the batch are built in flush_batch.
				batch->records.PopBack();
				batch->deferred_from = row_index;
				deferring = true;
			}
		}
	}
	if (deferring) {
		batch->deferred = std::move(rows);
	}
	return std::move(batch);
}

// flush_batch: hands `write(data, size)` each record in order. The kept ones first; then the deferred rows, built again
// by the ENCODER `make_encoder()` returns, called only for a batch that has them, and handed over each time
// DEFAULT_COPY_FLUSH_SIZE has gathered (a record larger than that is held whole).
template <class MAKE_ENCODER, class WRITE>
void RecordFlushBatch(ClientContext &context, RecordBatchData &batch, MAKE_ENCODER &&make_encoder, WRITE &&write) {
	batch.records.ForEach(write);
	if (!batch.deferred) {
		return;
	}
	auto encoder = make_encoder();
	RecordBuffer pending(Allocator::Get(context));
	idx_t row_index = 0;
	for (auto &chunk : batch.deferred->Chunks()) {
		if (row_index + chunk.size() <= batch.deferred_from) {
			row_index += chunk.size();
			continue;
		}
		encoder.SetChunk(chunk);
		for (idx_t row = 0; row < chunk.size(); row++, row_index++) {
			if (row_index < batch.deferred_from) {
				continue;
			}
			encoder.Encode(row, pending);
			if (pending.Size() >= DEFAULT_COPY_FLUSH_SIZE) {
				pending.ForEach(write);
				pending.Clear();
			}
		}
	}
	pending.ForEach(write);
}

} // namespace duckdb
