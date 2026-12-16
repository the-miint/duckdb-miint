#include "copy_fastq.hpp"
#include "copy_fastx_common.hpp"
#include "id_column_utils.hpp"
#include "fastq_encoder.hpp"
#include "QualScore.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/file_system.hpp"
#include "duckdb/common/vector_operations/generic_executor.hpp"
#include "duckdb/function/copy_function.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/common/vector/list_vector.hpp"
#include "duckdb/planner/binder.hpp"
#include <sstream>

namespace duckdb {

//===--------------------------------------------------------------------===//
// Bind Data
//===--------------------------------------------------------------------===//
struct FastqCopyBindData : public SequenceCopyBindData {
	uint8_t qual_offset = 33; // FASTQ-specific: quality score offset

	unique_ptr<FunctionData> Copy() const override {
		auto result = make_uniq<FastqCopyBindData>();
		// Copy base class fields
		result->interleave = interleave;
		result->id_as_sequence_index = id_as_sequence_index;
		result->include_comment = include_comment;
		result->compression = compression;
		result->compression_level = compression_level;
		result->file_path = file_path;
		result->has_r2_columns = has_r2_columns;
		result->split_output = split_output;
		result->names = names;
		result->indices = indices;
		result->read_id_type = read_id_type;
		// Copy FASTQ-specific field
		result->qual_offset = qual_offset;
		return result;
	}

	bool Equals(const FunctionData &other_p) const override {
		auto &other = other_p.Cast<FastqCopyBindData>();
		return interleave == other.interleave && id_as_sequence_index == other.id_as_sequence_index &&
		       include_comment == other.include_comment && qual_offset == other.qual_offset &&
		       compression == other.compression && compression_level == other.compression_level &&
		       file_path == other.file_path && has_r2_columns == other.has_r2_columns &&
		       split_output == other.split_output && names == other.names && read_id_type == other.read_id_type;
	}
};

//===--------------------------------------------------------------------===//
// Bind
//===--------------------------------------------------------------------===//
static unique_ptr<FunctionData> FastqCopyBind(ClientContext &context, CopyFunctionBindInput &input,
                                              const vector<Identifier> &names, const vector<LogicalType> &sql_types) {
	auto result = make_uniq<FastqCopyBindData>();
	result->file_path = input.info.file_path;
	result->names = IdentifiersToStrings(names);

	// Detect and store column indices (computed once at bind time)
	result->indices.FindIndices(IdentifiersToStrings(names));

	bool has_sequence1 = result->indices.sequence1_idx != DConstants::INVALID_INDEX;
	bool has_sequence2 = result->indices.sequence2_idx != DConstants::INVALID_INDEX;
	bool has_read_id = result->indices.read_id_idx != DConstants::INVALID_INDEX;
	bool has_qual1 = result->indices.qual1_idx != DConstants::INVALID_INDEX;
	bool has_qual2 = result->indices.qual2_idx != DConstants::INVALID_INDEX;
	bool has_sequence_index = result->indices.sequence_index_idx != DConstants::INVALID_INDEX;

	if (!has_qual1) {
		throw BinderException("COPY FORMAT FASTQ requires 'qual1' column");
	}

	// Column presence only; whether each record is actually paired is decided per-row at write
	// time from R2 NULL-ness (read_fastx always emits sequence2/qual2, NULL for single-end).
	result->has_r2_columns = has_sequence2 && has_qual2;

	// Parse common parameters
	CommonCopyParameters common_params;

	Value qual_offset_param;

	for (auto &option : input.info.options) {
		if (option.first == "qual_offset") {
			qual_offset_param = option.second[0];
		}
	}

	common_params.ParseFromOptions(input.info.options, result->file_path);

	result->interleave = common_params.interleave;
	result->id_as_sequence_index = common_params.id_as_sequence_index;
	result->include_comment = common_params.include_comment;
	result->compression = common_params.compression;
	AddGzipFileExtension(input, result->compression);
	result->compression_level = common_params.compression_level;

	// read_id is required unless ID_AS_SEQUENCE_INDEX names the records. It may be VARCHAR, BIGINT, or UUID (mirrors
	// COPY FORMAT SAM); ValidateSequenceColumnTypes says why types are checked at bind.
	ValidateRequiredColumns(has_read_id, has_sequence1, result->id_as_sequence_index, "FASTQ");
	if (has_read_id) {
		if (!IsAllowedIdType(sql_types[result->indices.read_id_idx])) {
			throw BinderException("Column 'read_id' must be %s", AllowedIdTypeList());
		}
		result->read_id_type = sql_types[result->indices.read_id_idx];
	}

	// {ORIENTATION} in the path => split R1/R2 files; otherwise a single (optionally interleaved) file.
	ResolveOutputMode(result->file_path, result->interleave, result->split_output);

	// Validate sequence_index parameter
	ValidateSequenceIndexParameter(result->id_as_sequence_index, has_sequence_index);

	ValidateSequenceColumnTypes(result->indices, sql_types, /*validate_quals=*/true,
	                            /*validate_comment=*/result->include_comment,
	                            /*validate_sequence_index=*/result->id_as_sequence_index);

	// Parse FASTQ-specific qual_offset parameter
	if (!qual_offset_param.IsNull()) {
		int64_t offset = qual_offset_param.GetValue<int64_t>();
		if (offset != 33 && offset != 64) {
			throw BinderException("QUAL_OFFSET must be 33 or 64");
		}
		result->qual_offset = static_cast<uint8_t>(offset);
	}

	return result;
}

//===--------------------------------------------------------------------===//
// Batch API (SequencePrepareBatch / SequenceFlushBatch)
//===--------------------------------------------------------------------===//
struct FastqRecord {
	const char *id;
	idx_t id_size;
	const char *comment;
	idx_t comment_size;
	const char *seq;
	idx_t seq_size;
	const uint8_t *qual;
	idx_t qual_size;
	// For a quality error, which Write and Check find: the record's row and whether it is the mate.
	const SequenceChunkReader *reader;
	idx_t row;
	bool r2;
};

// The FORMAT of SequencePrepareBatch for FASTQ: a row's R1 record, then its R2 record when sequence2 and qual2 are set.
class FastqBatchFormat {
public:
	using BindData = FastqCopyBindData;
	using Record = FastqRecord;

	explicit FastqBatchFormat(const FastqCopyBindData &fdata_p) : fdata(fdata_p), encoder(fdata_p.qual_offset) {
	}

	template <class EMIT>
	void Visit(DataChunk &input, SequenceBatchData &batch, EMIT &&emit) {
		auto &indices = fdata.indices;
		SequenceChunkReader reader(fdata, input);
		QualColumn qual1, qual2;
		qual1.Init(input.data[indices.qual1_idx]);
		if (fdata.has_r2_columns) {
			qual2.Init(input.data[indices.qual2_idx]);
		}

		for (idx_t row = 0; row < input.size(); row++) {
			FastqRecord record;
			reader.Header(row, record.id, record.id_size, record.comment, record.comment_size);
			const auto &seq1 = reader.Sequence1(row);
			auto qual1_row = qual1.data.sel->get_index(row);
			if (!qual1.data.validity.RowIsValid(qual1_row)) {
				reader.ThrowNull("qual1", row);
			}
			SetRead(record, seq1, qual1, qual1_row, reader, row, false);
			emit(SequenceStream::R1, record);

			// A record is paired iff sequence2 and qual2 are both non-NULL; exactly one NULL is malformed.
			const bool paired = reader.HasSequence2(row);
			if (fdata.has_r2_columns) {
				auto qual2_row = qual2.data.sel->get_index(row);
				if (paired != qual2.data.validity.RowIsValid(qual2_row)) {
					throw InvalidInputException(
					    "%s: sequence2 and qual2 must both be set (paired-end) or both be NULL (single-end)",
					    reader.RecordName(row));
				}
				if (paired) {
					SetRead(record, reader.Sequence2(row), qual2, qual2_row, reader, row, true);
				}
			}
			SequenceStream r2_stream;
			if (!reader.RouteR2(row, paired, batch, r2_stream)) {
				continue;
			}
			emit(r2_stream, record);
		}
	}

	// What FastqEncoder::Encode writes: "@" id [" " comment] "\n" sequence "\n+\n" qualities "\n".
	idx_t Size(const FastqRecord &record) const {
		return 1 + record.id_size + (record.comment_size > 0 ? 1 + record.comment_size : 0) + 1 + record.seq_size + 3 +
		       record.qual_size + 1;
	}

	void Write(MemoryStream &stream, const FastqRecord &record) {
		// The sink wraps WriteData so the encoder remains DuckDB-free (its unit tests link against the header alone).
		Encode(record,
		       [&stream](const char *data, std::size_t size) { stream.WriteData(const_data_ptr_cast(data), size); });
	}

	// For a batch formatted only when it is written: raises now, while the batch is prepared, the error Write would.
	void Check(const FastqRecord &record) {
		Encode(record, [](const char *, std::size_t) {});
	}

private:
	// The encoder refuses a score that would encode past '~'; the error then names the record.
	void Encode(const FastqRecord &record, const FastqEncoder::Sink &sink) {
		try {
			encoder.Encode(sink, record.id, record.id_size, record.comment, record.comment_size, record.seq,
			               record.seq_size, record.qual, record.qual_size);
		} catch (const Exception &) {
			throw; // DuckDB's own, such as a full stream: not about the data
		} catch (const std::runtime_error &e) {
			throw InvalidInputException("%s for %s%s", e.what(), record.reader->RecordName(record.row),
			                            record.r2 ? " (R2)" : "");
		}
	}

	// Points the record at a read's sequence (a string_t in the vector, which must outlive the record) and its
	// qualities (one row of a UTINYINT[] column), and checks them: one score per base and no NULL score. Errors name
	// the row's record (RecordName), and R2 for the mate.
	void SetRead(FastqRecord &record, const string_t &seq, const QualColumn &quals, idx_t qual_row,
	             const SequenceChunkReader &reader, idx_t row, bool r2) const {
		record.seq = seq.GetData();
		record.seq_size = seq.GetSize();
		auto &entry = quals.Check(qual_row, record.seq_size, r2 ? "qual2" : "qual1", r2 ? " (R2)" : "",
		                          [&]() { return reader.RecordName(row); });
		record.qual = quals.scores + entry.offset;
		record.qual_size = entry.length;
		record.reader = &reader;
		record.row = row;
		record.r2 = r2;
	}

	const FastqCopyBindData &fdata;
	FastqEncoder encoder; // reuses its quality buffer across records
};

//===--------------------------------------------------------------------===//
// Register Function
//===--------------------------------------------------------------------===//
static constexpr const char *FASTQ_WRITER_FORMAT = "_miint_fastq";

static void FastqCopyOptions(ClientContext &context, CopyOptionsInput &input) {
	DeclareSequenceCopyOptions(input);
	DeclareCopyOption(input, "qual_offset", LogicalType::BIGINT);
}

static BoundStatement FastqCopyPlan(Binder &binder, CopyStatement &stmt) {
	return SequenceCopyPlan(binder, stmt, FASTQ_WRITER_FORMAT);
}

CopyFunction CopyFastqFunction::GetFunction() {
	return SequenceCopyFormatFunction("fastq", "fastq", FastqCopyOptions, FastqCopyPlan);
}

void CopyFastqFunction::Register(ExtensionLoader &loader) {
	loader.RegisterFunction(GetFunction());
	loader.RegisterFunction(
	    SequenceCopyWriterFunction<FastqBatchFormat>("fastq", FASTQ_WRITER_FORMAT, FastqCopyOptions, FastqCopyBind));
}

} // namespace duckdb
