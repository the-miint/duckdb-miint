#include "copy_format_common.hpp"
#include "remote_file_helper.hpp"
#include "bgzf_write_mode.hpp"
#include "duckdb/common/exception.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/common/numeric_utils.hpp"
#include "duckdb/parser/statement/copy_statement.hpp"
#include "duckdb/planner/binder.hpp"
#include "duckdb/planner/operator/logical_copy_to_file.hpp"
#include "duckdb/planner/operator/logical_cte.hpp"
#include "duckdb/planner/operator/logical_cteref.hpp"

#include <htslib-1.22.1/htslib/bgzf.h>
#include <htslib-1.22.1/htslib/sam.h>
#include <cerrno>
#include <cstring>

namespace duckdb {

//===--------------------------------------------------------------------===//
// FormatWriterState Implementation
//===--------------------------------------------------------------------===//
FormatWriterState::FormatWriterState(ClientContext &context, idx_t flush_size_p) : flush_size(flush_size_p) {
	stream = make_uniq<MemoryStream>();
}

FormatWriterState::~FormatWriterState() {
	// MemoryStream auto-cleans
}

void FormatWriterState::Reset() {
	stream->Rewind();
}

//===--------------------------------------------------------------------===//
// CopyFileHandle Implementation
//===--------------------------------------------------------------------===//
CopyFileHandle::CopyFileHandle(FileSystem &fs, const string &path, FileCompressionType compression_p,
                               int compression_threads, int compression_level) {
	// Local gzip output goes through htslib bgzf: it is gzip-compatible (reads back through any gzip
	// reader, including read_fastx) and bgzf_mt parallelizes deflate while emitting blocks in order,
	// so a single-threaded in-order feed still produces a deterministically-ordered file. DuckDB's
	// own gzip writer is single-threaded, which is the bottleneck this avoids. Remote targets (and every
	// target in WASM) keep the BufferedFileWriter path: htslib's hFILE cannot open DuckDB's virtual
	// filesystem, and we use the same RemoteFileHelper::ReadThroughFileSystem test the reader
	// (read_fastx) uses so writer and reader agree on what counts as local.
	if (compression_p == FileCompressionType::GZIP && !miint::RemoteFileHelper::ReadThroughFileSystem(path)) {
		// BgzfWriteMode picks "wx<level>" for regular files (atomic no-clobber/no-TOCTOU, the
		// FILE_CREATE_NEW contract) and "w<level>" for stdout / pipes / devices, which always exist and
		// would otherwise fail O_EXCL with EEXIST. bgzf_open maps "-" (and /dev/stdout) to stdout.
		errno = 0;
		bgzf_file = bgzf_open(path.c_str(), miint::BgzfWriteMode(path, compression_level).c_str());
		if (!bgzf_file) {
			if (errno == EEXIST) {
				throw IOException("Failed to open \"%s\" for writing: file already exists", path);
			}
			throw IOException("Failed to open \"%s\" for bgzf writing", path);
		}
#ifndef __EMSCRIPTEN__
		// Not in wasm, where a thread is a Web Worker that may not start while the thread that asked
		// for it waits on it.
		if (compression_threads > 1) {
			// 256 sub-blocks per thread batch is htslib's typical default. Best-effort: on failure
			// bgzf transparently falls back to single-threaded compression.
			bgzf_mt(bgzf_file, compression_threads, 256);
		}
#endif
		return;
	}

	auto flags =
	    FileFlags::FILE_FLAGS_WRITE | FileFlags::FILE_FLAGS_FILE_CREATE_NEW | FileLockType::WRITE_LOCK | compression_p;

	// BufferedFileWriter handles both file opening and buffering
	file_writer = make_uniq<BufferedFileWriter>(fs, path, flags);
}

CopyFileHandle::~CopyFileHandle() {
	// Never let a flush error escape a destructor; Finalize calls Close() explicitly
	// for the error-reporting path.
	try {
		Close();
	} catch (...) { // NOLINT: destructor must not throw
	}
}

void CopyFileHandle::Write(const_data_ptr_t data, idx_t size) {
	if (bgzf_file) {
		auto written = bgzf_write(bgzf_file, data, size);
		if (written < 0 || static_cast<idx_t>(written) != size) {
			throw IOException("bgzf_write failed (wrote %lld of %llu bytes)", static_cast<long long>(written),
			                  static_cast<unsigned long long>(size));
		}
		return;
	}
	if (file_writer) {
		file_writer->WriteData(data, size);
	}
}

void CopyFileHandle::WriteString(const string &data) {
	Write(const_data_ptr_cast(data.c_str()), data.size());
}

void CopyFileHandle::Close() {
	if (bgzf_file) {
		auto ret = bgzf_close(bgzf_file); // flushes pending blocks + writes BGZF EOF
		bgzf_file = nullptr;
		if (ret < 0) {
			throw IOException("bgzf_close failed");
		}
		return;
	}
	if (file_writer) {
		file_writer->Close();
		file_writer.reset();
	}
}

//===--------------------------------------------------------------------===//
// Common Helper Functions
//===--------------------------------------------------------------------===//
bool IsGzipCompressionName(const string &name) {
	return StringUtil::CIEquals(name, "gzip") || StringUtil::CIEquals(name, "gz");
}

bool CompressionValueIsGzip(const Value &compression) {
	auto name = compression.ToString();
	if (IsGzipCompressionName(name)) {
		return true;
	}
	if (StringUtil::CIEquals(name, "none") || StringUtil::CIEquals(name, "uncompressed")) {
		return false;
	}
	throw BinderException("COMPRESSION must be 'gzip', 'gz', 'none' or 'uncompressed', got '%s'", name);
}

FileCompressionType DetectCompressionType(const string &file_path, const Value &compression_param) {
	// Explicit parameter takes precedence
	if (!compression_param.IsNull()) {
		string comp_str = StringUtil::Lower(compression_param.ToString());
		if (comp_str == "zstd" || comp_str == "zst") {
			// TODO: zstd support temporarily disabled due to unicode encoding issues during read-back
			throw NotImplementedException("zstd compression is temporarily disabled for FASTX/SAM formats. "
			                              "Please use gzip compression instead. "
			                              "zstd support will be re-enabled in a future release.");
		}
		return CompressionValueIsGzip(compression_param) ? FileCompressionType::GZIP
		                                                 : FileCompressionType::UNCOMPRESSED;
	}

	// Auto-detect from extension
	if (file_path.size() >= 3 && file_path.substr(file_path.size() - 3) == ".gz") {
		return FileCompressionType::GZIP;
	}
	if (file_path.size() >= 4 && file_path.substr(file_path.size() - 4) == ".zst") {
		// TODO: zstd support temporarily disabled due to unicode encoding issues during read-back
		throw NotImplementedException(
		    "zstd compression (.zst extension) is temporarily disabled for FASTX/SAM formats. "
		    "Please use .gz extension or COMPRESSION='gzip' instead. "
		    "zstd support will be re-enabled in a future release.");
	}

	return FileCompressionType::UNCOMPRESSED;
}

void AddGzipFileExtension(CopyFunctionBindInput &input, FileCompressionType compression) {
	if (compression == FileCompressionType::GZIP && !IsFileCompressed(input.file_extension, compression)) {
		input.file_extension += CompressionExtensionFromType(compression);
	}
}

int GzipCompressionLevel(const vector<Value> &values, FileCompressionType compression, const string &file_path) {
	const int level = CopyOptionCompressionLevel(values);
	if (compression != FileCompressionType::GZIP) {
		throw BinderException("COMPRESSION_LEVEL applies only to gzip output");
	}
	if (miint::RemoteFileHelper::ReadThroughFileSystem(file_path)) {
		throw BinderException("COMPRESSION_LEVEL applies only to local gzip output; remote targets, and every "
		                      "target in WASM, are written with DuckDB's gzip writer, which takes no level");
	}
	return level;
}

//===--------------------------------------------------------------------===//
// Sequence Copy on DuckDB's Batch API
//===--------------------------------------------------------------------===//
CopyFunctionExecutionMode SequenceCopyExecutionMode(bool preserve_insertion_order, bool supports_batch_index) {
	return preserve_insertion_order ? CopyFunctionExecutionMode::REGULAR_COPY_TO_FILE
	                                : CopyFunctionExecutionMode::PARALLEL_COPY_TO_FILE;
}

// Whether an ORDER BY sorts the rows a query's plan returns, as bound: before the optimizer, which makes an ORDER BY
// with a LIMIT a top-N. Order passes up through projections, filters and limits, and from a CTE to the query that
// reads it. A join, an aggregate or a subquery in an expression (which binds as a join) orders none of the rows.
static bool SortsResult(const LogicalOperator &op, vector<reference<const LogicalCTE>> &ctes) {
	switch (op.type) {
	case LogicalOperatorType::LOGICAL_ORDER_BY:
		return true;
	case LogicalOperatorType::LOGICAL_PROJECTION:
	case LogicalOperatorType::LOGICAL_FILTER:
	case LogicalOperatorType::LOGICAL_LIMIT:
		return SortsResult(*op.children[0], ctes);
	case LogicalOperatorType::LOGICAL_MATERIALIZED_CTE: {
		// The CTE's definition, then the query that reads it.
		ctes.push_back(op.Cast<LogicalCTE>());
		return SortsResult(*op.children[1], ctes);
	}
	case LogicalOperatorType::LOGICAL_CTE_REF: {
		const auto cte_index = op.Cast<LogicalCTERef>().cte_index;
		for (auto &cte : ctes) {
			if (cte.get().table_index == cte_index) {
				return SortsResult(*cte.get().children[0], ctes);
			}
		}
		return false;
	}
	default:
		return false;
	}
}

BoundStatement SequenceCopyPlan(Binder &binder, CopyStatement &stmt, const string &writer_format) {
	auto &info = *stmt.info;
	// DuckDB checks its own options against the writer it binds, so its errors for the ones these formats cannot take
	// would name the writer (_miint_fasta). They are refused here, with DuckDB's messages, under the format the
	// statement names. File rotation is among them: no miint writer has been checked under it, though DuckDB 2.0.1
	// keeps a sorted source's order across rotated files (duckdb#28949). Option names are identifiers, which compare
	// case-insensitively.
	const auto &format = info.format;
	if (info.options.find("file_size_bytes") != info.options.end()) {
		throw BinderException("FILE_SIZE_BYTES not implemented for \"%s\"", StringUtil::Lower(format));
	}
	if (info.options.find("row_groups_per_file") != info.options.end()) {
		throw NotImplementedException("Can't use file rotation (e.g., ROW_GROUPS_PER_FILE) with FORMAT \"%s\"",
		                              StringUtil::Lower(format));
	}
	auto stats = info.options.find("return_stats");
	if (stats != info.options.end() &&
	    (stats->second.empty() || stats->second[0].CastAs(binder.context, LogicalType::BOOLEAN).GetValue<bool>())) {
		throw NotImplementedException("RETURN_STATS is not supported for the \"%s\" copy format", format);
	}
	if (info.options.find("row_group_size") == info.options.end()) {
		info.options["row_group_size"] = {Value::UBIGINT(SEQUENCE_DEFAULT_BATCH_ROWS)};
	}
	if (info.options.find("row_group_size_bytes") == info.options.end()) {
		info.options["row_group_size_bytes"] = {Value(SEQUENCE_DEFAULT_BATCH_BYTES)};
	}
	info.format = writer_format;
	auto result = binder.Bind(stmt);
	// A sequence file's records are a set unless the query sorts them, so order is kept only for an ORDER BY that sorts
	// the rows the COPY writes, or PRESERVE_ORDER true, not by default as DuckDB does. Such an ORDER BY reaches the
	// COPY, and DuckDB keeps its order.
	auto &copy = result.plan->Cast<LogicalCopyToFile>();
	vector<reference<const LogicalCTE>> ctes;
	if (copy.preserve_order == PreserveOrderType::AUTOMATIC && !SortsResult(*copy.children[0], ctes)) {
		copy.preserve_order = PreserveOrderType::DONT_PRESERVE_ORDER;
	}
	return result;
}

CopyFunction SequenceCopyFormatFunction(const char *name, const char *extension, copy_options_t options,
                                        copy_to_plan_t plan) {
	CopyFunction func(name);
	func.copy_options = options;
	func.plan = plan;
	func.extension = extension;
	return func;
}

//===--------------------------------------------------------------------===//
// Record Writers on DuckDB's Batch API
//===--------------------------------------------------------------------===//
// Records are gathered into blocks of this size; a larger record gets a block of its own.
static constexpr idx_t RECORD_BLOCK_SIZE = DEFAULT_COPY_FLUSH_SIZE;

data_ptr_t RecordBuffer::Reserve(idx_t record_size) {
	idx_t offset = blocks.empty() ? 0 : AlignValue(blocks.back().used);
	if (blocks.empty() || offset + record_size > blocks.back().data.GetSize()) {
		blocks.push_back(Block {allocator.Allocate(MaxValue(RECORD_BLOCK_SIZE, record_size)), 0});
		offset = 0;
	}
	auto &block = blocks.back();
	block.used = offset + record_size;
	records.push_back(Record {blocks.size() - 1, offset, record_size});
	size += record_size;
	return block.data.get() + offset;
}

void RecordBuffer::PopBack() {
	D_ASSERT(!records.empty());
	const auto record = records.back();
	records.pop_back();
	size -= record.size;
	// The last record is in the last block. A block it starts held nothing else, and is freed: it may be a record's
	// own block, of any size.
	if (record.offset == 0) {
		blocks.pop_back();
	} else {
		blocks.back().used = record.offset;
	}
}

void RecordBuffer::Clear() {
	blocks.clear();
	records.clear();
	size = 0;
}

[[noreturn]] void ThrowCopyWriteFailed(const char *format, const string &file_path, const char *call) {
	const string reason = errno != 0 ? string(": ") + std::strerror(errno) : string();
	throw IOException("COPY FORMAT %s: cannot write '%s': %s failed%s", format, file_path, call, reason);
}

static_assert(sizeof(bam1_core_t) % 8 == 0, "a BAM record's data must start 8-byte aligned in a RecordBuffer");

void StoreBAMRecord(const bam1_t &record, RecordBuffer &out) {
	auto data = out.Reserve(sizeof(bam1_core_t) + record.l_data);
	memcpy(data, &record.core, sizeof(bam1_core_t));
	memcpy(data + sizeof(bam1_core_t), record.data, record.l_data);
}

void WriteBAMRecord(htsFile *fp, const sam_hdr_t *header, const_data_ptr_t data, idx_t size, const char *format,
                    const string &file_path) {
	bam1_t record {};
	memcpy(&record.core, data, sizeof(bam1_core_t));
	record.data = const_cast<uint8_t *>(data + sizeof(bam1_core_t));
	record.l_data = NumericCast<int>(size - sizeof(bam1_core_t));
	record.m_data = NumericCast<uint32_t>(record.l_data);
	errno = 0;
	if (sam_write1(fp, header, &record) < 0) {
		ThrowCopyWriteFailed(format, file_path, "sam_write1");
	}
}

void CloseSAMCopyFile(htsFile *fp, const char *format, const string &file_path) {
	errno = 0;
	if (sam_close(fp) < 0) {
		ThrowCopyWriteFailed(format, file_path, "sam_close");
	}
}

} // namespace duckdb
