#pragma once

// The batch-index tests of the line-scan readers (read_paf, read_gfa, read_hmm) as DuckDB reads them: what
// get_partition_data returns after each chunk one thread emits. The SQL tests check the order an order-keeping sink
// restores, which one batch per file would restore as well. That batching would make a sink hold each file whole, which
// giving each chunk its own index avoids: so these pin one batch index per chunk, counted from 0 in each file, within
// that file's own range, a file's chunks past the stride kept in that range, and the index of the file a chunk's rows
// came from, also when the thread claimed a file with no records first in the same call. The chunks are pinned too:
// 2,048 rows, or fewer at a file's end or once their records' bytes reach 16 MiB (CheckCapChunks), never two files'
// rows.

#include <catch2/catch_test_macros.hpp>

#include "line_file_scan.hpp"
#include "scan_batch_index.hpp"

#include "duckdb/execution/execution_context.hpp"
#include "duckdb/main/connection.hpp"
#include "duckdb/parallel/thread_context.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <functional>
#include <string>
#include <vector>

namespace line_scan_test {

using namespace duckdb;

// Records in each test file, f0 to f3. f0 spans three chunks, f1 holds no record, so the call that claims it claims f2
// for the same chunk, and f3 is shorter than a chunk.
const std::vector<idx_t> RECORDS = {4200, 0, 2300, 30};

inline void Run(Connection &con, const std::string &sql) {
	auto result = con.Query(sql);
	INFO(result->GetError());
	REQUIRE_FALSE(result->HasError());
}

// The test files, one per entry of `records`: f<f>.<ext> holds `records[f]` records, in a directory removed when the
// test ends. `record_line` is a SQL expression of f, the file, and i, the record, giving record i's line or lines,
// whose record is named f<f>r<i>. A file of no records holds the lines of `no_record_line`, an expression of i for five
// lines, or nothing when it is empty.
struct LineFiles {
	std::filesystem::path dir;
	std::vector<std::string> paths;
	std::vector<idx_t> records;

	LineFiles(Connection &con, const std::string &ext, const std::string &record_line,
	          const std::string &no_record_line, const std::vector<idx_t> &records_p = RECORDS)
	    : records(records_p) {
		dir = std::filesystem::temp_directory_path() /
		      ("miint_line_scan_batch_index_" +
		       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
		std::filesystem::create_directories(dir);
		for (idx_t file = 0; file < records.size(); file++) {
			auto path = (dir / ("f" + std::to_string(file) + "." + ext)).string();
			std::string lines = "SELECT " + record_line + " FROM (SELECT " + std::to_string(file) + " AS f) a, range(" +
			                    std::to_string(records[file]) + ") t(i) ORDER BY i";
			if (records[file] == 0 && !no_record_line.empty()) {
				lines = "SELECT " + no_record_line + " FROM range(5) t(i) ORDER BY i";
			}
			Run(con, "COPY (" + lines + ") TO '" + path +
			             "' (FORMAT csv, HEADER false, QUOTE '', ESCAPE '', DELIMITER E'\\x01')");
			paths.push_back(path);
		}
	}

	~LineFiles() {
		std::error_code ignored;
		std::filesystem::remove_all(dir, ignored);
	}
};

// A reader as one thread drives it, and the name of the record in a row of its output.
struct Reader {
	std::string name;
	table_function_init_local_t init_local;
	table_function_t execute;
	std::function<std::string(DataChunk &, idx_t)> record_name;
};

// One emitted chunk: its batch index and its records' names.
struct Chunk {
	idx_t batch_index;
	std::vector<std::string> names;
};

// Every chunk one local state emits, reading the files in turn as one thread does when it claims another file.
inline std::vector<Chunk> ReadChunks(Connection &con, const Reader &reader, const std::vector<std::string> &paths,
                                     LineScanGlobalState &global) {
	auto &context = *con.context;
	// The reader's columns, as its Bind gives them.
	auto bound = con.Query("SELECT * FROM " + reader.name + "('" + paths.front() + "') LIMIT 0");
	INFO(bound->GetError());
	REQUIRE_FALSE(bound->HasError());
	auto types = bound->GetTypes();

	LineScanData data;
	data.function_name = reader.name;
	data.file_paths = paths;
	ThreadContext thread(context);
	ExecutionContext execution(context, thread, nullptr);
	vector<idx_t> projection_ids;
	TableFunctionInitInput init(&data, vector<column_t>(), projection_ids, nullptr);
	auto local = reader.init_local(execution, init, &global);

	DataChunk output;
	output.Initialize(Allocator::DefaultAllocator(), types);
	std::vector<Chunk> chunks;
	while (true) {
		output.Reset();
		TableFunctionInput input(&data, local.get(), &global);
		reader.execute(context, input, output);
		if (output.size() == 0) {
			break;
		}
		auto partition_info = OperatorPartitionInfo::BatchIndex();
		TableFunctionGetPartitionInput partition_input(&data, local.get(), &global, partition_info);
		Chunk chunk {ScanBatchIndex::GetPartitionData<LineScanLocalState>(context, partition_input).batch_index, {}};
		for (idx_t row = 0; row < output.size(); row++) {
			chunk.names.push_back(reader.record_name(output, row));
		}
		chunks.push_back(std::move(chunk));
	}
	return chunks;
}

// The chunks, in file order: each file's `records` once and in order, in chunks of 2,048 but the last, indexed from
// file * stride and kept below the next file's range. With RECORDS, f2's first chunk comes from the call that claimed
// f1, and must take f2's index.
inline void CheckChunks(const std::vector<Chunk> &chunks, const std::vector<idx_t> &records, idx_t stride) {
	idx_t next = 0;
	for (idx_t file = 0; file < records.size(); file++) {
		INFO("file " << file);
		idx_t record = 0;
		for (idx_t c = 0; record < records[file]; c++) {
			INFO("chunk " << c);
			REQUIRE(next < chunks.size());
			const auto &chunk = chunks[next++];
			REQUIRE(chunk.batch_index == file * stride + std::min<idx_t>(c, stride - 1));
			REQUIRE(chunk.names.size() == std::min<idx_t>(STANDARD_VECTOR_SIZE, records[file] - record));
			for (const auto &name : chunk.names) {
				REQUIRE(name == "f" + std::to_string(file) + "r" + std::to_string(record++));
			}
		}
	}
	REQUIRE(next == chunks.size());
}

// Reads `files` at the stride their count gives, and again at a stride of 2, which f0's three chunks pass: no test file
// comes near a real stride (about 2.5 * 10^12 chunks for four files).
inline void CheckReader(Connection &con, const Reader &reader, const LineFiles &files) {
	SECTION("each chunk gets its own index, from its own file") {
		LineScanGlobalState global(files.paths.size());
		CheckChunks(ReadChunks(con, reader, files.paths, global), files.records,
		            ScanBatchIndex::Stride(files.paths.size()));
	}
	SECTION("a file's chunks past the stride keep its last index") {
		LineScanGlobalState global(files.paths.size());
		global.batch_stride = 2;
		CheckChunks(ReadChunks(con, reader, files.paths, global), files.records, 2);
	}
}

// The cap files' records: f0 spans two chunks the cap ends, and f1 is shorter than one.
const std::vector<idx_t> CAP_RECORDS = {2500, 10};

// The docs promise that a group of rows also closes once its records' bytes reach 16 MiB, so records that carry long
// sequences or large models are not held 2,048 at a time. A chunk that cap ends mid-file is followed by the same
// file's next index, not the next file's. Each record of `files` (CAP_RECORDS) counts exactly 9,000 bytes as its
// reader counts them, and takes `file_bytes_per_record` on disk: 1,864 records hold 16,776,000 bytes, under 16 MiB
// (16,777,216), so the chunk keeps the 1,865th record, which reaches it, and f0's other 635 make the next chunk.
inline void CheckCapChunks(Connection &con, const Reader &reader, const LineFiles &files, idx_t file_bytes_per_record) {
	REQUIRE(files.records == CAP_RECORDS);
	// The records are the size the arithmetic above takes.
	REQUIRE(std::filesystem::file_size(files.paths[0]) == CAP_RECORDS[0] * file_bytes_per_record);
	LineScanGlobalState global(files.paths.size());
	auto chunks = ReadChunks(con, reader, files.paths, global);
	const idx_t stride = ScanBatchIndex::Stride(files.paths.size());

	REQUIRE(chunks.size() == 3);
	REQUIRE(chunks[0].names.size() == 1865);
	REQUIRE(chunks[0].batch_index == ScanBatchIndex::Index(0, 0, stride));
	REQUIRE(chunks[1].names.size() == 635);
	REQUIRE(chunks[1].batch_index == ScanBatchIndex::Index(0, 1, stride));
	REQUIRE(chunks[2].names.size() == 10);
	REQUIRE(chunks[2].batch_index == ScanBatchIndex::Index(1, 0, stride));
	// Each file's records once, in order.
	std::vector<std::string> names;
	for (const auto &chunk : chunks) {
		names.insert(names.end(), chunk.names.begin(), chunk.names.end());
	}
	for (idx_t i = 0; i < names.size(); i++) {
		REQUIRE(names[i] ==
		        (i < CAP_RECORDS[0] ? "f0r" + std::to_string(i) : "f1r" + std::to_string(i - CAP_RECORDS[0])));
	}
}

} // namespace line_scan_test
