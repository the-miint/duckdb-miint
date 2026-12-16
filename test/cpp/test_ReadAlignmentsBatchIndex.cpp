// read_alignments' batch index as DuckDB reads it: what get_partition_data returns after each chunk, and where
// max_batch_bytes closes a chunk. The SQL tests check the order an order-keeping sink restores, which one batch per
// file would restore as well. That batching would make a sink hold each file whole, which giving each chunk its own
// index avoids: so this pins one batch index per chunk, counted from 0 in each file, within that file's own range, a
// file's chunks past the stride kept in that range, and chunks no bigger than max_batch_bytes unless they hold one
// record, each closed only by a record that would pass it. read_sam is the same function under another name.

#include <catch2/catch_test_macros.hpp>

#include "read_alignments.hpp"
#include "scan_batch_index.hpp"

#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace {

using namespace duckdb;

const idx_t RECORDS_PER_FILE = 300;

// `count` BAM files of 300 mapped records, of 100 to 397 bases with qualities and with two tags, MD of varying length:
// records differ in size, so chunks close at different places. File N's records are named fNr0 to fNr299, so a row
// shows which file it was read from.
struct BamFiles {
	std::filesystem::path dir;
	std::vector<std::string> paths;

	BamFiles(Connection &con, int count) {
		dir = std::filesystem::temp_directory_path() /
		      ("miint_read_alignments_batch_index_" +
		       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
		std::filesystem::create_directories(dir);
		Run(con, "CREATE TABLE ref_lens AS SELECT 'chr1' AS name, 100000::BIGINT AS length");
		Run(con,
		    "CREATE TABLE recs AS SELECT f, i, 'f' || f || 'r' || i AS read_id, 100 + (i * 37) % 298 AS n FROM range(" +
		        std::to_string(count) + ") t(f), range(" + std::to_string(RECORDS_PER_FILE) + ") u(i)");
		Run(con, "CREATE VIEW seqs AS SELECT read_id, left(repeat('ACGT', 100), n) AS sequence1, "
		         "list_transform(range(n), lambda j: 30::UTINYINT) AS qual1 FROM recs");
		for (int file = 0; file < count; file++) {
			auto path = (dir / ("f" + std::to_string(file) + ".bam")).string();
			Run(con, "COPY (SELECT read_id, 0::USMALLINT AS flags, 'chr1' AS reference, (1 + i * 10)::BIGINT AS "
			         "position, 60::UTINYINT AS mapq, n || 'M' AS cigar, '*' AS mate_reference, 0::BIGINT AS "
			         "mate_position, 0::BIGINT AS template_length, (i % 50)::BIGINT AS tag_as, "
			         "repeat('10A', 1 + i % 7) || '5' AS tag_md FROM recs WHERE f = " +
			             std::to_string(file) + " ORDER BY i) TO '" + path +
			             "' (FORMAT BAM, REFERENCE_LENGTHS 'ref_lens', SEQUENCE_DATA 'seqs')");
			paths.push_back(path);
		}
	}

	~BamFiles() {
		std::error_code ignored;
		std::filesystem::remove_all(dir, ignored);
	}

	static void Run(Connection &con, const std::string &sql) {
		auto result = con.Query(sql);
		INFO(result->GetError());
		REQUIRE_FALSE(result->HasError());
	}
};

// The bytes max_batch_bytes counts for each record of `path`, in file order, by the rule SAMReader.hpp gives at
// read(n, max_bytes), computed here from htslib's record fields rather than by calling SAMReader.
std::vector<idx_t> RecordBytes(const std::string &path, bool include_seq_qual) {
	miint::SAMFilePtr fp(sam_open(path.c_str(), "r"));
	REQUIRE(fp);
	miint::SAMHeaderPtr hdr(sam_hdr_read(fp.get()));
	miint::BAMRecordPtr aln(bam_init1());
	std::vector<idx_t> bytes;
	while (sam_read1(fp.get(), hdr.get(), aln.get()) >= 0) {
		const idx_t l_qseq = aln->core.l_qseq;
		idx_t record_bytes = aln->l_data - (l_qseq + 1) / 2 - l_qseq;
		if (include_seq_qual) {
			const bool has_qual = l_qseq > 0 && bam_get_qual(aln)[0] != 0xFF;
			record_bytes += l_qseq * (has_qual ? 2 : 1);
		}
		bytes.push_back(record_bytes);
	}
	return bytes;
}

// One emitted chunk: its batch index and its records' read IDs.
struct Chunk {
	idx_t batch_index;
	std::vector<std::string> read_ids;
};

// Every chunk a scan emits, by file. One local state reads the files in turn, as one thread does when it claims another
// file.
std::vector<std::vector<Chunk>> ReadChunks(ClientContext &context, ReadAlignmentsTableFunction::Data &data,
                                           ReadAlignmentsTableFunction::GlobalState &global) {
	ReadAlignmentsTableFunction::LocalState local;
	vector<LogicalType> types(data.types.begin(), data.types.end());
	DataChunk output;
	output.Initialize(Allocator::DefaultAllocator(), types);

	std::vector<std::vector<Chunk>> chunks(data.sam_paths.size());
	while (true) {
		output.Reset();
		TableFunctionInput input(&data, &local, &global);
		ReadAlignmentsTableFunction::Execute(context, input, output);
		if (output.size() == 0) {
			break;
		}
		auto partition_info = OperatorPartitionInfo::BatchIndex();
		TableFunctionGetPartitionInput partition_input(&data, &local, &global, partition_info);
		Chunk chunk {ScanBatchIndex::GetPartitionData<ReadAlignmentsTableFunction::LocalState>(context, partition_input)
		                 .batch_index,
		             {}};
		for (idx_t row = 0; row < output.size(); row++) {
			chunk.read_ids.push_back(StringValue::Get(output.GetValue(0, row)));
		}
		chunks[local.current_file_idx].push_back(std::move(chunk));
	}
	return chunks;
}

// Each file's chunks: indexes from file * stride, the file's records once and in order, and each chunk at most
// max_batch_bytes unless it holds one record, closed (unless it is the file's last) because its next record would have
// passed the limit.
void CheckChunks(ClientContext &context, const BamFiles &files, bool include_seq_qual, idx_t max_batch_bytes) {
	ReadAlignmentsTableFunction::Data data(files.paths, std::nullopt, false, include_seq_qual, max_batch_bytes);
	ReadAlignmentsTableFunction::GlobalState global(files.paths, FileSystem::GetFileSystem(context), std::nullopt,
	                                                include_seq_qual);
	auto chunks = ReadChunks(context, data, global);

	const auto stride = ScanBatchIndex::Stride(files.paths.size());
	for (idx_t file = 0; file < files.paths.size(); file++) {
		INFO("file " << file);
		const auto bytes = RecordBytes(files.paths[file], include_seq_qual);
		REQUIRE(bytes.size() == RECORDS_PER_FILE);
		auto &file_chunks = chunks[file];
		// Without a limit each file would be one chunk of 300 records.
		REQUIRE(file_chunks.size() > 1);
		idx_t record = 0;
		for (idx_t c = 0; c < file_chunks.size(); c++) {
			INFO("chunk " << c);
			REQUIRE(file_chunks[c].batch_index == file * stride + c);
			idx_t chunk_bytes = 0;
			for (const auto &read_id : file_chunks[c].read_ids) {
				REQUIRE(read_id == "f" + std::to_string(file) + "r" + std::to_string(record));
				chunk_bytes += bytes[record++];
			}
			// Records are far smaller than the limit, so every chunk holds several and stays within it.
			REQUIRE(file_chunks[c].read_ids.size() > 1);
			REQUIRE(chunk_bytes <= max_batch_bytes);
			if (c + 1 < file_chunks.size()) {
				REQUIRE(record < bytes.size());
				REQUIRE(chunk_bytes + bytes[record] > max_batch_bytes);
			}
		}
		REQUIRE(record == RECORDS_PER_FILE);
	}
}

} // namespace

TEST_CASE("read_alignments gives each chunk its own batch index, counted from 0 in its file's range, and closes a "
          "chunk before the record that would pass max_batch_bytes",
          "[read_alignments][batch_index]") {
	DuckDB db(nullptr);
	Connection con(db);
	BamFiles files(con, 2);

	SECTION("with bases and qualities, which count a byte a base each") {
		CheckChunks(*con.context, files, true, 16 * 1024);
	}
	SECTION("without them, when they count nothing") {
		// About 20 to 45 bytes a record, so a file of 300 spans several chunks of 1 KiB; counting the bases would
		// close each chunk after one to four records.
		CheckChunks(*con.context, files, false, 1024);
	}
}

// The clamp keeps a file with more chunks than the stride inside its own range: its later chunks join one batch
// instead of taking the next file's indexes. No test file comes near a real stride (about 5 * 10^12 chunks for two
// files), so this one is set to 3.
TEST_CASE("read_alignments gives a file's chunks past the stride its last index", "[read_alignments][batch_index]") {
	DuckDB db(nullptr);
	Connection con(db);
	auto &context = *con.context;
	BamFiles files(con, 2);

	ReadAlignmentsTableFunction::Data data(files.paths, std::nullopt, false, true, 16 * 1024);
	ReadAlignmentsTableFunction::GlobalState global(files.paths, FileSystem::GetFileSystem(context), std::nullopt,
	                                                true);
	global.batch_stride = 3;
	auto chunks = ReadChunks(context, data, global);

	for (idx_t file = 0; file < files.paths.size(); file++) {
		INFO("file " << file);
		REQUIRE(chunks[file].size() > 3);
		for (idx_t c = 0; c < chunks[file].size(); c++) {
			INFO("chunk " << c);
			REQUIRE(chunks[file][c].batch_index == file * 3 + std::min<idx_t>(c, 2));
		}
	}
}
