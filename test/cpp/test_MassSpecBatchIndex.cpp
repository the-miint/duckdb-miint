// The batch index of the mass-spec readers (read_mzml, read_mzxml, read_mzml_chromatograms) as DuckDB reads them: what
// get_partition_data returns after each chunk one thread emits. The SQL tests check the order an order-keeping sink
// restores, which one batch per file would restore as well; that would make the sink hold each file whole. So these pin
// one batch index per chunk, counted from 0 in each file, within that file's own range, a file's chunks past the stride
// kept in that range, and the index of the file a chunk's rows came from, also when the thread claimed a file with no
// records first in the same call. The three readers share one loop (mass_spec_scan.hpp) but fill their batches each in
// its own way, so each is tested.
//
// Also pinned: chunks of 2,048 records, never two files' records, closed early before the record whose arrays would
// take them past 64 MiB (16 bytes a peak or point), as the docs promise, so profile-mode data is not held 2,048 spectra
// at a time; and one thread per file.

#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>

#include "mass_spec_scan.hpp"
#include "read_mzml.hpp"
#include "read_mzml_chromatograms.hpp"
#include "read_mzxml.hpp"
#include "scan_batch_index.hpp"

#include "duckdb/common/types/blob.hpp"
#include "duckdb/execution/execution_context.hpp"
#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"
#include "duckdb/parallel/thread_context.hpp"

#include <zlib.h>

#include <algorithm>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

using namespace duckdb;

namespace {

// --- Test files ---

// `repeats` copies of the doubles in `unit`, as bytes, zlib-compressed and in base64, as the readers decode an array:
// little-endian for mzML, network order for mzXML (the hosts that build miint are little-endian).
std::string EncodeArray(const std::vector<double> &unit, idx_t repeats, bool network_order) {
	std::string unit_bytes;
	for (double value : unit) {
		char bytes[sizeof(double)];
		std::memcpy(bytes, &value, sizeof(double));
		if (network_order) {
			std::reverse(bytes, bytes + sizeof(double));
		}
		unit_bytes.append(bytes, sizeof(double));
	}
	std::string raw;
	raw.reserve(unit_bytes.size() * repeats);
	for (idx_t i = 0; i < repeats; i++) {
		raw += unit_bytes;
	}
	uLongf compressed_size = compressBound(raw.size());
	std::string compressed(compressed_size, '\0');
	REQUIRE(compress2(reinterpret_cast<Bytef *>(&compressed[0]), &compressed_size,
	                  reinterpret_cast<const Bytef *>(raw.data()), raw.size(), 1) == Z_OK);
	compressed.resize(compressed_size);
	return Blob::ToBase64(string_t(compressed.data(), static_cast<uint32_t>(compressed.size())));
}

// One mzML binaryDataArray of `n` copies of `value`.
std::string MzMLArray(const std::string &accession, const std::string &name, double value, idx_t n) {
	auto b64 = EncodeArray({value}, n, false);
	return "<binaryDataArray encodedLength=\"" + std::to_string(b64.size()) +
	       "\"><cvParam cvRef=\"MS\" accession=\"MS:1000574\" name=\"zlib compression\"/>"
	       "<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>"
	       "<cvParam cvRef=\"MS\" accession=\"" +
	       accession + "\" name=\"" + name + "\"/><binary>" + b64 + "</binary></binaryDataArray>\n";
}

std::string FileName(idx_t file, idx_t record) {
	return "f" + std::to_string(file) + "r" + std::to_string(record);
}

// The readers under test. Each writes a file of the records `peaks` lists (one entry a record, its peak or point
// count), and names record i of file f with Name(f, i), the id the reader reports in its second column.
struct MzMLSpectra {
	using Function = ReadMzMLTableFunction;
	static constexpr const char *EXT = "mzML";
	static std::string Name(idx_t file, idx_t record) {
		return FileName(file, record);
	}
	static std::string File(idx_t file, const std::vector<idx_t> &peaks) {
		std::string xml = "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n<mzML xmlns=\"http://psi.hupo.org/ms/mzml\">\n"
		                  "<run id=\"run\">\n<spectrumList count=\"" +
		                  std::to_string(peaks.size()) + "\">\n";
		for (idx_t i = 0; i < peaks.size(); i++) {
			xml += "<spectrum index=\"" + std::to_string(i) + "\" id=\"" + Name(file, i) + "\" defaultArrayLength=\"" +
			       std::to_string(peaks[i]) +
			       "\">\n<cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"1\"/>\n"
			       "<binaryDataArrayList count=\"2\">\n" +
			       MzMLArray("MS:1000514", "m/z array", 100.0, peaks[i]) +
			       MzMLArray("MS:1000515", "intensity array", 1.0, peaks[i]) + "</binaryDataArrayList>\n</spectrum>\n";
		}
		return xml + "</spectrumList>\n</run>\n</mzML>\n";
	}
};

struct MzMLChromatograms {
	using Function = ReadMzMLChromatogramsTableFunction;
	static constexpr const char *EXT = "mzML";
	static std::string Name(idx_t file, idx_t record) {
		return FileName(file, record);
	}
	static std::string File(idx_t file, const std::vector<idx_t> &points) {
		std::string xml = "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n<mzML xmlns=\"http://psi.hupo.org/ms/mzml\">\n"
		                  "<run id=\"run\">\n<chromatogramList count=\"" +
		                  std::to_string(points.size()) + "\">\n";
		for (idx_t i = 0; i < points.size(); i++) {
			xml += "<chromatogram index=\"" + std::to_string(i) + "\" id=\"" + Name(file, i) +
			       "\" defaultArrayLength=\"" + std::to_string(points[i]) +
			       "\">\n<cvParam cvRef=\"MS\" accession=\"MS:1000235\" name=\"total ion current chromatogram\"/>\n"
			       "<binaryDataArrayList count=\"2\">\n" +
			       MzMLArray("MS:1000595", "time array", 1.0, points[i]) +
			       MzMLArray("MS:1000515", "intensity array", 1.0, points[i]) +
			       "</binaryDataArrayList>\n</chromatogram>\n";
		}
		return xml + "</chromatogramList>\n</run>\n</mzML>\n";
	}
};

// Flat MS1 scans: nesting changes ms1_scan_index, not the batch index. A scan's number is
// file × 100,000 + record + 1, and the reader names it scan=<number>.
struct MzXMLScans {
	using Function = ReadMzXMLTableFunction;
	static constexpr const char *EXT = "mzXML";
	static std::string Name(idx_t file, idx_t record) {
		return "scan=" + std::to_string(file * 100000 + record + 1);
	}
	static std::string File(idx_t file, const std::vector<idx_t> &peaks) {
		std::string xml = "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>\n"
		                  "<mzXML xmlns=\"http://sashimi.sourceforge.net/schema_revision/mzXML_3.2\">\n<msRun>\n";
		for (idx_t i = 0; i < peaks.size(); i++) {
			auto b64 = EncodeArray({100.0, 1.0}, peaks[i], true);
			xml += "<scan num=\"" + std::to_string(file * 100000 + i + 1) + "\" msLevel=\"1\" peaksCount=\"" +
			       std::to_string(peaks[i]) +
			       "\" retentionTime=\"PT1S\">\n<peaks precision=\"64\" byteOrder=\"network\" "
			       "contentType=\"m/z-int\" compressionType=\"zlib\" compressedLen=\"" +
			       std::to_string(b64.size()) + "\">" + b64 + "</peaks>\n</scan>\n";
		}
		return xml + "</msRun>\n</mzXML>\n";
	}
};

// Files f0, f1, ... of one reader's records, one entry of `peaks` a file, in a directory removed when the test ends.
template <class Reader>
struct TestFiles {
	std::filesystem::path dir;
	std::vector<std::string> paths;

	explicit TestFiles(const std::vector<std::vector<idx_t>> &peaks) {
		dir = std::filesystem::temp_directory_path() /
		      ("miint_mass_spec_batch_index_" +
		       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
		std::filesystem::create_directories(dir);
		for (idx_t file = 0; file < peaks.size(); file++) {
			auto path = (dir / ("f" + std::to_string(file) + "." + Reader::EXT)).string();
			std::ofstream out(path, std::ios::binary);
			out << Reader::File(file, peaks[file]);
			REQUIRE(out.good());
			paths.push_back(path);
		}
	}

	~TestFiles() {
		std::error_code ignored;
		std::filesystem::remove_all(dir, ignored);
	}
};

// --- Reading ---

// One emitted chunk: its batch index and its records' names.
struct Chunk {
	idx_t batch_index;
	std::vector<std::string> names;
};

// Every chunk one local state emits, reading `paths` in turn as one thread does when it claims another file, with the
// global state's stride replaced by `stride` when it is not 0.
template <class Reader>
std::vector<Chunk> ReadChunks(Connection &con, const std::vector<std::string> &paths, idx_t stride = 0) {
	using Function = typename Reader::Function;
	auto &context = *con.context;
	typename Function::Data data(paths, false);
	typename Function::GlobalState global(paths, FileSystem::GetFileSystem(context));
	if (stride != 0) {
		global.batch_stride = stride;
	}
	ThreadContext thread(context);
	ExecutionContext execution(context, thread, nullptr);
	vector<idx_t> projection_ids;
	TableFunctionInitInput init(&data, vector<column_t>(), projection_ids, nullptr);
	auto local = Function::InitLocal(execution, init, &global);

	DataChunk output;
	output.Initialize(Allocator::DefaultAllocator(), vector<LogicalType>(data.types.begin(), data.types.end()));
	std::vector<Chunk> chunks;
	while (true) {
		output.Reset();
		TableFunctionInput input(&data, local.get(), &global);
		Function::Execute(context, input, output);
		if (output.size() == 0) {
			break;
		}
		auto partition_info = OperatorPartitionInfo::BatchIndex();
		TableFunctionGetPartitionInput partition_input(&data, local.get(), &global, partition_info);
		Chunk chunk {ScanBatchIndex::GetPartitionData<MassSpecLocalState>(context, partition_input).batch_index, {}};
		for (idx_t row = 0; row < output.size(); row++) {
			chunk.names.push_back(StringValue::Get(output.GetValue(1, row)));
		}
		chunks.push_back(std::move(chunk));
	}
	return chunks;
}

// Records in each file of the index tests, f0 to f3, of one peak each. f0 spans three chunks, f1 holds no record, so
// the call that claims it claims f2 for the same chunk, and f3 is shorter than a chunk.
const std::vector<idx_t> RECORDS = {4200, 0, 2300, 30};

// The chunks, in file order: each file's records once and in order, in chunks of 2,048 but the last, indexed from
// file * stride and kept below the next file's range. f2's first chunk comes from the call that claimed f1, and must
// take f2's index.
template <class Reader>
void CheckChunks(const std::vector<Chunk> &chunks, idx_t stride) {
	idx_t next = 0;
	for (idx_t file = 0; file < RECORDS.size(); file++) {
		INFO("file " << file);
		idx_t record = 0;
		for (idx_t c = 0; record < RECORDS[file]; c++) {
			INFO("chunk " << c);
			REQUIRE(next < chunks.size());
			const auto &chunk = chunks[next++];
			REQUIRE(chunk.batch_index == file * stride + std::min<idx_t>(c, stride - 1));
			REQUIRE(chunk.names.size() == std::min<idx_t>(STANDARD_VECTOR_SIZE, RECORDS[file] - record));
			for (const auto &name : chunk.names) {
				REQUIRE(name == Reader::Name(file, record++));
			}
		}
	}
	REQUIRE(next == chunks.size());
}

} // namespace

// Read at the stride four files give, and again at a stride of 2, which f0's three chunks pass: no test file comes near
// a real stride (about 2.5 * 10^12 chunks for four files).
TEMPLATE_TEST_CASE(
    "A mass-spec reader gives each chunk its own batch index, counted from 0 in the range of the file its "
    "rows came from",
    "[mass_spec][batch_index]", MzMLSpectra, MzXMLScans, MzMLChromatograms) {
	DuckDB db(nullptr);
	Connection con(db);
	std::vector<std::vector<idx_t>> peaks;
	for (auto records : RECORDS) {
		peaks.emplace_back(records, 1);
	}
	TestFiles<TestType> files(peaks);
	SECTION("each chunk gets its own index, from its own file") {
		CheckChunks<TestType>(ReadChunks<TestType>(con, files.paths), ScanBatchIndex::Stride(files.paths.size()));
	}
	SECTION("a file's chunks past the stride keep its last index") {
		CheckChunks<TestType>(ReadChunks<TestType>(con, files.paths, 2), 2);
	}
}

// 64 MiB is 4,194,304 peaks at 16 bytes a peak. f0's first two spectra (2,097,152 peaks each) fill a chunk exactly, so
// it keeps both and closes before the third (1 peak), which would pass the cap; that one closes before the fourth
// (4,194,305 peaks, 16 bytes over the cap), which passes the cap alone, the only chunk that may; the fifth (1 peak)
// starts the last of f0's chunks. Each chunk the cap ends mid-file is followed by the same file's next index, and f1's
// three small records make one chunk of their own.
TEMPLATE_TEST_CASE("A mass-spec reader closes a chunk before the record whose arrays would take it past 64 MiB",
                   "[mass_spec][batch_index]", MzMLSpectra, MzXMLScans, MzMLChromatograms) {
	DuckDB db(nullptr);
	Connection con(db);
	TestFiles<TestType> files({{2097152, 2097152, 1, 4194305, 1}, {1, 1, 1}});
	auto chunks = ReadChunks<TestType>(con, files.paths);
	const idx_t stride = ScanBatchIndex::Stride(files.paths.size());

	const std::vector<idx_t> sizes = {2, 1, 1, 1, 3};
	const std::vector<idx_t> indexes = {ScanBatchIndex::Index(0, 0, stride), ScanBatchIndex::Index(0, 1, stride),
	                                    ScanBatchIndex::Index(0, 2, stride), ScanBatchIndex::Index(0, 3, stride),
	                                    ScanBatchIndex::Index(1, 0, stride)};
	std::vector<idx_t> got_sizes, got_indexes;
	std::vector<std::string> names;
	for (const auto &chunk : chunks) {
		got_sizes.push_back(chunk.names.size());
		got_indexes.push_back(chunk.batch_index);
		names.insert(names.end(), chunk.names.begin(), chunk.names.end());
	}
	REQUIRE(got_sizes == sizes);
	REQUIRE(got_indexes == indexes);
	// Each file's records once, in order.
	std::vector<std::string> expected_names;
	for (idx_t i = 0; i < 5; i++) {
		expected_names.push_back(TestType::Name(0, i));
	}
	for (idx_t i = 0; i < 3; i++) {
		expected_names.push_back(TestType::Name(1, i));
	}
	REQUIRE(names == expected_names);
}

// One thread per file, as the other multi-file readers run, whatever the file count: DuckDB caps it at its own thread
// count. The global state opens no file, so the paths need not exist.
TEMPLATE_TEST_CASE("A mass-spec reader runs one thread per file", "[mass_spec][batch_index]", MzMLSpectra, MzXMLScans,
                   MzMLChromatograms) {
	DuckDB db(nullptr);
	Connection con(db);
	auto &fs = FileSystem::GetFileSystem(*con.context);
	typename TestType::Function::GlobalState twelve(std::vector<std::string>(12, "unused"), fs);
	REQUIRE(twelve.MaxThreads() == 12);
	typename TestType::Function::GlobalState one(std::vector<std::string>(1, "unused"), fs);
	REQUIRE(one.MaxThreads() == 1);
}
