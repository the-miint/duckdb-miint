// read_paf's and read_gfa's batch index, through the line scan they share (ScanLines). read_hmm fills chunks in its own
// loop and is built only with HMMER, so its batch index is tested on its own. What these pin, and why, is in
// line_scan_batch_index_util.hpp.

#include "line_scan_batch_index_util.hpp"

#include "read_gfa.hpp"
#include "read_paf.hpp"

#include "duckdb/main/database.hpp"

using namespace duckdb;
using namespace line_scan_test;

TEST_CASE("read_paf gives each chunk its own batch index, counted from 0 in the range of the file its rows came from",
          "[read_paf][batch_index]") {
	DuckDB db(nullptr);
	Connection con(db);
	LineFiles files(con, "paf",
	                "'f' || f || 'r' || i || E'\\t100\\t0\\t100\\t+\\tchr1\\t1000\\t0\\t100\\t100\\t100\\t60'", "");
	Reader reader {"read_paf", ReadPafTableFunction::InitLocal, ReadPafTableFunction::Execute,
	               [](DataChunk &output, idx_t row) {
		               return StringValue::Get(output.GetValue(0, row));
	               }};
	CheckReader(con, reader, files);
}

// read_gfa as one thread drives it. A segment's name is the first of its fields (column 2).
static Reader GfaReader() {
	return {"read_gfa", ReadGfaTableFunction::InitLocal, ReadGfaTableFunction::Execute,
	        [](DataChunk &output, idx_t row) {
		        return StringValue::Get(ListValue::GetChildren(output.GetValue(2, row))[0]);
	        }};
}

TEST_CASE("read_gfa gives each chunk its own batch index, counted from 0 in the range of the file its rows came from",
          "[read_gfa][batch_index]") {
	DuckDB db(nullptr);
	Connection con(db);
	// The file with no records holds comment lines, which read_gfa skips.
	LineFiles files(con, "gfa", "E'S\\tf' || f || 'r' || i || E'\\tACGT'", "'# no records here ' || i");
	CheckReader(con, GfaReader(), files);
}

// The 16 MiB cap, through ScanLines (CheckCapChunks says what it pins). Each line is 9,000 bytes, which read_gfa
// counts, and a line end, which it does not.
TEST_CASE("read_gfa ends a chunk once its lines reach 16 MiB, and the file's next chunk takes the file's next index",
          "[read_gfa][batch_index]") {
	DuckDB db(nullptr);
	Connection con(db);
	LineFiles files(con, "gfa",
	                "E'S\\t' || ('f' || f || 'r' || i) || E'\\t' || repeat('A', 8997 - length('f' || f || 'r' || i))",
	                "", CAP_RECORDS);
	CheckCapChunks(con, GfaReader(), files, 9001);
}

// The thread count follows the files, so several files are read in parallel.
TEST_CASE("the line scan asks for one thread per file", "[read_paf][read_gfa][batch_index]") {
	REQUIRE(LineScanGlobalState(4).MaxThreads() == 4);
	REQUIRE(LineScanGlobalState(1).MaxThreads() == 1);
}
