// read_hmm's batch index. read_hmm shares the line scan's files and batch index with read_paf and read_gfa but fills
// chunks in its own loop, so it is tested on its own; this file is built only with HMMER. What these pin, and why, is
// in line_scan_batch_index_util.hpp.

#include "line_scan_batch_index_util.hpp"

#include "read_hmm.hpp"

#include "duckdb/main/database.hpp"

using namespace duckdb;
using namespace line_scan_test;

// read_hmm as one thread drives it, and the small model its test files copy (3,399 bytes, as table `model`, without its
// last line end, which the files' COPY puts back).
static Reader HmmReader(Connection &con) {
	Run(con, "CREATE TABLE model AS SELECT rtrim(content, E'\\n') AS t FROM read_text('data/hmmer/XYPPX.hmm')");
	return {"read_hmm", ReadHmmTableFunction::InitLocal, ReadHmmTableFunction::Execute,
	        [](DataChunk &output, idx_t row) {
		        return StringValue::Get(output.GetValue(0, row));
	        }};
}

TEST_CASE("read_hmm gives each chunk its own batch index, counted from 0 in the range of the file its rows came from",
          "[read_hmm][batch_index]") {
	DuckDB db(nullptr);
	Connection con(db);
	auto reader = HmmReader(con);
	// Each record is a copy of the small model, named f<file>r<n>; the file with no records is empty.
	LineFiles files(con, "hmm", "(SELECT replace(t, 'NAME  XYPPX', 'NAME  f' || f || 'r' || i) FROM model)", "");
	CheckReader(con, reader, files);
}

// The 16 MiB cap, in read_hmm's own loop (CheckCapChunks says what it pins). Each record is the small model with its
// name, XYPPX (5 bytes), made f<file>r<n>, and its description, 'XYPPX repeat' (12), x's that bring the model to 9,000
// bytes, line ends included, as read_hmm counts a model and as it lies on disk.
TEST_CASE("read_hmm ends a chunk once its models reach 16 MiB, and the file's next chunk takes the file's next index",
          "[read_hmm][batch_index]") {
	DuckDB db(nullptr);
	Connection con(db);
	auto reader = HmmReader(con);
	LineFiles files(con, "hmm",
	                "(SELECT replace(replace(t, 'NAME  XYPPX', 'NAME  f' || f || 'r' || i), 'DESC  XYPPX repeat', "
	                "'DESC  ' || repeat('x', 5618 - length('f' || f || 'r' || i))) FROM model)",
	                "", CAP_RECORDS);
	CheckCapChunks(con, reader, files, 9000);
}
