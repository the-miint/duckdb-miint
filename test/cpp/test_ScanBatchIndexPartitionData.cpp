// The get_partition_data shared by the readers that keep a BatchIndexCursor (scan_batch_index.hpp): it reads the cursor
// from the reader's local state, so a reader that keeps its cursor under the shared member name gets the callback
// without writing one. It takes a ClientContext, which only a running DuckDB gives, so it is tested here, in
// tests_duckdb.

#include <catch2/catch_test_macros.hpp>

#include "scan_batch_index.hpp"

#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"

using namespace duckdb;

namespace {

// A reader's local state, as the shared callback expects it.
struct CursorLocalState : public LocalTableFunctionState {
	BatchIndexCursor batch_index_cursor;
};

} // namespace

TEST_CASE("The shared get_partition_data returns the index of the chunk the local state's cursor finished last",
          "[batch_index]") {
	DuckDB db(nullptr);
	Connection con(db);
	CursorLocalState local;
	const idx_t stride = 100;
	local.batch_index_cursor.Claim(3);
	local.batch_index_cursor.FinishChunk(stride);
	local.batch_index_cursor.FinishChunk(stride);
	auto partition_info = OperatorPartitionInfo::BatchIndex();
	TableFunctionGetPartitionInput input(nullptr, &local, nullptr, partition_info);
	REQUIRE(ScanBatchIndex::GetPartitionData<CursorLocalState>(*con.context, input).batch_index == 3 * stride + 1);
}

TEST_CASE("The shared get_partition_data refuses partition columns", "[batch_index]") {
	// Partition columns are partition data these readers do not have; an InternalException would invalidate the
	// database on DuckDB v2, so the refusal is NotImplementedException.
	DuckDB db(nullptr);
	Connection con(db);
	CursorLocalState local;
	local.batch_index_cursor.Claim(0);
	local.batch_index_cursor.FinishChunk(10);
	auto partition_info = OperatorPartitionInfo::PartitionColumns({0});
	TableFunctionGetPartitionInput input(nullptr, &local, nullptr, partition_info);
	REQUIRE_THROWS_AS(ScanBatchIndex::GetPartitionData<CursorLocalState>(*con.context, input), NotImplementedException);
}
