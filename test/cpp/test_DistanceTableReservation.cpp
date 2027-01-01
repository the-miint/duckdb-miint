// ReadDistanceTable (src/unifrac_function_common.cpp) builds a dense matrix on the
// extension's heap and reserves it with DuckDB's buffer manager
// (src/include/memory_reservation.hpp), so that memory_limit counts it.
//
// What has to hold, and why: the reservation is what the read holds. While the
// distances are read that is the matrix and a fill flag a pair; once the flags are
// freed, the matrix alone, for as long as the returned matrix lives; then nothing.
// Counting freed memory keeps it from DuckDB's own tables for the whole
// ordination, which then spill to disk, or refuse to load, for no reason; counting
// too little lets the process pass memory_limit.

#include <catch2/catch_test_macros.hpp>

#include "memory_reservation.hpp"
#include "unifrac_function_common.hpp"

#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"
#include "duckdb/storage/buffer_manager.hpp"

namespace {

using namespace duckdb;

// What the buffer manager counts as reserved by extensions
idx_t ReservedBytes(ClientContext &context) {
	for (const auto &info : BufferManager::GetBufferManager(context).GetMemoryUsageInfo()) {
		if (info.tag == MemoryTag::EXTENSION) {
			return info.size;
		}
	}
	return 0;
}

} // namespace

TEST_CASE("A memory reservation shrinks to what is still held, and releases it all when destroyed",
          "[unifrac][memory_reservation]") {
	DuckDB db(nullptr);
	Connection con(db);
	auto &context = *con.context;
	const idx_t before = ReservedBytes(context);
	{
		MemoryReservation reservation(context, 5000);
		REQUIRE(ReservedBytes(context) == before + 5000);
		reservation.ShrinkTo(4000);
		REQUIRE(ReservedBytes(context) == before + 4000);
		// it holds less than that already
		reservation.ShrinkTo(6000);
		REQUIRE(ReservedBytes(context) == before + 4000);
	}
	REQUIRE(ReservedBytes(context) == before);
}

TEST_CASE("A distance table's matrix stays reserved while it lives, without the fill flags the read freed",
          "[unifrac][memory_reservation]") {
	DuckDB db(nullptr);
	Connection con(db);
	REQUIRE_FALSE(con.Query("CREATE TABLE d AS SELECT a.i AS sample_a, b.i AS sample_b, (a.i + b.i + 1)::DOUBLE "
	                        "AS distance FROM range(50) a(i), range(50) b(i) WHERE a.i < b.i")
	                  ->HasError());
	// Every distance is what the buffer manager counts as reserved by extensions
	// when the read scans it, after the reservation is taken and before the flags
	// are freed, so the matrix records the reservation in its cells.
	REQUIRE_FALSE(con.Query("CREATE VIEW d_reserved AS SELECT sample_a, sample_b, (SELECT memory_usage_bytes FROM "
	                        "duckdb_memory() WHERE tag = 'EXTENSION')::DOUBLE AS distance FROM d")
	                  ->HasError());
	auto &context = *con.context;
	const idx_t before = ReservedBytes(context);
	// the read looks the table up in the catalog, as it does inside a query
	con.BeginTransaction();
	const idx_t matrix_bytes = 50 * 50 * sizeof(float);
	{
		const auto dist = unifrac_internal::ReadDistanceTable(context, "d", "test", /*threads=*/1);
		REQUIRE(dist.n_samples == 50);
		REQUIRE(ReservedBytes(context) == before + matrix_bytes);
	}
	REQUIRE(ReservedBytes(context) == before);
	{
		// during the read: the matrix and a fill flag a pair, 50 * 49 / 2 bytes
		// (exact in a float, as every byte count under 2^24 is)
		const auto dist = unifrac_internal::ReadDistanceTable(context, "d_reserved", "test", /*threads=*/1);
		REQUIRE(dist.matrix[1] == static_cast<float>(before + matrix_bytes + 50 * 49 / 2));
	}
	REQUIRE(ReservedBytes(context) == before);
	con.Commit();
}
