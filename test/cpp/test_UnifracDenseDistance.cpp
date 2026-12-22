#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "miint_parallel.hpp"
#include "unifrac_dense_distance.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using miint::unifrac::BuildDenseDistanceMatrix;
using miint::unifrac::DenseDistanceMatrixBuilder;
using miint::unifrac::DistanceEntry;

namespace {

// Canonical 3-sample id vector for the fixtures below.
const std::vector<std::string> kIds3 = {"A", "B", "C"};

} // namespace

TEST_CASE("BuildDenseDistanceMatrix fills a symmetric zero-diagonal matrix", "[unifrac][dense_distance]") {
	// Full upper triangle of a 3-sample matrix: (A,B), (A,C), (B,C).
	std::vector<DistanceEntry> entries = {{0, 1, 0.5}, {0, 2, 0.25}, {1, 2, 0.75}};
	auto m = BuildDenseDistanceMatrix(entries, 3, kIds3);
	REQUIRE(m.size() == 9);
	// Diagonal is definitionally zero.
	REQUIRE(m[0 * 3 + 0] == 0.0f);
	REQUIRE(m[1 * 3 + 1] == 0.0f);
	REQUIRE(m[2 * 3 + 2] == 0.0f);
	// Symmetric off-diagonal.
	REQUIRE(m[0 * 3 + 1] == 0.5f);
	REQUIRE(m[1 * 3 + 0] == 0.5f);
	REQUIRE(m[0 * 3 + 2] == 0.25f);
	REQUIRE(m[2 * 3 + 0] == 0.25f);
	REQUIRE(m[1 * 3 + 2] == 0.75f);
	REQUIRE(m[2 * 3 + 1] == 0.75f);
}

TEST_CASE("BuildDenseDistanceMatrix accepts a distance of exactly zero", "[unifrac][dense_distance]") {
	// A genuine off-diagonal zero (identical composition) must be distinguished
	// from an unfilled cell — the completeness check must still pass.
	std::vector<DistanceEntry> entries = {{0, 1, 0.0}, {0, 2, 0.25}, {1, 2, 0.75}};
	auto m = BuildDenseDistanceMatrix(entries, 3, kIds3);
	REQUIRE(m[0 * 3 + 1] == 0.0f);
	REQUIRE(m[1 * 3 + 0] == 0.0f);
}

TEST_CASE("BuildDenseDistanceMatrix ignores self-pairs", "[unifrac][dense_distance]") {
	// (A,A) is the diagonal — definitionally zero — and must not count toward
	// completeness nor overwrite anything.
	std::vector<DistanceEntry> entries = {{0, 0, 0.0}, {0, 1, 0.5}, {0, 2, 0.25}, {1, 2, 0.75}, {2, 2, 0.0}};
	auto m = BuildDenseDistanceMatrix(entries, 3, kIds3);
	REQUIRE(m[0 * 3 + 1] == 0.5f);
	REQUIRE(m[0 * 3 + 0] == 0.0f);
}

TEST_CASE("BuildDenseDistanceMatrix tolerates identical duplicates and (b,a) mirrors", "[unifrac][dense_distance]") {
	// The same unordered pair given twice with the same value — including the
	// reversed (b,a) orientation — is a no-op, not a conflict.
	std::vector<DistanceEntry> entries = {{0, 1, 0.5}, {1, 0, 0.5}, {0, 2, 0.25}, {1, 2, 0.75}, {2, 1, 0.75}};
	auto m = BuildDenseDistanceMatrix(entries, 3, kIds3);
	REQUIRE(m[0 * 3 + 1] == 0.5f);
	REQUIRE(m[1 * 3 + 2] == 0.75f);
}

TEST_CASE("BuildDenseDistanceMatrix rejects conflicting duplicates", "[unifrac][dense_distance]") {
	// Same unordered pair, two different values → the input is ambiguous and we
	// must fail loud rather than silently keep one.
	std::vector<DistanceEntry> entries = {{0, 1, 0.5}, {0, 1, 0.6}, {0, 2, 0.25}, {1, 2, 0.75}};
	REQUIRE_THROWS_AS(BuildDenseDistanceMatrix(entries, 3, kIds3), std::invalid_argument);
}

TEST_CASE("BuildDenseDistanceMatrix rejects a conflicting (b,a) mirror", "[unifrac][dense_distance]") {
	std::vector<DistanceEntry> entries = {{0, 1, 0.5}, {1, 0, 0.6}, {0, 2, 0.25}, {1, 2, 0.75}};
	REQUIRE_THROWS_AS(BuildDenseDistanceMatrix(entries, 3, kIds3), std::invalid_argument);
}

TEST_CASE("BuildDenseDistanceMatrix rejects negative distances", "[unifrac][dense_distance]") {
	std::vector<DistanceEntry> entries = {{0, 1, -0.1}, {0, 2, 0.25}, {1, 2, 0.75}};
	REQUIRE_THROWS_AS(BuildDenseDistanceMatrix(entries, 3, kIds3), std::invalid_argument);
}

TEST_CASE("BuildDenseDistanceMatrix names the FIRST gap in row-major order", "[unifrac][dense_distance]") {
	// n=4 with three gaps — (A,B), (A,C), (A,D) all missing — and three present
	// pairs (B,C), (B,D), (C,D). The contract is to name the first missing pair
	// in row-major upper-triangle order, which is (A,B). A weaker test with a
	// single gap could not tell "finds the first gap" from "finds any gap", so a
	// scan-order regression (column-major, unordered map) would slip through.
	const std::vector<std::string> ids4 = {"A", "B", "C", "D"};
	std::vector<DistanceEntry> entries = {{1, 2, 0.5}, {1, 3, 0.25}, {2, 3, 0.75}};
	try {
		BuildDenseDistanceMatrix(entries, 4, ids4);
		FAIL("expected std::invalid_argument");
	} catch (const std::invalid_argument &e) {
		const std::string msg = e.what();
		REQUIRE(msg.find("'A'") != std::string::npos);
		REQUIRE(msg.find("'B'") != std::string::npos);
		// The first gap is (A,B); C and D must not appear in the message.
		REQUIRE(msg.find("'C'") == std::string::npos);
		REQUIRE(msg.find("'D'") == std::string::npos);
	}
}

TEST_CASE("BuildDenseDistanceMatrix rejects non-finite distances", "[unifrac][dense_distance]") {
	// NaN/Inf would silently poison skbb_pcoa_fsvd_fp32 / skbb_permanova_fp32,
	// and NaN specifically breaks the identical-duplicate check (NaN != NaN), so
	// it must be rejected up front rather than stored.
	const double nan_v = std::numeric_limits<double>::quiet_NaN();
	const double inf_v = std::numeric_limits<double>::infinity();
	std::vector<DistanceEntry> with_nan = {{0, 1, nan_v}, {0, 2, 0.25}, {1, 2, 0.75}};
	std::vector<DistanceEntry> with_inf = {{0, 1, inf_v}, {0, 2, 0.25}, {1, 2, 0.75}};
	REQUIRE_THROWS_AS(BuildDenseDistanceMatrix(with_nan, 3, kIds3), std::invalid_argument);
	REQUIRE_THROWS_AS(BuildDenseDistanceMatrix(with_inf, 3, kIds3), std::invalid_argument);
}

TEST_CASE("BuildDenseDistanceMatrix rejects a nonzero self-distance", "[unifrac][dense_distance]") {
	// A zero self-pair is the (ignored) diagonal; a nonzero one is contradictory
	// input (the diagonal is definitionally zero) and must fail loud, not be
	// silently discarded.
	std::vector<DistanceEntry> entries = {{0, 0, 3.7}, {0, 1, 0.5}, {0, 2, 0.25}, {1, 2, 0.75}};
	REQUIRE_THROWS_AS(BuildDenseDistanceMatrix(entries, 3, kIds3), std::invalid_argument);
}

TEST_CASE("BuildDenseDistanceMatrix rejects out-of-range indices", "[unifrac][dense_distance]") {
	// An index >= n must throw cleanly rather than read/write out of bounds —
	// this header is DuckDB-free and callable directly.
	std::vector<DistanceEntry> entries = {{0, 3, 0.5}, {0, 2, 0.25}, {1, 2, 0.75}};
	REQUIRE_THROWS_AS(BuildDenseDistanceMatrix(entries, 3, kIds3), std::invalid_argument);
}

TEST_CASE("BuildDenseDistanceMatrix rejects an ids/n size mismatch", "[unifrac][dense_distance]") {
	// ids must describe exactly n samples; a mismatch is a caller-contract bug
	// that would otherwise index ids out of bounds in an error message.
	std::vector<DistanceEntry> entries = {{0, 1, 0.5}, {0, 2, 0.25}, {1, 2, 0.75}};
	const std::vector<std::string> ids2 = {"A", "B"};
	REQUIRE_THROWS_AS(BuildDenseDistanceMatrix(entries, 3, ids2), std::invalid_argument);
}

TEST_CASE("BuildDenseDistanceMatrix requires at least two samples", "[unifrac][dense_distance]") {
	// A 0- or 1-sample matrix has no unordered pairs; ordination and PERMANOVA
	// are both undefined, so this is an error rather than an empty result.
	std::vector<DistanceEntry> none;
	REQUIRE_THROWS_AS(BuildDenseDistanceMatrix(none, 0, {}), std::invalid_argument);
	REQUIRE_THROWS_AS(BuildDenseDistanceMatrix(none, 1, {"A"}), std::invalid_argument);
}

// ── DenseDistanceMatrixBuilder — the incremental form ────────────────────────
//
// WHY this exists: the batch entry point needs the caller to hold every entry in
// memory before the fill starts, which is O(N^2) heap on top of the matrix — the
// dominant cost for a condensed COO of a large distance table. The builder lets a
// streaming reader write cells as rows arrive and keep nothing per-row. The two
// forms MUST agree exactly (the batch function is a wrapper over the builder), so
// these tests pin equivalence and that every validation fires at the same point
// in the lifecycle.

TEST_CASE("DenseDistanceMatrixBuilder matches the batch result cell for cell", "[unifrac][dense_distance]") {
	// The equivalence that lets ReadDistanceTable stream without changing output.
	std::vector<DistanceEntry> entries = {{0, 1, 0.5}, {0, 2, 0.25}, {1, 2, 0.75}};
	const auto batch = BuildDenseDistanceMatrix(entries, 3, kIds3);

	DenseDistanceMatrixBuilder builder(3, kIds3);
	for (const auto &e : entries) {
		builder.Add(e.i, e.j, e.distance);
	}
	const auto streamed = builder.Finish();

	REQUIRE(streamed.size() == batch.size());
	for (size_t k = 0; k < batch.size(); ++k) {
		REQUIRE(streamed[k] == batch[k]);
	}
}

TEST_CASE("DenseDistanceMatrixBuilder tolerates duplicates and mirrors, ignores self-pairs",
          "[unifrac][dense_distance]") {
	// Same tolerance rules as the batch form: a repeated unordered pair with the
	// same value is a no-op, and a zero self-pair is the (ignored) diagonal.
	DenseDistanceMatrixBuilder builder(3, kIds3);
	builder.Add(0, 1, 0.5);
	builder.Add(1, 0, 0.5); // mirror, identical value
	builder.Add(0, 0, 0.0); // diagonal, ignored
	builder.Add(0, 2, 0.25);
	builder.Add(1, 2, 0.75);
	const auto m = builder.Finish();
	REQUIRE(m[0 * 3 + 1] == 0.5f);
	REQUIRE(m[1 * 3 + 0] == 0.5f);
	REQUIRE(m[0 * 3 + 0] == 0.0f);
}

TEST_CASE("DenseDistanceMatrixBuilder rejects an entry wrong on its own at Add", "[unifrac][dense_distance]") {
	// A streaming reader must fail on the offending ROW, while the row is still
	// the thing being processed — deferring to Finish would lose which input was
	// at fault. Each of these is the per-entry validation the batch form applies.
	const double nan_v = std::numeric_limits<double>::quiet_NaN();
	const double inf_v = std::numeric_limits<double>::infinity();
	{
		DenseDistanceMatrixBuilder b(3, kIds3);
		REQUIRE_THROWS_AS(b.Add(0, 3, 0.5), std::invalid_argument); // index >= n
	}
	{
		DenseDistanceMatrixBuilder b(3, kIds3);
		REQUIRE_THROWS_AS(b.Add(0, 1, nan_v), std::invalid_argument);
	}
	{
		DenseDistanceMatrixBuilder b(3, kIds3);
		REQUIRE_THROWS_AS(b.Add(0, 1, inf_v), std::invalid_argument);
	}
	{
		DenseDistanceMatrixBuilder b(3, kIds3);
		REQUIRE_THROWS_AS(b.Add(0, 1, -0.5), std::invalid_argument);
	}
	{
		DenseDistanceMatrixBuilder b(3, kIds3);
		REQUIRE_THROWS_AS(b.Add(0, 0, 3.7), std::invalid_argument); // nonzero self-distance
	}
}

TEST_CASE("DenseDistanceMatrixBuilder records a conflict at Add and reports it once the entries are in",
          "[unifrac][dense_distance]") {
	// A conflict is reported as the lowest conflicting pair, which only the whole
	// stream settles; so an entry wrong on its own, later in the stream, is still
	// reported at its row, before the conflict.
	DenseDistanceMatrixBuilder b(3, kIds3);
	b.Add(0, 1, 0.5);
	b.Add(1, 0, 0.9); // recorded, not thrown
	REQUIRE_THROWS_WITH(b.Add(1, 2, -0.5), "negative distance -0.500000 between 'B' and 'C'");
	REQUIRE_THROWS_WITH(b.CheckConflicts(), "conflicting distances for pair ('A', 'B')");
	REQUIRE_THROWS_WITH(b.Finish(), "conflicting distances for pair ('A', 'B')");
}

TEST_CASE("DenseDistanceMatrixBuilder reports an incomplete matrix at Finish", "[unifrac][dense_distance]") {
	// Completeness is only knowable once the stream ends, so unlike the value
	// checks it must surface from Finish — and must name the first missing pair in
	// row-major order, exactly as the batch form does.
	DenseDistanceMatrixBuilder builder(3, kIds3);
	builder.Add(0, 1, 0.5);
	builder.Add(1, 2, 0.75); // (A,C) never provided
	try {
		builder.Finish();
		FAIL("expected an incomplete-matrix throw");
	} catch (const std::invalid_argument &e) {
		const std::string msg = e.what();
		REQUIRE(msg.find("incomplete distance matrix") != std::string::npos);
		REQUIRE(msg.find("'A'") != std::string::npos);
		REQUIRE(msg.find("'C'") != std::string::npos);
	}
}

TEST_CASE("DenseDistanceMatrixBuilder validates its contract at construction", "[unifrac][dense_distance]") {
	// n < 2 and an ids/n mismatch are caller-contract bugs; catching them at
	// construction means the N^2 allocation never happens on a bad contract.
	REQUIRE_THROWS_AS(DenseDistanceMatrixBuilder(1, {"A"}), std::invalid_argument);
	REQUIRE_THROWS_AS(DenseDistanceMatrixBuilder(3, {"A", "B"}), std::invalid_argument);
}

// ── Shared fill: AddShared from several threads, then Merge each shard ──

namespace {

std::vector<std::string> Ids(uint32_t n) {
	std::vector<std::string> ids;
	for (uint32_t i = 0; i < n; ++i) {
		ids.push_back("s" + std::to_string(i));
	}
	return ids;
}

// Every unordered pair once, shuffled, half of them as (b,a), plus some repeats.
std::vector<miint::unifrac::DistanceEntry> Shuffled(uint32_t n, uint32_t seed) {
	std::mt19937 rng(seed);
	std::vector<miint::unifrac::DistanceEntry> entries;
	for (uint32_t i = 0; i < n; ++i) {
		for (uint32_t j = i + 1; j < n; ++j) {
			const double d = static_cast<double>(rng() % 100000) / 99999.0;
			entries.push_back(rng() % 2 ? miint::unifrac::DistanceEntry {i, j, d}
			                            : miint::unifrac::DistanceEntry {j, i, d});
		}
	}
	const size_t unique = entries.size();
	for (size_t k = 0; k < unique / 7; ++k) {
		auto e = entries[rng() % unique];
		std::swap(e.i, e.j);
		entries.push_back(e);
	}
	std::shuffle(entries.begin(), entries.end(), rng);
	return entries;
}

// Fill `builder` from `entries` cut into `pieces` shards, one dispatch item each.
void FillShared(DenseDistanceMatrixBuilder &builder, const std::vector<miint::unifrac::DistanceEntry> &entries,
                int pieces, miint::WorkerPool &pool) {
	std::vector<DenseDistanceMatrixBuilder::Shard> shards(static_cast<size_t>(pieces));
	pool.Dispatch(pieces, [&](int c) {
		const size_t lo = entries.size() * static_cast<size_t>(c) / static_cast<size_t>(pieces);
		const size_t hi = entries.size() * static_cast<size_t>(c + 1) / static_cast<size_t>(pieces);
		for (size_t k = lo; k < hi; ++k) {
			builder.AddShared(entries[k].i, entries[k].j, entries[k].distance, shards[static_cast<size_t>(c)]);
		}
	});
	builder.Merge(shards);
}

void CheckSharedAgainstSerial(uint32_t n, uint32_t seed) {
	const auto ids = Ids(n);
	const auto entries = Shuffled(n, seed);
	DenseDistanceMatrixBuilder serial(n, ids);
	for (const auto &e : entries) {
		serial.Add(e.i, e.j, e.distance);
	}
	const auto want = serial.Finish();
	for (int threads : {1, 2, 4, 8}) {
		miint::WorkerPool pool(threads);
		DenseDistanceMatrixBuilder shared(n, ids);
		FillShared(shared, entries, 37, pool);
		REQUIRE(shared.Finish(&pool) == want);
		// A build without threads, or a pids limit, gives the pool fewer than were asked
		// for; with more than one, the work reached them.
		if (threads > 1 && pool.Threads() == 1) {
			WARN("no worker threads: the shared fill ran on one");
		}
		REQUIRE(pool.Threads() <= threads);
		REQUIRE((pool.Threads() == 1) == (pool.Dispatches() == 0));
	}
	// the serial matrix is the symmetric one the entries give
	for (const auto &e : entries) {
		REQUIRE(want[static_cast<size_t>(e.i) * n + e.j] == want[static_cast<size_t>(e.j) * n + e.i]);
		REQUIRE(static_cast<float>(want[static_cast<size_t>(e.i) * n + e.j]) == static_cast<float>(e.distance));
	}
	for (uint32_t i = 0; i < n; ++i) {
		REQUIRE(want[static_cast<size_t>(i) * n + i] == 0);
	}
}

} // namespace

TEST_CASE("AddShared from several threads builds the serial matrix", "[unifrac][dense_distance]") {
	// sizes around the 64-sample tiles the matrix is mirrored in
	for (uint32_t n : {2u, 3u, 17u, 63u, 64u, 65u, 130u, 301u}) {
		CheckSharedAgainstSerial(n, n);
	}
}

TEST_CASE("A conflict that AddShared deferred is reported, whichever thread came first", "[unifrac][dense_distance]") {
	const auto ids = Ids(4);
	auto entries = Shuffled(4, 9);
	// The same pair again, its other orientation, with a different value; spread over
	// every shard position so the first claim lands on either side.
	for (size_t at = 0; at <= entries.size(); at += 2) {
		auto with_conflict = entries;
		const auto e = entries[0];
		with_conflict.insert(with_conflict.begin() + static_cast<std::ptrdiff_t>(at),
		                     miint::unifrac::DistanceEntry {e.j, e.i, e.distance + 0.25});
		miint::WorkerPool pool(4);
		miint::unifrac::DenseDistanceMatrixBuilder builder(4, ids);
		bool threw = false;
		try {
			FillShared(builder, with_conflict, 5, pool);
			builder.Finish();
		} catch (const std::invalid_argument &err) {
			threw = true;
			const std::string pair = "('" + ids[std::min(e.i, e.j)] + "', '" + ids[std::max(e.i, e.j)] + "')";
			REQUIRE(std::string(err.what()) == "conflicting distances for pair " + pair);
		}
		REQUIRE(threw);
	}
}

TEST_CASE("AddShared validates each entry as Add does", "[unifrac][dense_distance]") {
	const auto ids = Ids(3);
	miint::unifrac::DenseDistanceMatrixBuilder builder(3, ids);
	miint::unifrac::DenseDistanceMatrixBuilder::Shard shard;
	REQUIRE_THROWS_WITH(builder.AddShared(0, 1, -0.5, shard), "negative distance -0.500000 between 's0' and 's1'");
	REQUIRE_THROWS_AS(builder.AddShared(0, 3, 0.5, shard), std::invalid_argument);
	REQUIRE_THROWS_AS(builder.AddShared(1, 1, 0.5, shard), std::invalid_argument);
	builder.AddShared(1, 1, 0.0, shard); // a zero self-distance is ignored
	builder.AddShared(0, 1, 0.5, shard);
	builder.AddShared(0, 2, 0.5, shard);
	std::vector<miint::unifrac::DenseDistanceMatrixBuilder::Shard> shards {std::move(shard)};
	builder.Merge(shards);
	REQUIRE_THROWS_WITH(builder.Finish(), "incomplete distance matrix: no distance provided for pair ('s1', 's2')");
}

TEST_CASE("A duplicate is compared as a float, in any order and on any thread", "[unifrac][dense_distance]") {
	// Two distances a float rounds together are one distance in the matrix, which
	// cannot hold them apart, so they do not conflict, and which came first does
	// not matter.
	const auto ids = Ids(3);
	const double low = 0.1;
	const double high = std::nextafter(0.1, 1.0);
	REQUIRE(static_cast<float>(low) == static_cast<float>(high));
	const std::vector<miint::unifrac::DistanceEntry> rest = {{0, 2, 0.5}, {1, 2, 0.25}};
	for (int order = 0; order < 2; ++order) {
		std::vector<miint::unifrac::DistanceEntry> entries = rest;
		entries.push_back({0, 1, order ? low : high});
		entries.push_back({1, 0, order ? high : low});

		miint::unifrac::DenseDistanceMatrixBuilder serial(3, ids);
		for (const auto &e : entries) {
			serial.Add(e.i, e.j, e.distance);
		}
		const auto m = serial.Finish();
		REQUIRE(m[1] == static_cast<float>(low));
		REQUIRE(m[3] == static_cast<float>(low));

		for (int threads : {2, 4}) {
			miint::WorkerPool pool(threads);
			miint::unifrac::DenseDistanceMatrixBuilder shared(3, ids);
			FillShared(shared, entries, 4, pool);
			REQUIRE(shared.Finish() == m);
		}
	}
}

TEST_CASE("A conflict is reported as the first conflicting pair in index order, serially and on any thread",
          "[unifrac][dense_distance]") {
	const auto ids = Ids(40);
	const auto entries = Shuffled(40, 21);
	// two pairs given twice with different values, in either orientation
	auto with_conflicts = entries;
	with_conflicts.push_back({30, 5, 0.75});
	with_conflicts.insert(with_conflicts.begin() + 100, {12, 3, 0.75});
	with_conflicts.insert(with_conflicts.begin() + 400, {9, 31, 0.75});
	for (int threads : {1, 2, 4, 8}) {
		for (int pieces : {1, 3, 16, 64}) {
			miint::WorkerPool pool(threads);
			miint::unifrac::DenseDistanceMatrixBuilder builder(40, ids);
			// Merge records the conflicts, as Add does; CheckConflicts reports them
			FillShared(builder, with_conflicts, pieces, pool);
			REQUIRE_THROWS_WITH(builder.CheckConflicts(), "conflicting distances for pair ('s3', 's12')");
		}
	}
	// A serial fill names the same pair when the conflicts come highest first, each
	// found as its repeat is added: Add records them, and the lowest is reported
	// once the entries are in.
	auto highest_first = entries;
	highest_first.push_back({30, 5, 0.75});
	highest_first.push_back({9, 31, 0.75});
	highest_first.push_back({12, 3, 0.75});
	miint::unifrac::DenseDistanceMatrixBuilder serial(40, ids);
	for (const auto &e : highest_first) {
		serial.Add(e.i, e.j, e.distance);
	}
	REQUIRE_THROWS_WITH(serial.Finish(), "conflicting distances for pair ('s3', 's12')");
}

TEST_CASE("Each pair has a fill flag of its own: any one pair left out is the one reported missing",
          "[unifrac][dense_distance]") {
	// The flags are packed one a pair, not one a cell. Two pairs sharing a flag
	// would show here: the second written would be taken for a repeat of the first
	// (a conflict, as the values differ), and leaving either out would go unseen.
	const uint32_t n = 7;
	const auto ids = Ids(n);
	for (uint32_t skip_i = 0; skip_i < n; ++skip_i) {
		for (uint32_t skip_j = skip_i + 1; skip_j < n; ++skip_j) {
			miint::unifrac::DenseDistanceMatrixBuilder builder(n, ids);
			for (uint32_t i = 0; i < n; ++i) {
				for (uint32_t j = i + 1; j < n; ++j) {
					if (i != skip_i || j != skip_j) {
						builder.Add(j, i, 1.0 + i * n + j);
					}
				}
			}
			builder.CheckConflicts();
			REQUIRE_THROWS_WITH(builder.Finish(), "incomplete distance matrix: no distance provided for pair ('" +
			                                          ids[skip_i] + "', '" + ids[skip_j] + "')");
		}
	}
}
