#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <limits>
#include <mutex>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// POSIX-only calls used by a test below (a resource limit in a forked child); that test is
// compiled out elsewhere.
#if !defined(_WIN32) && !defined(__EMSCRIPTEN__)
#include <sys/resource.h>
#include <sys/wait.h>
#include <system_error>
#include <thread>
#include <unistd.h>
#endif

#include "ordination.h" // skbb_pcoa_fsvd_fp32

#include "procrustes_core.hpp" // FullDisparity — frame-invariant M^2 for the oracle comparison
#include "progressive_pcoa_core.hpp"
#include "unifrac_omp_scope.hpp" // OmpThreadPin

using Catch::Approx;
using miint::procrustes::FullDisparity;
using miint::progressive::DistanceBlock;
using miint::progressive::ProgressivePcoaResult;
using miint::progressive::RunProgressivePcoa;

namespace {

// A synthetic Euclidean oracle: known points in R^d_true, from which an exact
// Euclidean distance matrix is built. Classical PCoA of a Euclidean distance
// matrix recovers the original configuration (up to a similarity transform), so
// the full PCoA is a ground truth the progressive result must match to within a
// procrustes disparity M^2 — the same correctness criterion as the origin PoC
// (2025.07.30-progressive-pcoa/poc.py), which scores progressive vs full via
// q2 procrustes_analysis.
struct Oracle {
	uint32_t n;
	uint32_t d_true;
	std::vector<std::string> ids; // "s0000".. — lexicographically stable
	std::vector<double> points;   // n * d_true row-major
	std::vector<float> dm;        // n * n row-major fp32 Euclidean distances
	std::unordered_map<std::string, uint32_t> index;
};

// An oracle over given points (ids.size() × d_true, row-major) and their exact
// Euclidean distances.
Oracle OracleFromPoints(std::vector<std::string> ids, std::vector<double> points, uint32_t d_true) {
	Oracle o;
	o.n = static_cast<uint32_t>(ids.size());
	o.d_true = d_true;
	o.ids = std::move(ids);
	o.points = std::move(points);
	REQUIRE(o.points.size() == static_cast<size_t>(o.n) * d_true);
	const uint32_t n = o.n;
	for (uint32_t i = 0; i < n; ++i) {
		o.index.emplace(o.ids[i], i);
	}
	o.dm.resize(static_cast<size_t>(n) * n, 0.0f);
	for (uint32_t i = 0; i < n; ++i) {
		for (uint32_t j = i + 1; j < n; ++j) {
			double acc = 0.0;
			for (uint32_t k = 0; k < d_true; ++k) {
				const double diff = o.points[i * d_true + k] - o.points[j * d_true + k];
				acc += diff * diff;
			}
			const float dist = static_cast<float>(std::sqrt(acc));
			o.dm[i * n + j] = dist;
			o.dm[j * n + i] = dist;
		}
	}
	return o;
}

Oracle MakeEuclideanOracle(uint32_t n, uint32_t d_true, uint64_t seed) {
	std::mt19937_64 rng(seed);
	std::uniform_real_distribution<double> u(-5.0, 5.0);
	std::vector<double> points(static_cast<size_t>(n) * d_true);
	std::vector<std::string> ids;
	ids.reserve(n);
	for (uint32_t i = 0; i < n; ++i) {
		for (uint32_t k = 0; k < d_true; ++k) {
			points[i * d_true + k] = u(rng);
		}
		char buf[16];
		std::snprintf(buf, sizeof(buf), "s%04u", i);
		ids.emplace_back(buf);
	}
	return OracleFromPoints(std::move(ids), std::move(points), d_true);
}

// The backend's own output for the oracle's full matrix, as skbb_pcoa_fsvd_fp32
// returns it: fp32 eigenvalues (magnitudes) and an n × n_dims row-major coordinate
// matrix in the oracle's id order.
struct Ordination {
	std::vector<float> eig, coords;
};

Ordination OrdinateWithSkbb(const Oracle &o, uint32_t n_dims, int seed) {
	Ordination out;
	out.eig.resize(n_dims);
	out.coords.resize(static_cast<size_t>(o.n) * n_dims);
	std::vector<float> prop(n_dims);
	skbb_pcoa_fsvd_fp32(o.n, o.dm.data(), n_dims, seed, out.eig.data(), out.coords.data(), prop.data());
	return out;
}

// Full-matrix PCoA (the ground truth), returned as an n × n_dims row-major double
// matrix in the oracle's id order.
std::vector<double> FullPcoa(const Oracle &o, uint32_t n_dims, int seed) {
	const Ordination ord = OrdinateWithSkbb(o, n_dims, seed);
	return std::vector<double>(ord.coords.begin(), ord.coords.end());
}

// Slice the oracle's precomputed full DM into a dense block over exactly the
// requested ids (in the requested order). Stands in for the real block sources:
// a COO slice (progressive_pcoa_from_distances) or an on-the-fly UniFrac compute
// (progressive_pcoa_from_unifrac).
DistanceBlock SliceBlock(const Oracle &o, const std::vector<std::string> &requested) {
	DistanceBlock block;
	block.ids = requested;
	const uint32_t m = static_cast<uint32_t>(requested.size());
	block.matrix.resize(static_cast<size_t>(m) * m, 0.0f);
	for (uint32_t r = 0; r < m; ++r) {
		const uint32_t ri = o.index.at(requested[r]);
		for (uint32_t c = 0; c < m; ++c) {
			const uint32_t ci = o.index.at(requested[c]);
			block.matrix[static_cast<size_t>(r) * m + c] = o.dm[static_cast<size_t>(ri) * o.n + ci];
		}
	}
	return block;
}

// Reassemble a progressive result into an n × d row-major matrix in the oracle's
// id order (so it lines up row-for-row with the full-PCoA ground truth), while
// asserting every (sample, axis) appears exactly once.
std::vector<double> AssembleInOracleOrder(const Oracle &o, const ProgressivePcoaResult &result, uint32_t d) {
	std::vector<double> out(static_cast<size_t>(o.n) * d);
	std::vector<int> filled(static_cast<size_t>(o.n) * d, 0);
	for (const auto &c : result.coords) {
		auto it = o.index.find(c.sample_id);
		REQUIRE(it != o.index.end());
		REQUIRE(c.axis >= 0);
		REQUIRE(static_cast<uint32_t>(c.axis) < d);
		const size_t pos = static_cast<size_t>(it->second) * d + static_cast<uint32_t>(c.axis);
		REQUIRE(filled[pos] == 0); // no duplicate (sample, axis)
		filled[pos] = 1;
		out[pos] = c.coordinate;
	}
	for (int f : filled) {
		REQUIRE(f == 1);
	}
	return out;
}

} // namespace

TEST_CASE("progressive PCoA matches full PCoA on a Euclidean oracle", "[progressive]") {
	const uint32_t n = 60, d_true = 3, n_dims = 3;
	const int seed = 42;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/12345);

	// Ground truth: PCoA over the whole distance matrix.
	const std::vector<double> full = FullPcoa(oracle, n_dims, seed);

	// Anchors = first 15 ids; the rest stream in batches of 20 (→ 20, 20, 5).
	const uint32_t a = 15, batch_size = 20;
	std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end());

	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};
	const ProgressivePcoaResult result =
	    RunProgressivePcoa(anchors, remaining, n_dims, batch_size, seed, /*n_threads=*/1, provider);

	// Every sample gets every axis exactly once.
	REQUIRE(result.d == n_dims);
	REQUIRE(result.coords.size() == static_cast<size_t>(n) * n_dims);
	REQUIRE(result.eigvals.size() == n_dims);
	REQUIRE(result.proportion_explained.size() == n_dims);

	// Reassemble into oracle id order so it lines up row-for-row with `full`.
	const std::vector<double> prog = AssembleInOracleOrder(oracle, result, n_dims);

	// The two ordinations describe the same points, so they must coincide up to a
	// similarity transform: the procrustes disparity is ~0 (only FSVD numerical
	// error) for an exactly-Euclidean oracle. Observed here ~1.6e-13; the 1e-6
	// bound leaves generous headroom for cross-platform fp32/FSVD rounding while
	// still asserting "progressive reproduces full PCoA to numerical precision".
	const double m2 = FullDisparity(full.data(), prog.data(), n, n_dims);
	INFO("progressive-vs-full procrustes M^2 = " << m2);
	REQUIRE(m2 < 1e-6);
}

TEST_CASE("progressive PCoA anchors are batch-size invariant; quality does not compound", "[progressive]") {
	// The reference frame is fixed by the anchors alone, and each batch is aligned
	// to it independently — so the anchor coordinates must be identical regardless
	// of how the remaining samples are batched, and overall accuracy must not
	// degrade with more (smaller) batches. This pins the "errors don't compound"
	// design claim.
	const uint32_t n = 80, d_true = 3, n_dims = 3, a = 20;
	const int seed = 7;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/999);
	const std::vector<double> full = FullPcoa(oracle, n_dims, seed);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end());
	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};

	// Many small batches vs a single batch covering all 60 remaining samples.
	const ProgressivePcoaResult many =
	    RunProgressivePcoa(anchors, remaining, n_dims, /*batch_size=*/12, seed, /*n_threads=*/1, provider);
	const ProgressivePcoaResult one =
	    RunProgressivePcoa(anchors, remaining, n_dims, /*batch_size=*/1000, seed, /*n_threads=*/1, provider);

	const std::vector<double> prog_many = AssembleInOracleOrder(oracle, many, n_dims);
	const std::vector<double> prog_one = AssembleInOracleOrder(oracle, one, n_dims);

	// Both track the ground truth tightly, independent of batch size.
	REQUIRE(FullDisparity(full.data(), prog_many.data(), n, n_dims) < 1e-6);
	REQUIRE(FullDisparity(full.data(), prog_one.data(), n, n_dims) < 1e-6);

	// Anchor coordinates are byte-for-byte independent of batching: same anchors +
	// same seed → same reference PCoA → same standardized anchor frame.
	for (uint32_t i = 0; i < a; ++i) {
		const size_t base = static_cast<size_t>(i) * n_dims;
		for (uint32_t k = 0; k < n_dims; ++k) {
			REQUIRE(prog_many[base + k] == Approx(prog_one[base + k]).margin(1e-12));
		}
	}

	// eigenvalues/proportions come from the anchor reference PCoA — also batch-invariant.
	REQUIRE(many.eigvals.size() == n_dims);
	for (uint32_t k = 0; k < n_dims; ++k) {
		REQUIRE(many.eigvals[k] == Approx(one.eigvals[k]).margin(1e-9));
		REQUIRE(many.proportion_explained[k] == Approx(one.proportion_explained[k]).margin(1e-9));
	}
}

TEST_CASE("progressive PCoA reports each batch's anchor-overlap disparity", "[progressive]") {
	// WHY this exists: at the scale progressive PCoA is for, a user cannot check the
	// result against a full PCoA — so the run must carry its own quality evidence.
	// Each batch is placed into the reference frame by a procrustes fit on the
	// anchor overlap, and that fit's disparity is already computed internally. It is
	// the per-batch measure of "did this batch's local geometry agree with the
	// reference frame", and reporting it turns an unverifiable run into an
	// auditable one. On a Euclidean oracle every batch's geometry is exactly
	// consistent, so every disparity must be ~0.
	const uint32_t n = 80, d_true = 3, n_dims = 3, a = 20;
	const int seed = 7;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/4242);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end());
	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};

	const ProgressivePcoaResult r =
	    RunProgressivePcoa(anchors, remaining, n_dims, /*batch_size=*/15, seed, /*n_threads=*/1, provider);

	// 60 remaining samples in batches of 15 → exactly 4 batches, reported in order.
	REQUIRE(r.batches.size() == 4);
	uint32_t counted = 0;
	for (size_t b = 0; b < r.batches.size(); ++b) {
		REQUIRE(r.batches[b].batch == static_cast<int32_t>(b));
		REQUIRE(r.batches[b].n_samples == 15);
		// Exact Euclidean geometry → the anchor overlap fits the reference frame
		// essentially perfectly. A nonzero value here is the signal a user acts on.
		REQUIRE(r.batches[b].anchor_m2 < 1e-9);
		counted += r.batches[b].n_samples;
	}
	REQUIRE(counted == remaining.size());
}

TEST_CASE("progressive PCoA batch disparity rises when a batch disagrees with the frame", "[progressive]") {
	// The complement of the test above: the diagnostic must be able to FAIL. A
	// disparity that is always ~0 would be decoration, not evidence. Here one
	// batch's block is served with its non-anchor distances corrupted (scrambled
	// against the anchors), so its local geometry genuinely contradicts the
	// reference frame — that batch's disparity must stand out from the rest.
	const uint32_t n = 80, d_true = 3, n_dims = 3, a = 20;
	const int seed = 7;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/4242);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end());

	// Corrupt only the LAST batch's request (its first non-anchor id identifies it):
	// rotate the anchor block's rows so the anchors' mutual geometry is wrong for
	// that block alone.
	const std::string poisoned_first_id = remaining[45]; // batch 3 of 4 with batch_size=15
	const auto provider = [&](const std::vector<std::string> &req) {
		DistanceBlock blk = SliceBlock(oracle, req);
		if (!req.empty() && req[0] == poisoned_first_id) {
			const uint32_t m = static_cast<uint32_t>(req.size());
			// Swap two anchor rows/cols — a valid symmetric matrix, but one whose
			// anchor configuration no longer matches the reference block's.
			const uint32_t i = m - 1, j = m - 2;
			for (uint32_t c = 0; c < m; ++c) {
				std::swap(blk.matrix[static_cast<size_t>(i) * m + c], blk.matrix[static_cast<size_t>(j) * m + c]);
			}
			for (uint32_t rr = 0; rr < m; ++rr) {
				std::swap(blk.matrix[static_cast<size_t>(rr) * m + i], blk.matrix[static_cast<size_t>(rr) * m + j]);
			}
		}
		return blk;
	};

	const ProgressivePcoaResult r =
	    RunProgressivePcoa(anchors, remaining, n_dims, /*batch_size=*/15, seed, /*n_threads=*/1, provider);
	REQUIRE(r.batches.size() == 4);
	// The clean batches stay ~0; the poisoned one is orders of magnitude worse.
	REQUIRE(r.batches[0].anchor_m2 < 1e-9);
	REQUIRE(r.batches[1].anchor_m2 < 1e-9);
	REQUIRE(r.batches[2].anchor_m2 < 1e-9);
	REQUIRE(r.batches[3].anchor_m2 > 1e-6);
}

namespace {

// One batch of 2-D points, its anchors a00.. and its other samples b00.., with the
// diagnostics it should report. Expected values are exact up to float64, from
// test/scripts/gen_anchor_conditioning_oracle.py (numpy 1.26.4, dense eigh PCoA),
// to 12 significant digits; the run's fp32 ordinations reproduce them to `rel_tol`.
struct ConditioningFixture {
	const char *name;
	std::vector<double> anchors; // a × 2 row-major
	std::vector<double> batch;   // b × 2 row-major
	uint32_t n_dims;
	double scale;
	double leverage; // +inf when the anchors do not determine some placement
	uint32_t anchor_rank;
	double rel_tol; // on scale and leverage
	double max_m2;  // the exact anchor_m2 is 0 for every fixture
};

miint::progressive::BatchDiagnostic RunFixtureAsOneBatch(const ConditioningFixture &f) {
	const uint32_t a = static_cast<uint32_t>(f.anchors.size() / 2);
	const uint32_t b = static_cast<uint32_t>(f.batch.size() / 2);
	std::vector<std::string> ids;
	for (uint32_t i = 0; i < a + b; ++i) {
		char buf[8];
		std::snprintf(buf, sizeof(buf), "%c%02u", i < a ? 'a' : 'b', i < a ? i : i - a);
		ids.emplace_back(buf);
	}
	std::vector<double> points = f.anchors;
	points.insert(points.end(), f.batch.begin(), f.batch.end());
	const Oracle o = OracleFromPoints(ids, std::move(points), 2);
	const std::vector<std::string> anchors(ids.begin(), ids.begin() + a);
	const std::vector<std::string> remaining(ids.begin() + a, ids.end());
	const auto provider = [&o](const std::vector<std::string> &req) {
		return SliceBlock(o, req);
	};
	const ProgressivePcoaResult r =
	    RunProgressivePcoa(anchors, remaining, f.n_dims, /*batch_size=*/b, /*seed=*/42, /*n_threads=*/1, provider);
	REQUIRE(r.batches.size() == 1);
	return r.batches[0];
}

} // namespace

TEST_CASE("progressive PCoA reports each batch's scale, leverage and anchor rank", "[progressive]") {
	// WHY: anchor_m2 only says whether the batch's own view of the anchors agrees with
	// the reference. A batch can agree there and still be placed badly: its block can
	// squeeze the anchors (scale far above 1), or place samples far outside them
	// (leverage far above 1), or not determine a placement at all (leverage +inf).
	// Each fixture isolates one of those, and anchor_m2 is ~0 in all of them, so only
	// scale, leverage and anchor_rank tell them apart.
	const double inf = std::numeric_limits<double>::infinity();
	// 30 Gaussian points, numpy default_rng(0); the oracle prints them.
	const std::vector<double> gauss = {
	    0.1257302210933933,   -0.1321048632913019,  0.6404226504432821,    0.10490011715303971,  -0.535669373161111,
	    0.36159505490948474,  1.3040000451301372,   0.9470809631292422,    -0.7037352358069926,  -1.2654214710460525,
	    -0.6232744625373522,  0.0413259793472436,   -2.3250307746388343,   -0.21879166393254573, -1.2459109472530652,
	    -0.7322673547034516,  -0.5442589828573099,  -0.31630015636915454,  0.4116305363741328,   1.0425133694426776,
	    -0.12853466294403426, 1.3664634705496859,   -0.6651946734866135,   0.3515100700930197,   0.9034701816518086,
	    0.09401229776087457,  -0.7434992493538084,  -0.9217253762584194,   -0.45772582566733916, 0.2201951234700494,
	    -1.009618183538736,   -0.20917557487171307, -0.15922500991447772,  0.5408455846858077,   0.2146591225063409,
	    0.3553727090399214,   -0.6538286094183394,  -0.12961363369276946,  0.7839754700613295,   1.4934311452207607,
	    -1.2590655321041202,  1.5139237747390626,   1.3458754237823045,    0.7813114007004275,   0.2644556303293035,
	    -0.3139228145364278,  1.4580206835369587,   1.9602583164499647,    1.801634869866125,    1.31510376473437,
	    0.357380410658956,    -1.2083186322821715,  -0.004454133120083229, 0.6564749350763358,   -1.2883614637495544,
	    0.39512206018200824,  0.42986369482223,     0.6960427239628685,    -1.184117966757189,   -0.6617025720390349};
	const double r15 = std::sqrt(1.5);
	const std::vector<ConditioningFixture> fixtures = {
	    // The batch sample dominates the block's one axis and squeezes the two anchors
	    // about 40 fp32 ulps apart, hence the wide tolerance; anchor_m2 stays at rounding.
	    {"near_collapse", {-1, 0, 1, 0}, {1e-5, 4}, 1, 325000.000016, 919238.815591, 1, 0.25, 1e-12},
	    // Both overlap residuals vanish, yet the block reproduces the anchors only up to a
	    // scale.
	    {"rescaled", {1, 0, -1, 0}, {1, 1, -1, -1}, 1, 1.17557050458, 1.61803398875, 1, 1e-3, 1e-6},
	    // A batch sample off the anchors' line: its placement is not determined.
	    {"collinear", {-1, 0, 0, 0, 1, 0}, {0, 1}, 2, 1.0, inf, 1, 1e-3, 1e-6},
	    // On the line: exactly lower-dimensional data. The block's second axis is fp32
	    // noise, and rank 1 with this leverage needs that floor dropped first.
	    {"lower_dimensional", {-1, 0, 0, 0, 1, 0}, {2.5, 0}, 2, 1.0, 1.85965946704, 1, 1e-3, 1e-6},
	    // The block squeezes the anchors: a small anchor residual hides a large scale and
	    // leverage.
	    {"squeezed", {1, 0, -1, 0}, {0.01, r15, -0.01, -r15}, 1, 40.8533899101, 50.029988012, 1, 1e-3, 1e-6},
	    // A second direction that is small but real (about 3% of the first) stays above the
	    // fp32 floor: rank 2 and a finite leverage. A floor set too high would drop it.
	    {"weak_axis", {-1, 0, 1, 0, 0, 0.05}, {0.2, 0.01}, 2, 1.0, 0.616441400297, 2, 1e-3, 1e-6},
	    // Euclidean, full rank, anchors spanning the data: the block reproduces them.
	    {"exact_euclidean", std::vector<double>(gauss.begin(), gauss.begin() + 20),
	     std::vector<double>(gauss.begin() + 20, gauss.end()), 2, 1.0, 2.26308916336, 2, 1e-3, 1e-6},
	};
	for (const ConditioningFixture &f : fixtures) {
		DYNAMIC_SECTION(f.name) {
			const miint::progressive::BatchDiagnostic diag = RunFixtureAsOneBatch(f);
			CHECK(diag.anchor_rank == f.anchor_rank);
			CHECK(diag.scale == Approx(f.scale).epsilon(f.rel_tol));
			if (std::isinf(f.leverage)) {
				CHECK(std::isinf(diag.leverage));
				CHECK(diag.leverage > 0.0);
			} else {
				CHECK(diag.leverage == Approx(f.leverage).epsilon(f.rel_tol));
			}
			CHECK(diag.anchor_m2 < f.max_m2);
		}
	}
}

TEST_CASE("progressive PCoA announces each wave's requests and is unchanged by wave width", "[progressive]") {
	// WHY: the per-block provider for a stored relation costs one full scan of the
	// relation per batch — O(B · pairs). Waves exist so a provider can satisfy many
	// blocks from ONE pass. Two properties make that safe, and both are pinned here:
	//   1. every batch request is announced before it is fetched, in fetch order, so
	//      a provider may serve batch blocks purely from its wave cache;
	//   2. wave width is an I/O choice ONLY — coordinates are identical for any W,
	//      so tuning it can never change a scientific result.
	const uint32_t n = 80, d_true = 3, n_dims = 3, a = 20;
	const int seed = 7;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/31337);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end());
	const std::vector<std::string> anchors_only = anchors;

	// A deliberately strict provider: batch blocks may ONLY come from the wave
	// cache. Anything else means the core asked for a block it never announced.
	std::vector<std::vector<std::string>> announced;
	size_t prefetch_calls = 0;
	std::vector<std::pair<std::vector<std::string>, DistanceBlock>> cache;
	const auto prefetch = [&](const std::vector<std::vector<std::string>> &requests) {
		++prefetch_calls;
		cache.clear();
		for (const auto &req : requests) {
			announced.push_back(req);
			cache.emplace_back(req, SliceBlock(oracle, req));
		}
	};
	const auto cache_only_provider = [&](const std::vector<std::string> &req) {
		for (const auto &entry : cache) {
			if (entry.first == req) {
				return entry.second;
			}
		}
		// The anchors-alone reference block is fetched once, before any wave.
		if (req == anchors_only) {
			return SliceBlock(oracle, req);
		}
		throw std::invalid_argument("provider asked for an unannounced block");
	};

	const auto plain_provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};

	// 60 remaining in batches of 12 → 5 batches. W=2 → waves of 2,2,1.
	const ProgressivePcoaResult waved = RunProgressivePcoa(anchors, remaining, n_dims, /*batch_size=*/12, seed,
	                                                       /*n_threads=*/1, cache_only_provider, prefetch,
	                                                       /*wave_batches=*/2);
	REQUIRE(prefetch_calls == 3);
	REQUIRE(announced.size() == 5); // every batch announced exactly once...
	// ...and in fetch order: request k starts with the (k*12)th remaining sample.
	for (size_t k = 0; k < announced.size(); ++k) {
		REQUIRE(announced[k].front() == remaining[k * 12]);
	}

	// Same run with no waves at all (one block at a time, no prefetch) must produce
	// identical coordinates — W is not a scientific parameter.
	const ProgressivePcoaResult plain =
	    RunProgressivePcoa(anchors, remaining, n_dims, /*batch_size=*/12, seed, /*n_threads=*/1, plain_provider);
	const std::vector<double> waved_m = AssembleInOracleOrder(oracle, waved, n_dims);
	const std::vector<double> plain_m = AssembleInOracleOrder(oracle, plain, n_dims);
	REQUIRE(waved_m.size() == plain_m.size());
	for (size_t i = 0; i < plain_m.size(); ++i) {
		REQUIRE(waved_m[i] == Approx(plain_m[i]).margin(1e-12));
	}
	// Diagnostics too: same batches, same disparities, same conditioning.
	REQUIRE(waved.batches.size() == plain.batches.size());
	for (size_t b = 0; b < plain.batches.size(); ++b) {
		REQUIRE(waved.batches[b].batch == plain.batches[b].batch);
		REQUIRE(waved.batches[b].n_samples == plain.batches[b].n_samples);
		REQUIRE(waved.batches[b].anchor_m2 == Approx(plain.batches[b].anchor_m2).margin(1e-12));
		REQUIRE(plain.batches[b].scale > 0.0); // so that two unset diagnostics cannot pass as equal
		REQUIRE(waved.batches[b].scale == plain.batches[b].scale);
		REQUIRE(waved.batches[b].leverage == plain.batches[b].leverage);
		REQUIRE(waved.batches[b].anchor_rank == plain.batches[b].anchor_rank);
	}

	// A wave wider than the batch count is legal: one announcement, everything in it.
	prefetch_calls = 0;
	announced.clear();
	const ProgressivePcoaResult one_wave = RunProgressivePcoa(anchors, remaining, n_dims, /*batch_size=*/12, seed,
	                                                          /*n_threads=*/1, cache_only_provider, prefetch,
	                                                          /*wave_batches=*/999);
	REQUIRE(prefetch_calls == 1);
	REQUIRE(announced.size() == 5);
	const std::vector<double> one_wave_m = AssembleInOracleOrder(oracle, one_wave, n_dims);
	for (size_t i = 0; i < plain_m.size(); ++i) {
		REQUIRE(one_wave_m[i] == Approx(plain_m[i]).margin(1e-12));
	}
}

TEST_CASE("progressive PCoA runs a wave's batches concurrently without changing the result", "[progressive]") {
	// WHY: batches are independent by construction — the reference frame is fixed
	// before the loop, and each batch is fitted onto it through the anchors alone —
	// so how many workers process a wave must be an execution detail, never a
	// scientific one. Both halves of that claim are pinned here, and BOTH have to
	// hold: the workers must genuinely overlap (otherwise the parallel path is the
	// serial path with extra machinery), and the output must be BIT-identical to the
	// serial run — same coordinates, same order, same batch index and disparity — so
	// no user can tell from the numbers how many threads produced them.
	const uint32_t n = 140, d_true = 3, n_dims = 3, a = 20, batch_size = 10;
	const int seed = 11; // >= 0: an unseeded run is deliberately nondeterministic
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/2718);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end()); // 120 → 12 batches

	// Observe whether two batch blocks are ever in flight at once. The first arrival
	// waits for a peer, so the verdict is not a timing guess: if the batches run one
	// after another nobody ever joins and the bounded wait (not a hang) is what makes
	// the test fail. Catch2 macros are not thread-safe, so this records only.
	std::mutex mu;
	std::condition_variable cv;
	size_t inside = 0, max_inside = 0;
	bool gave_up = false;
	const auto observing_provider = [&](const std::vector<std::string> &req) {
		if (req.size() == a) {
			return SliceBlock(oracle, req); // the one-off anchor block: no peer to wait for
		}
		{
			std::unique_lock<std::mutex> lk(mu);
			++inside;
			max_inside = std::max(max_inside, inside);
			cv.notify_all();
			if (!gave_up && max_inside < 2) {
				if (!cv.wait_for(lk, std::chrono::seconds(2), [&] { return max_inside >= 2; })) {
					gave_up = true; // decided once; later batches must not pay the wait again
				}
			}
			--inside;
		}
		return SliceBlock(oracle, req);
	};
	const auto plain_provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};

	// One wave holding all 12 batches, 4 workers. Workers are drawn from a wave, so
	// a caller that asks for no waves gets no parallelism — hence wave_batches here.
	const ProgressivePcoaResult par =
	    RunProgressivePcoa(anchors, remaining, n_dims, batch_size, seed, /*n_threads=*/1, observing_provider,
	                       /*prefetch=*/nullptr, /*wave_batches=*/12, /*batch_workers=*/4);
	REQUIRE(max_inside >= 2);

	// The serial baseline. n_threads=1 on both sides is required for BIT-identity:
	// skbb's centering reduction is an OpenMP `reduction(+:)`, so its summation order
	// — and therefore its last bits — depends on the OpenMP thread count, which is
	// why each worker is pinned to one OpenMP thread rather than n_threads.
	const ProgressivePcoaResult ser =
	    RunProgressivePcoa(anchors, remaining, n_dims, batch_size, seed, /*n_threads=*/1, plain_provider);

	REQUIRE(par.coords.size() == ser.coords.size());
	for (size_t i = 0; i < ser.coords.size(); ++i) {
		REQUIRE(par.coords[i].sample_id == ser.coords[i].sample_id);
		REQUIRE(par.coords[i].axis == ser.coords[i].axis);
		REQUIRE(par.coords[i].batch == ser.coords[i].batch);
		REQUIRE(par.coords[i].coordinate == ser.coords[i].coordinate); // exact, not Approx
	}
	REQUIRE(par.batches.size() == 12);
	REQUIRE(par.batches.size() == ser.batches.size());
	for (size_t b = 0; b < ser.batches.size(); ++b) {
		// The batch index must be the batch's POSITION, not a completion counter —
		// otherwise a coordinate's `batch` column would name whichever worker finished
		// first, and its diagnostic would describe a different batch's fit.
		REQUIRE(par.batches[b].batch == static_cast<int32_t>(b));
		REQUIRE(par.batches[b].n_samples == ser.batches[b].n_samples);
		REQUIRE(par.batches[b].anchor_m2 == ser.batches[b].anchor_m2);
		REQUIRE(ser.batches[b].scale > 0.0); // so that two unset diagnostics cannot pass as equal
		REQUIRE(par.batches[b].scale == ser.batches[b].scale);
		REQUIRE(par.batches[b].leverage == ser.batches[b].leverage);
		REQUIRE(par.batches[b].anchor_rank == ser.batches[b].anchor_rank);
	}
	REQUIRE(par.eigvals == ser.eigvals);
	REQUIRE(par.proportion_explained == ser.proportion_explained);
}

#if !defined(_WIN32) && !defined(__EMSCRIPTEN__)
TEST_CASE("progressive PCoA runs a wave whose worker threads cannot start", "[progressive]") {
	// A process or thread limit refuses the wave's worker threads: the wave runs on the caller's
	// thread alone and gives the serial result, rather than failing the query. Here no worker
	// starts; a limit that lets some start and refuses the next cannot be set up reliably.
	if (geteuid() == 0) {
		SKIP("root is not held to RLIMIT_NPROC");
	}
	const uint32_t n = 140, d_true = 3, n_dims = 3, a = 20, batch_size = 10;
	const int seed = 11;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/2718);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end()); // 12 batches
	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};
	const ProgressivePcoaResult ser =
	    RunProgressivePcoa(anchors, remaining, n_dims, batch_size, seed, /*n_threads=*/1, provider);

	// In a child, so that the limit, which no unprivileged process can raise again, ends with it.
	// Catch2's macros are not used in the child; it reports through its exit status.
	const pid_t child = fork();
	REQUIRE((child >= 0));
	if (child == 0) {
		// This user already runs more than one process, so no new thread should start; a thread
		// that still does (a capability, or a system that counts only processes) means the case
		// cannot be tested here.
		const struct rlimit one = {1, 1};
		int status = 2;
		if (setrlimit(RLIMIT_NPROC, &one) == 0) {
			bool refused = false;
			try {
				std::thread([]() {}).join();
			} catch (const std::system_error &) {
				refused = true;
			}
			if (!refused) {
				_exit(4);
			}
			try {
				const ProgressivePcoaResult par =
				    RunProgressivePcoa(anchors, remaining, n_dims, batch_size, seed, /*n_threads=*/1, provider,
				                       /*prefetch=*/nullptr, /*wave_batches=*/12, /*batch_workers=*/4);
				bool same = par.coords.size() == ser.coords.size() && par.eigvals == ser.eigvals;
				for (size_t i = 0; same && i < ser.coords.size(); ++i) {
					same = par.coords[i].sample_id == ser.coords[i].sample_id &&
					       par.coords[i].axis == ser.coords[i].axis && par.coords[i].batch == ser.coords[i].batch &&
					       par.coords[i].coordinate == ser.coords[i].coordinate;
				}
				status = same ? 0 : 1;
			} catch (...) {
				status = 3;
			}
		}
		_exit(status);
	}
	int status = 0;
	REQUIRE((waitpid(child, &status, 0) == child));
	REQUIRE(WIFEXITED(status));
	if (WEXITSTATUS(status) == 4) {
		SKIP("RLIMIT_NPROC does not refuse a thread here");
	}
	// 1: a result other than the serial one; 2: the limit could not be set; 3: the run failed.
	INFO("child exit status: " << WEXITSTATUS(status));
	REQUIRE((WEXITSTATUS(status) == 0));
}
#endif // !_WIN32 && !__EMSCRIPTEN__

TEST_CASE("progressive PCoA worker count is bounded by the work, not asserted against it", "[progressive]") {
	// Worker counts come from a thread setting, batch counts from the data, so every
	// combination has to be legal: more workers than batches must not spawn idle
	// threads' worth of trouble, and 0 workers means "serial" rather than an error
	// (the same forgiving reading wave_batches=0 gets).
	const uint32_t n = 40, d_true = 3, n_dims = 3, a = 10;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/77);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end()); // 30 → 3 batches
	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};

	const ProgressivePcoaResult serial =
	    RunProgressivePcoa(anchors, remaining, n_dims, 10, /*seed=*/5, 1, provider, nullptr, 3, /*batch_workers=*/1);
	const std::vector<double> serial_m = AssembleInOracleOrder(oracle, serial, n_dims);

	for (uint32_t workers : {0u, 2u, 64u}) {
		const ProgressivePcoaResult r =
		    RunProgressivePcoa(anchors, remaining, n_dims, 10, /*seed=*/5, 1, provider, nullptr, 3, workers);
		const std::vector<double> m = AssembleInOracleOrder(oracle, r, n_dims);
		REQUIRE(m.size() == serial_m.size());
		for (size_t i = 0; i < m.size(); ++i) {
			REQUIRE(m[i] == serial_m[i]);
		}
	}
}

TEST_CASE("progressive PCoA reports the first failing batch regardless of worker count", "[progressive]") {
	// A parallel wave must not turn a deterministic error into a race: whichever
	// worker happens to fail first, the reported error must be the one the serial run
	// would have reported — the LOWEST-indexed failing batch. Otherwise the same bad
	// input yields different messages run to run.
	const uint32_t n = 100, d_true = 3, n_dims = 3, a = 20;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/8);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end()); // 80 → 8 batches

	// Batches 2 and 5 both get a block missing one requested sample. Batch 2's
	// message must win.
	const std::string first_bad = remaining[20], later_bad = remaining[50];
	const auto provider = [&](const std::vector<std::string> &req) {
		DistanceBlock blk = SliceBlock(oracle, req);
		if (!req.empty() && (req.front() == first_bad || req.front() == later_bad)) {
			blk.ids.pop_back(); // one sample short of the request → fail loud
		}
		return blk;
	};

	std::string serial_msg;
	try {
		RunProgressivePcoa(anchors, remaining, n_dims, 10, 3, 1, provider, nullptr, 8, /*batch_workers=*/1);
	} catch (const std::invalid_argument &e) {
		serial_msg = e.what();
	}
	REQUIRE_FALSE(serial_msg.empty());

	for (int attempt = 0; attempt < 5; ++attempt) {
		std::string par_msg;
		try {
			RunProgressivePcoa(anchors, remaining, n_dims, 10, 3, 1, provider, nullptr, 8, /*batch_workers=*/8);
		} catch (const std::invalid_argument &e) {
			par_msg = e.what();
		}
		REQUIRE(par_msg == serial_msg);
	}
}

TEST_CASE("wave width is sized from a memory budget and always stays legal", "[progressive]") {
	// Wave width is a pure memory decision — it changes how many scans a run costs,
	// never its output (pinned by the wave-invariance test above). So the only way
	// this arithmetic can hurt is by returning something ILLEGAL: zero (an empty
	// wave), more batches than exist (blocks fetched for batches that aren't there),
	// or a wrapped value from an overflowing intermediate. Those are what this pins,
	// because they are silent — a bad width still "works", just wrongly or hugely.
	using miint::progressive::ChooseWaveWidth;
	const size_t a = 1000;
	const uint32_t k = 1000, workers = 14;

	SECTION("a budget that fits nothing still yields one batch per wave") {
		// Not an error: one block at a time is correct, just one scan per batch.
		REQUIRE(ChooseWaveWidth(a, k, workers, /*budget_bytes=*/0, /*n_batches=*/25) == 1);
		REQUIRE(ChooseWaveWidth(a, k, workers, /*budget_bytes=*/1024, /*n_batches=*/25) == 1);
	}
	SECTION("the wave it picks fits the budget, and one batch wider would not") {
		// The point of the arithmetic: spend the budget, don't exceed it. Encoded as
		// the memory model itself rather than magic widths — cached blocks, plus the
		// blocks held by however many workers the wave can actually keep busy (never
		// more than the wave has batches), plus the materialized scan rows.
		const double block = 5.0 * static_cast<double>(a + k) * static_cast<double>(a + k);
		const double per_batch = block + 20.0 * (static_cast<double>(a) * k + 0.5 * static_cast<double>(k) * k);
		const auto cost = [&](double w) {
			return w * per_batch + 2.0 * std::min<double>(workers, w) * block;
		};
		for (uint64_t budget : {1ull << 26, 1ull << 28, 1ull << 30, 1ull << 32, 3ull << 30}) {
			const uint32_t w = ChooseWaveWidth(a, k, workers, budget, /*n_batches=*/1000000);
			REQUIRE(w >= 1);
			if (w > 1) {
				REQUIRE(cost(w) <= static_cast<double>(budget));
			}
			REQUIRE(cost(w + 1.0) > static_cast<double>(budget)); // maximal: cap can't bind here
		}
	}
	SECTION("never more batches than the run actually has") {
		REQUIRE(ChooseWaveWidth(a, k, workers, /*budget_bytes=*/1ull << 40, /*n_batches=*/25) == 25);
		REQUIRE(ChooseWaveWidth(a, k, workers, /*budget_bytes=*/1ull << 40, /*n_batches=*/1) == 1);
		REQUIRE(ChooseWaveWidth(a, k, workers, /*budget_bytes=*/1ull << 40, /*n_batches=*/0) == 1);
	}
	SECTION("a bigger budget never gives a narrower wave") {
		uint32_t prev = 0;
		for (uint64_t budget = 0; budget < (1ull << 34); budget = budget ? budget * 4 : 1u << 20) {
			const uint32_t w = ChooseWaveWidth(a, k, workers, budget, /*n_batches=*/100000);
			REQUIRE(w >= 1);
			REQUIRE(w >= prev);
			prev = w;
		}
	}
	SECTION("extreme inputs stay legal rather than wrapping") {
		// (anchors + batch_size)² overflows 32 bits well before these sizes; the
		// result must still land in [1, n_batches].
		const uint32_t w = ChooseWaveWidth(/*n_anchors=*/3000000, /*batch_size=*/1000000, workers,
		                                   /*budget_bytes=*/~0ull, /*n_batches=*/7);
		REQUIRE(w >= 1);
		REQUIRE(w <= 7);
		REQUIRE(ChooseWaveWidth(0, 1, 0, ~0ull, 9) >= 1);
	}
}

TEST_CASE("wave width for a per-batch-fetch provider is sized by output, never below the worker pool",
          "[progressive]") {
	// A wave is a BARRIER: nothing in wave N+1 starts until wave N's slowest batch
	// finishes. Sizing a wave to the worker pool — one batch per worker — is the
	// worst case for that, because then every barrier pays max(batch) instead of
	// mean(batch) and the run's ragged last wave leaves workers idle to the end.
	// Measured on 23,814 EMP samples at 14 threads: batches ran 4.4-9.5 s (max/mean
	// 1.19), and the 23-batch run spent 17.6 s of wall on 171 s of work that 14
	// workers could have finished in 12.3. Widening the wave is the whole fix, and
	// on a provider that fetches each block inside its own batch it costs nothing
	// but the OUTPUT the wave buffers before it is handed on — which is what this
	// charges. The floor is the worker pool, so a wave is never narrower (and never
	// buffers more) than the one-batch-per-worker arrangement it replaces.
	using miint::progressive::ChooseWaveWidthByOutput;
	const uint32_t workers = 14;
	const uint64_t per_batch = 480ull * 1024; // 1000 samples x 10 axes x 48 B

	SECTION("a budget that fits nothing still keeps every worker fed") {
		REQUIRE(ChooseWaveWidthByOutput(/*n_batches=*/100, workers, per_batch, /*budget_bytes=*/0) == workers);
		REQUIRE(ChooseWaveWidthByOutput(/*n_batches=*/100, workers, per_batch, /*budget_bytes=*/1024) == workers);
		// A batch so wide that not even one fits still gets a full pool's wave: that
		// is the memory the un-widened path already held, so it cannot be a regression.
		REQUIRE(ChooseWaveWidthByOutput(/*n_batches=*/100, workers, /*bytes_per_batch=*/1ull << 40,
		                                /*budget_bytes=*/1ull << 20) == workers);
	}
	SECTION("the whole run collapses into one wave when the budget allows") {
		// The case that matters most: a run whose batches all fit is scheduled with no
		// barrier at all, which is the best any scheduler could do.
		REQUIRE(ChooseWaveWidthByOutput(/*n_batches=*/23, workers, per_batch, /*budget_bytes=*/64ull << 20) == 23);
	}
	SECTION("the wave it picks fits the budget, and one batch wider would not") {
		for (uint64_t budget : {32ull << 20, 64ull << 20, 256ull << 20, 1ull << 30}) {
			const uint32_t w = ChooseWaveWidthByOutput(/*n_batches=*/1000000, workers, per_batch, budget);
			REQUIRE(w > workers); // every one of these budgets buys more than the floor
			REQUIRE(static_cast<uint64_t>(w) * per_batch <= budget);
			REQUIRE(static_cast<uint64_t>(w + 1) * per_batch > budget);
		}
	}
	SECTION("never more batches than the run actually has") {
		REQUIRE(ChooseWaveWidthByOutput(/*n_batches=*/3, workers, per_batch, /*budget_bytes=*/1ull << 40) == 3);
		REQUIRE(ChooseWaveWidthByOutput(/*n_batches=*/1, workers, per_batch, /*budget_bytes=*/1ull << 40) == 1);
	}
	SECTION("a bigger budget never gives a narrower wave") {
		uint32_t prev = 0;
		for (uint64_t budget = 0; budget < (1ull << 34); budget = budget ? budget * 4 : 1u << 20) {
			const uint32_t w = ChooseWaveWidthByOutput(/*n_batches=*/100000, workers, per_batch, budget);
			REQUIRE(w >= prev);
			prev = w;
		}
	}
	SECTION("degenerate inputs stay legal rather than wrapping") {
		REQUIRE(ChooseWaveWidthByOutput(/*n_batches=*/0, workers, per_batch, /*budget_bytes=*/1ull << 30) == 1);
		REQUIRE(ChooseWaveWidthByOutput(/*n_batches=*/9, /*workers=*/0, per_batch, /*budget_bytes=*/0) == 1);
		REQUIRE(ChooseWaveWidthByOutput(/*n_batches=*/9, workers, /*bytes_per_batch=*/0, /*budget_bytes=*/~0ull) == 9);
		const uint32_t w = ChooseWaveWidthByOutput(/*n_batches=*/~size_t {0}, workers, /*bytes_per_batch=*/1,
		                                           /*budget_bytes=*/~0ull);
		REQUIRE(w >= workers);
	}
}

TEST_CASE("progressive PCoA with no remaining samples emits only the reference anchors", "[progressive]") {
	// Degenerate case: everything is an anchor. The result is just the standardized
	// reference ordination (the self-fit path), with no batch phase.
	const uint32_t n = 20, d_true = 3, n_dims = 3;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/3);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.end());
	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};

	const ProgressivePcoaResult result =
	    RunProgressivePcoa(anchors, {}, n_dims, /*batch_size=*/10, /*seed=*/1, /*n_threads=*/1, provider);
	REQUIRE(result.d == n_dims);
	REQUIRE(result.coords.size() == static_cast<size_t>(n) * n_dims);
	(void)AssembleInOracleOrder(oracle, result, n_dims); // every (sample, axis) present once
}

TEST_CASE("progressive PCoA fails loud on misuse", "[progressive]") {
	const Oracle oracle = MakeEuclideanOracle(30, 3, /*seed=*/5);
	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};
	const std::vector<std::string> ids = oracle.ids;

	SECTION("too few anchors for the requested dimensionality") {
		const std::vector<std::string> anchors(ids.begin(), ids.begin() + 3); // n_dims=3 needs >= 4
		const std::vector<std::string> remaining(ids.begin() + 3, ids.end());
		REQUIRE_THROWS_AS(RunProgressivePcoa(anchors, remaining, 3, 10, 1, 1, provider), std::invalid_argument);
	}
	SECTION("a sample is both an anchor and a batch sample") {
		const std::vector<std::string> anchors(ids.begin(), ids.begin() + 6);
		std::vector<std::string> remaining(ids.begin() + 4, ids.end()); // overlaps ids[4], ids[5]
		REQUIRE_THROWS_AS(RunProgressivePcoa(anchors, remaining, 3, 10, 1, 1, provider), std::invalid_argument);
	}
	SECTION("n_dims must be >= 1") {
		const std::vector<std::string> anchors(ids.begin(), ids.begin() + 6);
		const std::vector<std::string> remaining(ids.begin() + 6, ids.end());
		REQUIRE_THROWS_AS(RunProgressivePcoa(anchors, remaining, 0, 10, 1, 1, provider), std::invalid_argument);
	}
	SECTION("batch_size must be >= 1") {
		const std::vector<std::string> anchors(ids.begin(), ids.begin() + 6);
		const std::vector<std::string> remaining(ids.begin() + 6, ids.end());
		REQUIRE_THROWS_AS(RunProgressivePcoa(anchors, remaining, 3, 0, 1, 1, provider), std::invalid_argument);
	}
	SECTION("n_threads must be >= 1") {
		const std::vector<std::string> anchors(ids.begin(), ids.begin() + 6);
		const std::vector<std::string> remaining(ids.begin() + 6, ids.end());
		REQUIRE_THROWS_AS(RunProgressivePcoa(anchors, remaining, 3, 10, 1, 0, provider), std::invalid_argument);
	}
}

TEST_CASE("the resumable run produces exactly what the one-shot call does", "[progressive]") {
	// WHY: ProgressivePcoaRun exists so a caller can emit rows as they are produced
	// instead of buffering the whole ordination twice. That is only worth anything if
	// the incremental drive is the SAME computation — so this pins equality against
	// RunProgressivePcoa element by element, including the order rows come out in and
	// each batch's diagnostic. Equality here is exact, not approximate: the two paths
	// run identical code on identical inputs, so any difference at all is a defect.
	const uint32_t n = 90, d_true = 3, n_dims = 3, a = 15, batch_size = 12;
	const int seed = 23; // >= 0: an unseeded run is deliberately nondeterministic
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/999);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end());
	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};

	const ProgressivePcoaResult one_shot = RunProgressivePcoa(anchors, remaining, n_dims, batch_size, seed,
	                                                          /*n_threads=*/1, provider, /*prefetch=*/nullptr,
	                                                          /*wave_batches=*/3);

	miint::progressive::ProgressivePcoaRun run(anchors, remaining, n_dims, batch_size, seed, /*n_threads=*/1, provider,
	                                           /*prefetch=*/nullptr, /*wave_batches=*/3);
	std::vector<miint::progressive::ProgressiveCoord> streamed = run.Start();
	std::vector<miint::progressive::BatchDiagnostic> streamed_diags;
	size_t waves = 0;
	while (true) {
		std::vector<miint::progressive::BatchOutput> wave = run.NextWave();
		if (wave.empty()) {
			break;
		}
		++waves;
		for (auto &out : wave) {
			streamed_diags.push_back(out.diag);
			streamed.insert(streamed.end(), out.coords.begin(), out.coords.end());
		}
	}
	REQUIRE(waves == 3); // 75 remaining / 12 = 7 batches, W=3 → waves of 3,3,1
	REQUIRE(run.Done());
	REQUIRE(run.n_batches() == 7);
	REQUIRE(run.d() == n_dims);

	REQUIRE(streamed.size() == one_shot.coords.size());
	for (size_t i = 0; i < streamed.size(); ++i) {
		REQUIRE(streamed[i].sample_id == one_shot.coords[i].sample_id);
		REQUIRE(streamed[i].axis == one_shot.coords[i].axis);
		REQUIRE(streamed[i].batch == one_shot.coords[i].batch);
		REQUIRE(streamed[i].coordinate == one_shot.coords[i].coordinate);
	}
	REQUIRE(streamed_diags.size() == one_shot.batches.size());
	for (size_t b = 0; b < streamed_diags.size(); ++b) {
		REQUIRE(streamed_diags[b].batch == one_shot.batches[b].batch);
		REQUIRE(streamed_diags[b].n_samples == one_shot.batches[b].n_samples);
		REQUIRE(streamed_diags[b].anchor_m2 == one_shot.batches[b].anchor_m2);
		REQUIRE(one_shot.batches[b].scale > 0.0); // so that two unset diagnostics cannot pass as equal
		REQUIRE(streamed_diags[b].scale == one_shot.batches[b].scale);
		REQUIRE(streamed_diags[b].leverage == one_shot.batches[b].leverage);
		REQUIRE(streamed_diags[b].anchor_rank == one_shot.batches[b].anchor_rank);
	}
	REQUIRE(run.eigvals() == one_shot.eigvals);
	REQUIRE(run.proportion_explained() == one_shot.proportion_explained);

	// Draining past the end is a no-op, not a re-run: a table function's Execute is
	// called once more after the last row to learn that there are none left.
	REQUIRE(run.NextWave().empty());
}

TEST_CASE("the resumable run computes nothing before it is asked to", "[progressive]") {
	// WHY: this is the streaming property itself, and it is the one thing equality
	// with the one-shot call cannot show. If NextWave eagerly ran ahead, the caller's
	// buffer would grow back to the whole result and the refactor would buy nothing.
	// Counting provider calls is how "lazy" is observable from outside.
	const uint32_t n = 70, d_true = 3, n_dims = 3, a = 10, batch_size = 10;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/4242);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end());
	size_t block_calls = 0, prefetch_calls = 0;
	const auto provider = [&](const std::vector<std::string> &req) {
		++block_calls;
		return SliceBlock(oracle, req);
	};
	const auto prefetch = [&](const std::vector<std::vector<std::string>> &) {
		++prefetch_calls;
	};

	// 60 remaining / 10 = 6 batches, one per wave.
	miint::progressive::ProgressivePcoaRun run(anchors, remaining, n_dims, batch_size, /*seed=*/5, /*n_threads=*/1,
	                                           provider, prefetch, /*wave_batches=*/1);
	REQUIRE(block_calls == 0); // constructing a run must not touch the source
	REQUIRE(prefetch_calls == 0);
	REQUIRE_FALSE(run.Done());

	(void)run.Start();
	REQUIRE(block_calls == 1); // the anchor block, and nothing else
	REQUIRE(prefetch_calls == 0);

	for (size_t w = 1; w <= 6; ++w) {
		const std::vector<miint::progressive::BatchOutput> wave = run.NextWave();
		REQUIRE(wave.size() == 1);
		REQUIRE(wave[0].diag.batch == static_cast<int32_t>(w - 1));
		REQUIRE(wave[0].coords.size() == static_cast<size_t>(batch_size) * n_dims);
		REQUIRE(block_calls == 1 + w); // exactly one block per wave asked for
		REQUIRE(prefetch_calls == w);
	}
	REQUIRE(run.Done());
	REQUIRE(run.NextWave().empty());
	REQUIRE(block_calls == 7); // the trailing drain fetches nothing
	REQUIRE(prefetch_calls == 6);
}

TEST_CASE("a progressive run can be interrupted between batches", "[progressive]") {
	// WHY: a run at the scale this core exists for takes hours, and until now there
	// was no poll of any kind in it — a query could not be cancelled at all. What has
	// to hold is that the hook is polled per BATCH rather than per wave (so the wait
	// is one block, not one wave), that the exception the caller throws is the one
	// that comes out, and that the batches already handed over stay valid.
	const uint32_t n = 100, d_true = 3, n_dims = 3, a = 10, batch_size = 10;
	const Oracle oracle = MakeEuclideanOracle(n, d_true, /*seed=*/616);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end());
	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};

	SECTION("mid-wave, so the wait is one block rather than one wave") {
		// 90 remaining / 10 = 9 batches in ONE wave. Cancel once 4 blocks have been
		// fetched (the anchors plus 3 batches): a hook polled only per wave would run
		// all 10 blocks before noticing.
		size_t blocks = 0;
		const auto counting_provider = [&](const std::vector<std::string> &req) {
			++blocks;
			return SliceBlock(oracle, req);
		};
		const auto interrupt = [&blocks]() {
			if (blocks >= 4) {
				throw std::runtime_error("cancelled");
			}
		};
		miint::progressive::ProgressivePcoaRun run(anchors, remaining, n_dims, batch_size, /*seed=*/5,
		                                           /*n_threads=*/1, counting_provider, /*prefetch=*/nullptr,
		                                           /*wave_batches=*/9, /*batch_workers=*/1, interrupt);
		(void)run.Start();
		REQUIRE_THROWS_WITH(run.NextWave(), "cancelled");
		REQUIRE(blocks == 4); // anchor + 3 batches, not all 10
	}

	SECTION("the run is polled before the anchor block, so an already-cancelled query dies at once") {
		size_t blocks = 0;
		const auto counting_provider = [&](const std::vector<std::string> &req) {
			++blocks;
			return SliceBlock(oracle, req);
		};
		const auto interrupt = []() {
			throw std::runtime_error("cancelled");
		};
		miint::progressive::ProgressivePcoaRun run(anchors, remaining, n_dims, batch_size, /*seed=*/5,
		                                           /*n_threads=*/1, counting_provider, /*prefetch=*/nullptr,
		                                           /*wave_batches=*/4, /*batch_workers=*/1, interrupt);
		REQUIRE_THROWS_WITH(run.Start(), "cancelled");
		REQUIRE(blocks == 0); // the anchor block is the expensive serial phase; skip it
	}

	SECTION("a parallel wave is interruptible too, and reports the cancellation") {
		// The worker loop funnels every exception through the same lowest-numbered
		// reporting path as a bad input, so a cancellation must not come out looking
		// like something else.
		std::atomic<int> polls {0};
		const auto interrupt = [&polls]() {
			if (polls.fetch_add(1) >= 3) {
				throw std::runtime_error("cancelled");
			}
		};
		miint::progressive::ProgressivePcoaRun run(anchors, remaining, n_dims, batch_size, /*seed=*/5,
		                                           /*n_threads=*/4, provider, /*prefetch=*/nullptr,
		                                           /*wave_batches=*/9, /*batch_workers=*/4, interrupt);
		(void)run.Start();
		REQUIRE_THROWS_WITH(run.NextWave(), "cancelled");
	}

	SECTION("a hook that never throws changes nothing") {
		size_t polls = 0;
		const auto interrupt = [&polls]() {
			++polls;
		};
		miint::progressive::ProgressivePcoaRun run(anchors, remaining, n_dims, batch_size, /*seed=*/5,
		                                           /*n_threads=*/1, provider, /*prefetch=*/nullptr,
		                                           /*wave_batches=*/4, /*batch_workers=*/1, interrupt);
		std::vector<miint::progressive::ProgressiveCoord> coords = run.Start();
		while (true) {
			const std::vector<miint::progressive::BatchOutput> wave = run.NextWave();
			if (wave.empty()) {
				break;
			}
			for (const auto &out : wave) {
				coords.insert(coords.end(), out.coords.begin(), out.coords.end());
			}
		}
		REQUIRE(coords.size() == static_cast<size_t>(n) * n_dims);
		REQUIRE(polls == 1 + 3 + 9); // anchor + one per wave + one per batch
	}
}

TEST_CASE("the resumable run fails loud on misuse", "[progressive]") {
	const uint32_t n_dims = 3, a = 10, batch_size = 10;
	const Oracle oracle = MakeEuclideanOracle(50, 3, /*seed=*/8);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + a);
	const std::vector<std::string> remaining(oracle.ids.begin() + a, oracle.ids.end());
	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};

	SECTION("NextWave before Start has no reference frame to fit into") {
		// Silently fitting batches against an empty frame would produce coordinates
		// that look plausible and mean nothing.
		miint::progressive::ProgressivePcoaRun run(anchors, remaining, n_dims, batch_size, /*seed=*/5, /*n_threads=*/1,
		                                           provider);
		REQUIRE_THROWS_AS(run.NextWave(), std::logic_error);
	}
	SECTION("Start twice would re-fetch the anchor block and re-emit the anchors") {
		miint::progressive::ProgressivePcoaRun run(anchors, remaining, n_dims, batch_size, /*seed=*/5, /*n_threads=*/1,
		                                           provider);
		(void)run.Start();
		REQUIRE_THROWS_AS(run.Start(), std::logic_error);
	}
	SECTION("the constructor validates its arguments, before anything is fetched") {
		// Same guards as RunProgressivePcoa — it is the same computation.
		const std::vector<std::string> too_few(oracle.ids.begin(), oracle.ids.begin() + 3);
		REQUIRE_THROWS_AS(
		    miint::progressive::ProgressivePcoaRun(too_few, remaining, n_dims, batch_size, 5, 1, provider),
		    std::invalid_argument);
		REQUIRE_THROWS_AS(
		    miint::progressive::ProgressivePcoaRun(anchors, remaining, /*n_dims=*/0, batch_size, 5, 1, provider),
		    std::invalid_argument);
		REQUIRE_THROWS_AS(
		    miint::progressive::ProgressivePcoaRun(anchors, remaining, n_dims, /*batch_size=*/0, 5, 1, provider),
		    std::invalid_argument);
		REQUIRE_THROWS_AS(miint::progressive::ProgressivePcoaRun(anchors, remaining, n_dims, batch_size, 5,
		                                                         /*n_threads=*/0, provider),
		                  std::invalid_argument);
	}
}

// ══════════════════════════════════════════════════════════════════════════════
// PRINCIPAL AXES OF THE ASSEMBLED CONFIGURATION
//
// Every batch is fitted into the ANCHOR ordination's frame, so the emitted axes are
// the anchor block's principal axes rather than the assembled configuration's --
// "PC1" is not the leading axis of the output. PrincipalAxisAccumulator supplies the
// transform that fixes that.
//
// What these cases pin is the property a reader depends on: after the transform, axis
// k really is the k-th principal direction of the configuration, in descending
// variance, centred. They deliberately do NOT assert anything about procrustes
// disparity, because a rotation cannot change it -- see the note on the class.
// ══════════════════════════════════════════════════════════════════════════════

namespace {

using miint::progressive::PrincipalAxisAccumulator;

// Apply y' = R (y - mean) to an n x d row-major configuration.
std::vector<double> ApplyPrincipalTransform(const std::vector<double> &Y, uint32_t n, uint32_t d,
                                            const std::vector<double> &R, const std::vector<double> &mean) {
	std::vector<double> out(static_cast<size_t>(n) * d, 0.0);
	for (uint32_t r = 0; r < n; ++r) {
		for (uint32_t a = 0; a < d; ++a) {
			double acc = 0.0;
			for (uint32_t k = 0; k < d; ++k) {
				acc += R[static_cast<size_t>(a) * d + k] * (Y[static_cast<size_t>(r) * d + k] - mean[k]);
			}
			out[static_cast<size_t>(r) * d + a] = acc;
		}
	}
	return out;
}

std::vector<double> AxisVariances(const std::vector<double> &Y, uint32_t n, uint32_t d) {
	std::vector<double> var(d, 0.0);
	for (uint32_t a = 0; a < d; ++a) {
		double s = 0.0;
		for (uint32_t r = 0; r < n; ++r) {
			s += Y[static_cast<size_t>(r) * d + a];
		}
		const double m = s / n;
		double ss = 0.0;
		for (uint32_t r = 0; r < n; ++r) {
			const double v = Y[static_cast<size_t>(r) * d + a] - m;
			ss += v * v;
		}
		var[a] = ss / n;
	}
	return var;
}

} // namespace

TEST_CASE("principal-axis transform orders axes by descending variance and centres them", "[progressive]") {
	// A configuration whose axes are deliberately OUT of variance order and off the
	// origin -- which is exactly the shape a run emits, since the anchor frame fixes
	// the axes and the assembled centroid is not the anchors' centroid.
	const uint32_t n = 500, d = 4;
	std::mt19937 rng(20260819);
	std::normal_distribution<double> g(0.0, 1.0);
	const double scale[d] = {0.3, 2.0, 0.7, 1.1}; // axis 1 dominates, axis 0 is weakest
	const double offset[d] = {5.0, -2.0, 0.25, 7.5};
	std::vector<double> Y(static_cast<size_t>(n) * d);
	for (uint32_t r = 0; r < n; ++r) {
		for (uint32_t a = 0; a < d; ++a) {
			Y[static_cast<size_t>(r) * d + a] = offset[a] + scale[a] * g(rng);
		}
	}

	PrincipalAxisAccumulator acc(d);
	acc.Add(Y.data(), n);
	REQUIRE(acc.count() == n);
	const auto mean = acc.Mean();
	for (uint32_t a = 0; a < d; ++a) {
		INFO("axis " << a);
		CHECK(mean[a] == Approx(offset[a]).margin(0.3));
	}

	const auto R = acc.Rotation();
	const auto rotated = ApplyPrincipalTransform(Y, n, d, R, mean);
	const auto var = AxisVariances(rotated, n, d);
	for (uint32_t a = 0; a + 1 < d; ++a) {
		INFO("axis " << a << " var " << var[a] << " vs axis " << a + 1 << " var " << var[a + 1]);
		CHECK(var[a] >= var[a + 1]);
	}
	// The leading axis must pick up the input's dominant direction (sd 2.0), not
	// whichever axis happened to be first.
	CHECK(std::sqrt(var[0]) == Approx(2.0).epsilon(0.15));
	// Centred: every axis mean is zero, not merely small relative to the offsets it
	// started from.
	for (uint32_t a = 0; a < d; ++a) {
		double s = 0.0;
		for (uint32_t r = 0; r < n; ++r) {
			s += rotated[static_cast<size_t>(r) * d + a];
		}
		INFO("axis " << a << " mean after transform");
		CHECK(std::abs(s / n) < 1e-10);
	}
}

TEST_CASE("principal-axis transform is a rotation, so it preserves every distance", "[progressive]") {
	// The reason this transform is safe to apply by default: it is orthogonal, so no
	// pairwise distance moves and no procrustes disparity against any reference can
	// change. If R ever stopped being orthogonal, the ordination would silently be a
	// different ordination.
	const uint32_t n = 200, d = 5;
	std::mt19937 rng(99);
	std::normal_distribution<double> g(0.0, 1.0);
	std::vector<double> Y(static_cast<size_t>(n) * d);
	for (auto &v : Y) {
		v = g(rng);
	}
	PrincipalAxisAccumulator acc(d);
	acc.Add(Y.data(), n);
	const auto R = acc.Rotation();

	// R R^T == I.
	for (uint32_t a = 0; a < d; ++a) {
		for (uint32_t b = 0; b < d; ++b) {
			double dot = 0.0;
			for (uint32_t k = 0; k < d; ++k) {
				dot += R[static_cast<size_t>(a) * d + k] * R[static_cast<size_t>(b) * d + k];
			}
			INFO("R R^T (" << a << "," << b << ")");
			CHECK(dot == Approx(a == b ? 1.0 : 0.0).margin(1e-12));
		}
	}

	// Orthogonal is not enough: det(R) = -1 is orthogonal too, and it is a REFLECTION —
	// a mirror image of the configuration. Distances and procrustes M2 would not notice
	// (procrustes admits reflection), so this is the only assertion that can catch it,
	// and without it "rotation" in the name and in the docs would be wrong. Reversing
	// the eigenvector columns for descending variance is an odd permutation whenever d
	// is even, so the risk is real rather than theoretical: d = 5 here and d = 4 in the
	// batching case below cover both parities.
	//
	// Determinant by cofactor expansion over the d! permutations is fine at this size
	// and shares no code with the implementation's Eigen call.
	std::vector<uint32_t> perm(d);
	for (uint32_t k = 0; k < d; ++k) {
		perm[k] = k;
	}
	double det = 0.0;
	do {
		// Sign of the permutation, by counting inversions.
		uint32_t inv = 0;
		for (uint32_t a = 0; a < d; ++a) {
			for (uint32_t b = a + 1; b < d; ++b) {
				if (perm[a] > perm[b]) {
					++inv;
				}
			}
		}
		double term = (inv % 2 == 0) ? 1.0 : -1.0;
		for (uint32_t a = 0; a < d; ++a) {
			term *= R[static_cast<size_t>(a) * d + perm[a]];
		}
		det += term;
	} while (std::next_permutation(perm.begin(), perm.end()));
	CHECK(det == Approx(1.0).margin(1e-10));

	// And distances really are unchanged, checked on the configuration itself rather
	// than inferred from orthogonality.
	const auto rotated = ApplyPrincipalTransform(Y, n, d, R, acc.Mean());
	for (uint32_t i = 0; i < 25; ++i) {
		for (uint32_t j = i + 1; j < 25; ++j) {
			double before = 0.0, after = 0.0;
			for (uint32_t k = 0; k < d; ++k) {
				const double b = Y[static_cast<size_t>(i) * d + k] - Y[static_cast<size_t>(j) * d + k];
				const double a2 = rotated[static_cast<size_t>(i) * d + k] - rotated[static_cast<size_t>(j) * d + k];
				before += b * b;
				after += a2 * a2;
			}
			INFO("pair (" << i << "," << j << ")");
			CHECK(std::sqrt(after) == Approx(std::sqrt(before)).epsilon(1e-12));
		}
	}
}

TEST_CASE("principal axes are independent of how the configuration is batched", "[progressive]") {
	// The accumulator sees the configuration one BATCH at a time, and batch boundaries
	// are an I/O choice that must never change a coordinate. Adding in three uneven
	// chunks has to give the same transform as adding everything at once.
	const uint32_t n = 300, d = 3;
	std::mt19937 rng(7);
	std::normal_distribution<double> g(0.0, 1.0);
	std::vector<double> Y(static_cast<size_t>(n) * d);
	for (auto &v : Y) {
		v = g(rng) * 1.7 + 0.4;
	}
	PrincipalAxisAccumulator whole(d);
	whole.Add(Y.data(), n);

	PrincipalAxisAccumulator chunked(d);
	chunked.Add(Y.data(), 7);
	chunked.Add(Y.data() + static_cast<size_t>(7) * d, 143);
	chunked.Add(Y.data() + static_cast<size_t>(150) * d, n - 150);

	REQUIRE(chunked.count() == whole.count());
	const auto rw = whole.Rotation(), rc = chunked.Rotation();
	const auto mw = whole.Mean(), mc = chunked.Mean();
	for (uint32_t k = 0; k < d; ++k) {
		CHECK(mc[k] == Approx(mw[k]).margin(1e-12));
	}
	for (size_t k = 0; k < rw.size(); ++k) {
		CHECK(rc[k] == Approx(rw[k]).margin(1e-10));
	}
}

TEST_CASE("principal-axis accumulator fails loud on too few samples", "[progressive]") {
	// A covariance needs two points. Returning identity instead would silently emit an
	// unrotated configuration while claiming rotation was applied.
	PrincipalAxisAccumulator acc(3);
	CHECK_THROWS_AS(acc.Rotation(), std::invalid_argument);
	const double one[3] = {1.0, 2.0, 3.0};
	acc.Add(one, 1);
	CHECK_THROWS_AS(acc.Rotation(), std::invalid_argument);
	acc.Add(one, 1);
	CHECK_NOTHROW(acc.Rotation());
}

// ============================================================================
// Negative-eigenvalue modes returned as axes
// ============================================================================
//
// The FSVD backend ranks the Gram matrix's modes by |eigenvalue| and reports
// magnitudes. When the distances are far enough from Euclidean that a negative
// eigenvalue outranks one PCoA would keep (positive, or zero once fewer than n_dims
// are positive), it returns that mode as an axis with a positive eigenvalue; nothing
// in its output says so. PCoA's target is the largest
// POSITIVE eigenvalues, so such an axis is not a PCoA axis. These tests pin the
// check that recovers the sign, which every PCoA function relies on.

using miint::progressive::FindNegativeAxis;
using miint::progressive::NegativeAxis;

namespace {

// Shortest-path distances on the complete bipartite graph K_{m,m}: 2 within a side,
// 1 across. Its centered Gram matrix has one negative eigenvalue that outranks every
// positive one (computed independently, numpy.linalg.eigvalsh of -1/2 J D^2 J: K3,3
// is 2,2,2,2,0,-2.5 and K4,4 is 2 (x6),0,-4), so one requested axis returns it.
Oracle MakeBipartiteOracle(uint32_t m) {
	Oracle o;
	o.n = 2 * m;
	o.d_true = 0; // not a point configuration
	for (uint32_t i = 0; i < o.n; ++i) {
		char buf[16];
		std::snprintf(buf, sizeof(buf), "s%04u", i);
		o.ids.emplace_back(buf);
		o.index.emplace(o.ids.back(), i);
	}
	o.dm.resize(static_cast<size_t>(o.n) * o.n, 0.0f);
	for (uint32_t i = 0; i < o.n; ++i) {
		for (uint32_t j = 0; j < o.n; ++j) {
			if (i != j) {
				o.dm[static_cast<size_t>(i) * o.n + j] = ((i < m) == (j < m)) ? 2.0f : 1.0f;
			}
		}
	}
	return o;
}

} // namespace

TEST_CASE("FindNegativeAxis recovers the sign the backend drops", "[progressive][negative_axis]") {
	const Oracle k33 = MakeBipartiteOracle(3);
	const Ordination ord = OrdinateWithSkbb(k33, /*n_dims=*/1, /*seed=*/42);
	// the backend reports the -2.5 mode as +2.5
	REQUIRE(ord.eig[0] == Approx(2.5).epsilon(1e-4));

	const NegativeAxis neg =
	    FindNegativeAxis(k33.dm.data(), /*is_distances=*/true, k33.n, ord.coords.data(), ord.eig.data(), /*d=*/1);
	REQUIRE(neg.axis == 0);
	CHECK(neg.signed_value == Approx(-2.5).epsilon(1e-4));
	CHECK(neg.reported == Approx(2.5).epsilon(1e-4));
	CHECK(neg.largest == Approx(2.5).epsilon(1e-4));

	// The same answer from the centered Gram matrix, the form pcoa / unifrac_pcoa use.
	std::vector<float> gram(static_cast<size_t>(k33.n) * k33.n);
	skbb_center_distance_matrix_fp32(k33.n, k33.dm.data(), gram.data());
	const NegativeAxis from_gram =
	    FindNegativeAxis(gram.data(), /*is_distances=*/false, k33.n, ord.coords.data(), ord.eig.data(), /*d=*/1);
	REQUIRE(from_gram.axis == 0);
	CHECK(from_gram.signed_value == Approx(neg.signed_value).epsilon(1e-5));
}

TEST_CASE("FindNegativeAxis passes positive axes, including a numerically zero one", "[progressive][negative_axis]") {
	// Euclidean points in a plane: G is positive semidefinite of rank 2. Asking for
	// three axes makes the third numerically zero, with whatever sign fp32 noise gives
	// it; that is not a negative mode and must not be reported.
	const Oracle plane = MakeEuclideanOracle(/*n=*/12, /*d_true=*/2, /*seed=*/7);
	const Ordination ord = OrdinateWithSkbb(plane, /*n_dims=*/3, /*seed=*/42);
	const NegativeAxis neg =
	    FindNegativeAxis(plane.dm.data(), /*is_distances=*/true, plane.n, ord.coords.data(), ord.eig.data(), /*d=*/3);
	CHECK(neg.axis == -1);
}

TEST_CASE("FindNegativeAxis reports a negative axis only past 1% of the largest eigenvalue",
          "[progressive][negative_axis]") {
	// The threshold is documented (scikit-bio's warn_neg_eigval): a returned negative
	// axis under 1% of the largest eigenvalue is routine for ecological distances and
	// must stay quiet, and one past it must be reported. G = 100 v1 v1' + 0.5 v2 v2' +
	// s v3 v3', with v1..v3 orthonormal and orthogonal to the ones vector, is a
	// centered Gram matrix whose two largest-magnitude modes are v1 and v3, so those
	// are the axes the backend would return at d = 2. The largest eigenvalue is 100,
	// not 1, so the test also fails a threshold that ignores it (an absolute 0.01
	// would report s = -0.9). The check is driven directly, without the FSVD, so s
	// sits exactly where the test puts it.
	constexpr uint32_t n = 4, d = 2;
	const double v1[n] = {0.5, 0.5, -0.5, -0.5};
	const double v2[n] = {0.5, -0.5, 0.5, -0.5};
	const double v3[n] = {0.5, -0.5, -0.5, 0.5};
	const auto check = [&](double s) {
		std::vector<float> gram(n * n);
		for (uint32_t i = 0; i < n; ++i) {
			for (uint32_t j = 0; j < n; ++j) {
				gram[i * n + j] = static_cast<float>(100.0 * v1[i] * v1[j] + 0.5 * v2[i] * v2[j] + s * v3[i] * v3[j]);
			}
		}
		std::vector<float> coords(n * d); // sample-major; axis 0 is v1, axis 1 is v3
		for (uint32_t i = 0; i < n; ++i) {
			coords[i * d + 0] = static_cast<float>(10.0 * v1[i]);
			coords[i * d + 1] = static_cast<float>(v3[i] * std::sqrt(std::abs(s)));
		}
		const float eig[d] = {100.0f, static_cast<float>(std::abs(s))};
		return FindNegativeAxis(gram.data(), /*is_distances=*/false, n, coords.data(), eig, d);
	};
	CHECK(check(-0.9).axis == -1);
	const NegativeAxis past = check(-1.1);
	REQUIRE(past.axis == 1);
	CHECK(past.signed_value == Approx(-1.1).epsilon(1e-4));
}

// pcoa and unifrac_pcoa check their axes against the centered matrix that
// skbb_pcoa_fsvd_inplace_fp32 leaves in its buffer, instead of copying an n x n
// matrix first (2.5 GB at 25,000 samples). That is the backend's behavior, not its
// documented contract, so it is pinned here: a submodule bump that changes it
// fails this test rather than silently feeding the check the wrong matrix.
TEST_CASE("skbb's in-place PCoA leaves the centered matrix in its buffer", "[progressive][negative_axis]") {
	// skbb's centering sums the grand total of -d^2/2 across OpenMP threads, in an order
	// OpenMP leaves unspecified (docs/diversity.md#progressive-repro), so on several
	// threads two centerings of one matrix can differ by a shift of that grand mean: an
	// ULP or two of the largest element. One thread compares exactly. Four stand in for
	// the several threads production can give one ordination, and compare to within
	// 1e-5 times the largest element: far above that drift, far below how far the
	// uncentered matrix differs.
	const Oracle o = MakeEuclideanOracle(/*n=*/16, /*d_true=*/4, /*seed=*/11);
	const auto expected_and_buffer = [&o](int n_threads) {
		miint::unifrac::OmpThreadPin pin(n_threads);
		std::vector<float> expected(o.dm.size());
		skbb_center_distance_matrix_fp32(o.n, o.dm.data(), expected.data());

		std::vector<float> buf = o.dm;
		const uint32_t d = 3;
		std::vector<float> eig(d), coords(static_cast<size_t>(o.n) * d), prop(d);
		skbb_pcoa_fsvd_inplace_fp32(o.n, buf.data(), d, /*seed=*/42, eig.data(), coords.data(), prop.data());
		return std::make_pair(std::move(expected), std::move(buf));
	};

	const auto one = expected_and_buffer(1);
	for (size_t i = 0; i < one.second.size(); ++i) {
		REQUIRE(one.second[i] == one.first[i]);
	}

	const auto four = expected_and_buffer(4);
	float largest = 0.0f;
	for (const float v : four.first) {
		largest = std::max(largest, std::abs(v));
	}
	for (size_t i = 0; i < four.second.size(); ++i) {
		REQUIRE(std::abs(four.second[i] - four.first[i]) <= 1e-5f * largest);
	}
}

TEST_CASE("progressive PCoA reports a negative-eigenvalue axis from the reference and from a batch",
          "[progressive][negative_axis]") {
	// K4,4 with three anchors from each side: the anchor block is the induced K3,3,
	// and the one batch's block (anchors + the other two) is all of K4,4. Both
	// ordinations return their negative mode as the single axis.
	const Oracle k44 = MakeBipartiteOracle(4);
	const std::vector<std::string> anchors {"s0000", "s0001", "s0002", "s0004", "s0005", "s0006"};
	const std::vector<std::string> remaining {"s0003", "s0007"};
	const auto provider = [&k44](const std::vector<std::string> &req) {
		return SliceBlock(k44, req);
	};
	const ProgressivePcoaResult result =
	    RunProgressivePcoa(anchors, remaining, /*n_dims=*/1, /*batch_size=*/2, /*seed=*/42, /*n_threads=*/1, provider);
	REQUIRE(result.reference_negative_axis.axis == 0);
	CHECK(result.reference_negative_axis.signed_value == Approx(-2.5).epsilon(1e-4));
	REQUIRE(result.batches.size() == 1);
	REQUIRE(result.batches[0].negative_axis.axis == 0);
	CHECK(result.batches[0].negative_axis.signed_value == Approx(-4.0).epsilon(1e-4));
}

TEST_CASE("progressive PCoA reports no negative-eigenvalue axis on Euclidean input", "[progressive][negative_axis]") {
	const Oracle oracle = MakeEuclideanOracle(/*n=*/60, /*d_true=*/3, /*seed=*/5);
	const std::vector<std::string> anchors(oracle.ids.begin(), oracle.ids.begin() + 15);
	const std::vector<std::string> remaining(oracle.ids.begin() + 15, oracle.ids.end());
	const auto provider = [&oracle](const std::vector<std::string> &req) {
		return SliceBlock(oracle, req);
	};
	const ProgressivePcoaResult result =
	    RunProgressivePcoa(anchors, remaining, /*n_dims=*/3, /*batch_size=*/10, /*seed=*/1, /*n_threads=*/1, provider);
	CHECK(result.reference_negative_axis.axis == -1);
	REQUIRE(!result.batches.empty());
	for (const auto &b : result.batches) {
		CHECK(b.negative_axis.axis == -1);
	}
}
