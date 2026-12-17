#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <alignment_functions_internal.hpp>
#include <effect_sizes.hpp>
#include <stats_common.hpp>

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

using namespace miint::stats;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

// The point estimates are pinned against scipy/numpy by the parity goldens
// (data/stats_tests/effect_sizes.csv.gz, test/sql/effect_sizes_parity.test). These cases
// pin the bootstrap: every replicate is rebuilt here from its stream as an explicit
// resample and its statistic computed by brute force, so the count-based shortcuts in
// effect_sizes.cpp are checked against the definition.

namespace {

const double kNaN = std::numeric_limits<double>::quiet_NaN();

std::vector<double> Expand(const std::vector<double> &values, const std::vector<uint32_t> &counts) {
	std::vector<double> out;
	for (size_t i = 0; i < values.size(); ++i) {
		out.insert(out.end(), counts[i], values[i]);
	}
	return out;
}

// 2U / (n1 n2) - 1, with 2U = 2 (pairs x above y) + (ties) counted pair by pair
double BruteDelta(const std::vector<double> &x, const std::vector<double> &y) {
	uint64_t twice_u = 0;
	for (double a : x) {
		for (double b : y) {
			twice_u += a > b ? 2 : a == b ? 1 : 0;
		}
	}
	return static_cast<double>(twice_u) / (static_cast<double>(x.size()) * y.size()) - 1;
}

// d_z by definition; an infinite difference leaves it infinity over infinity, NaN
double BruteCohensD(const std::vector<double> &x, const std::vector<double> &y) {
	const size_t n = x.size();
	double mean = 0;
	for (size_t i = 0; i < n; ++i) {
		mean += x[i] - y[i];
	}
	mean /= n;
	if (!std::isfinite(mean)) {
		return kNaN;
	}
	double ss = 0;
	for (size_t i = 0; i < n; ++i) {
		ss += (x[i] - y[i] - mean) * (x[i] - y[i] - mean);
	}
	const double sd = n > 1 ? std::sqrt(ss / (n - 1)) : kNaN;
	return sd > 0 ? mean / sd : 0.0;
}

// The two-way ANOVA mean squares of Shrout & Fleiss (1979), Table 1, for n targets
// (rows) rated by k judges (columns): between targets (BMS), between judges (JMS) and
// residual (EMS).
struct MeanSquares {
	double bms, jms, ems;
};

MeanSquares ShroutFleissMeanSquares(const std::vector<std::vector<double>> &ratings) {
	const size_t n = ratings.size(), k = ratings[0].size();
	double grand = 0;
	std::vector<double> row(n, 0), col(k, 0);
	for (size_t i = 0; i < n; ++i) {
		for (size_t j = 0; j < k; ++j) {
			grand += ratings[i][j];
			row[i] += ratings[i][j];
			col[j] += ratings[i][j];
		}
	}
	grand /= n * k;
	double ssb = 0, ssj = 0, sst = 0;
	for (size_t i = 0; i < n; ++i) {
		ssb += k * (row[i] / k - grand) * (row[i] / k - grand);
		for (size_t j = 0; j < k; ++j) {
			sst += (ratings[i][j] - grand) * (ratings[i][j] - grand);
		}
	}
	for (size_t j = 0; j < k; ++j) {
		ssj += n * (col[j] / n - grand) * (col[j] / n - grand);
	}
	const double sse = sst - ssb - ssj;
	return {ssb / (n - 1.0), ssj / (k - 1.0), sse / ((n - 1.0) * (k - 1.0))};
}

// ICC(2,1) as Shrout & Fleiss (1979) estimate it, (BMS - EMS) / (BMS + (k-1) EMS +
// k (JMS - EMS) / n), for any number of judges; 1 when its denominator is 0
double ShroutFleissIcc21(const std::vector<std::vector<double>> &ratings) {
	const double n = ratings.size(), k = ratings[0].size();
	const auto ms = ShroutFleissMeanSquares(ratings);
	const double denominator = ms.bms + (k - 1) * ms.ems + k * (ms.jms - ms.ems) / n;
	return denominator == 0 ? 1.0 : (ms.bms - ms.ems) / denominator;
}

// the same for two raters, x and y
double BruteIcc(const std::vector<double> &x, const std::vector<double> &y) {
	std::vector<std::vector<double>> ratings;
	for (size_t i = 0; i < x.size(); ++i) {
		ratings.push_back({x[i], y[i]});
	}
	return ShroutFleissIcc21(ratings);
}

const std::vector<double> kX = {3.1, 0.4, 2.2, 2.2, 5.0, -1.0, 2.2, 7.5, 0.4};
const std::vector<double> kY = {2.2, 1.0, 0.4, 4.4, 2.2, 3.3, 6.0, 0.0, 1.5};

} // namespace

TEST_CASE("LinearQuantile is numpy.nanquantile's linear method", "[effect_sizes]") {
	// expected values from numpy 2.4.3's nanquantile
	CHECK(LinearQuantile({3.0, 1.0, 2.0, kNaN, 5.0}, 0.025) == 1.075);
	CHECK(LinearQuantile({3.0, 1.0, 2.0, kNaN, 5.0}, 0.975) == 4.85);
	CHECK(LinearQuantile({0.1, 0.7}, 0.5) == 0.39999999999999997);
	CHECK(LinearQuantile({4.0}, 0.3) == 4.0);
	CHECK(LinearQuantile({1.0, 2.0}, 0.0) == 1.0);
	CHECK(LinearQuantile({1.0, 2.0}, 1.0) == 2.0);
	CHECK(std::isnan(LinearQuantile({kNaN}, 0.5)));
	CHECK(std::isnan(LinearQuantile({}, 0.5)));
	// q outside [0, 1], NaN included, is refused rather than extrapolated
	CHECK_THROWS_WITH(LinearQuantile({1.0, 2.0}, -0.1), ContainsSubstring("q must be in [0, 1]"));
	CHECK_THROWS_WITH(LinearQuantile({1.0, 2.0}, 1.5), ContainsSubstring("q must be in [0, 1]"));
	CHECK_THROWS_WITH(LinearQuantile({1.0, 2.0}, kNaN), ContainsSubstring("q must be in [0, 1]"));
}

TEST_CASE("The ICC oracle reproduces Shrout and Fleiss's published example", "[effect_sizes]") {
	// Shrout & Fleiss (1979), Psychological Bulletin 86(2), 420-428: Table 2's four
	// ratings on six targets, Table 3's mean squares and Table 4's ICC(2,1), each to the
	// precision printed. Icc21 takes two raters, so the four-judge example checks the
	// oracle the tests below hold Icc21 to; it is written from the paper's Table 1 and
	// ICC(2,1) formula.
	const std::vector<std::vector<double>> table2 = {{9, 2, 5, 8}, {6, 1, 3, 2},  {8, 4, 6, 8},
	                                                 {7, 1, 2, 6}, {10, 5, 6, 9}, {6, 2, 4, 7}};
	const auto ms = ShroutFleissMeanSquares(table2);
	CHECK(std::round(ms.bms * 100) / 100 == 11.24);
	CHECK(std::round(ms.jms * 100) / 100 == 32.49);
	CHECK(std::round(ms.ems * 100) / 100 == 1.02);
	CHECK(std::round(ShroutFleissIcc21(table2) * 100) / 100 == 0.29);
}

TEST_CASE("Each replicate draws n indices uniformly from its own stream", "[effect_sizes]") {
	std::vector<uint32_t> a, b;
	auto s1 = BootstrapStream(42, 7);
	auto s2 = BootstrapStream(42, 7);
	DrawCounts(s1, 50, a);
	DrawCounts(s2, 50, b);
	CHECK(a == b);
	uint64_t total = 0;
	for (auto c : a) {
		total += c;
	}
	CHECK(total == 50);
	auto s3 = BootstrapStream(42, 8);
	DrawCounts(s3, 50, b);
	CHECK(a != b);
	auto s4 = BootstrapStream(43, 7);
	DrawCounts(s4, 50, b);
	CHECK(a != b);
}

TEST_CASE("Cliff's delta and its bootstrap match brute force, ties included", "[effect_sizes]") {
	const BootstrapOptions options {200, 11, 0.9};
	const auto got = CliffsDelta(kX, kY, options);
	CHECK(got.estimate == BruteDelta(kX, kY));
	std::vector<double> boot;
	for (uint32_t r = 0; r < options.n_bootstrap; ++r) {
		auto rng = BootstrapStream(11, r);
		std::vector<uint32_t> cx, cy;
		DrawCounts(rng, kX.size(), cx);
		DrawCounts(rng, kY.size(), cy);
		boot.push_back(BruteDelta(Expand(kX, cx), Expand(kY, cy)));
	}
	// delta is a ratio of exact integers, so the brute force gives the same bits
	CHECK(got.ci_low == LinearQuantile(boot, (1 - 0.9) / 2));
	CHECK(got.ci_high == LinearQuantile(boot, 1 - (1 - 0.9) / 2));
	CHECK(got.ci_low < got.estimate);
	CHECK(got.estimate < got.ci_high);
}

TEST_CASE("Cliff's delta at the extremes and with infinities", "[effect_sizes]") {
	CHECK(CliffsDelta({5, 6}, {1, 2, 3}, {}).estimate == 1.0);
	CHECK(CliffsDelta({1}, {5, 6}, {}).estimate == -1.0);
	CHECK(CliffsDelta({2, 2}, {2}, {}).estimate == 0.0);
	const double inf = std::numeric_limits<double>::infinity();
	CHECK(CliffsDelta({inf, -inf}, {0.0, inf}, {}).estimate == BruteDelta({inf, -inf}, {0.0, inf}));
}

TEST_CASE("Paired Cohen's d and ICC(2,1) bootstraps match brute force", "[effect_sizes]") {
	const BootstrapOptions options {150, 3, 0.95};
	const auto d = PairedCohensD(kX, kY, options);
	const auto icc = Icc21(kX, kY, options);
	CHECK_THAT(d.estimate, WithinRel(BruteCohensD(kX, kY), 1e-13));
	CHECK_THAT(icc.estimate, WithinRel(BruteIcc(kX, kY), 1e-13));
	std::vector<double> boot_d, boot_icc;
	for (uint32_t r = 0; r < options.n_bootstrap; ++r) {
		auto rng = BootstrapStream(3, r);
		std::vector<uint32_t> c;
		DrawCounts(rng, kX.size(), c);
		const auto x = Expand(kX, c), y = Expand(kY, c);
		boot_d.push_back(BruteCohensD(x, y));
		boot_icc.push_back(BruteIcc(x, y));
	}
	CHECK_THAT(d.ci_low, WithinAbs(LinearQuantile(boot_d, 0.025), 1e-12));
	CHECK_THAT(d.ci_high, WithinAbs(LinearQuantile(boot_d, 0.975), 1e-12));
	CHECK_THAT(icc.ci_low, WithinAbs(LinearQuantile(boot_icc, 0.025), 1e-12));
	CHECK_THAT(icc.ci_high, WithinAbs(LinearQuantile(boot_icc, 0.975), 1e-12));
}

TEST_CASE("An infinite value only affects the replicates that draw it", "[effect_sizes]") {
	const double inf = std::numeric_limits<double>::infinity();
	const std::vector<double> x = {inf, 1, 3, 4, 5, 2, 6, 2}, y = {1, 3, 2, 2, 1, 0, 4, 1};
	const BootstrapOptions options {199, 1, 0.95};
	const auto d = PairedCohensD(x, y, options);
	const auto icc = Icc21(x, y, options);
	std::vector<double> boot_d, boot_icc;
	for (uint32_t r = 0; r < options.n_bootstrap; ++r) {
		auto rng = BootstrapStream(1, r);
		std::vector<uint32_t> c;
		DrawCounts(rng, x.size(), c);
		boot_d.push_back(BruteCohensD(Expand(x, c), Expand(y, c)));
		boot_icc.push_back(BruteIcc(Expand(x, c), Expand(y, c)));
	}
	CHECK_THAT(d.ci_low, WithinAbs(LinearQuantile(boot_d, 0.025), 1e-12));
	CHECK_THAT(d.ci_high, WithinAbs(LinearQuantile(boot_d, 0.975), 1e-12));
	CHECK(d.ci_high > 0);
	CHECK_THAT(icc.ci_high, WithinAbs(LinearQuantile(boot_icc, 0.975), 1e-12));
	CHECK(std::isfinite(icc.ci_high));
}

TEST_CASE("Degenerate inputs give the documented conventions", "[effect_sizes]") {
	// one pair, or no spread in the differences: d is 0
	CHECK(PairedCohensD({1.0}, {0.0}, {}).estimate == 0.0);
	CHECK(PairedCohensD({1.0, 2.0, 3.0}, {0.0, 1.0, 2.0}, {}).estimate == 0.0);
	// no variance at all: ICC is 1
	CHECK(Icc21({2.0, 2.0, 2.0}, {2.0, 2.0, 2.0}, {}).estimate == 1.0);
	// a resample of one pair has no sd, so its d is 0 and the interval stays finite
	const auto one = PairedCohensD({1.0}, {0.0}, {20, 1, 0.95});
	CHECK(one.ci_low == 0.0);
	CHECK(one.ci_high == 0.0);
	// an infinite difference: NaN, not 0 (which would read as no effect); a pair of
	// equal infinities has a NaN difference and is refused, as by WilcoxonSignedRank
	const double inf = std::numeric_limits<double>::infinity();
	CHECK(std::isnan(PairedCohensD({inf, 1.0, 2.0}, {0.0, 1.0, 1.0}, {}).estimate));
	CHECK(std::isnan(PairedCohensD({inf}, {0.0}, {}).estimate));
	CHECK(std::isnan(PairedCohensD({-inf, 1.0, 2.0}, {0.0, 1.0, 1.0}, {}).estimate));
	CHECK_THROWS_WITH(PairedCohensD({inf, 1.0, 2.0}, {inf, 3.0, 5.0}, {}),
	                  ContainsSubstring("x - y is NaN for a pair of equal infinities"));
}

TEST_CASE("No bootstrap gives a NaN interval; seeds reproduce", "[effect_sizes]") {
	const auto none = CliffsDelta(kX, kY, {});
	CHECK(std::isnan(none.ci_low));
	CHECK(std::isnan(none.ci_high));
	const auto a = PairedCohensD(kX, kY, {99, 5, 0.95});
	const auto b = PairedCohensD(kX, kY, {99, 5, 0.95});
	const auto c = PairedCohensD(kX, kY, {99, 6, 0.95});
	CHECK(a.ci_low == b.ci_low);
	CHECK(a.ci_high == b.ci_high);
	CHECK((a.ci_low != c.ci_low || a.ci_high != c.ci_high));
}

TEST_CASE("Effect sizes reject bad input", "[effect_sizes]") {
	CHECK_THROWS_WITH(CliffsDelta({}, {1.0}, {}), ContainsSubstring("both samples must be non-empty"));
	CHECK_THROWS_WITH(PairedCohensD({1.0, 2.0}, {1.0}, {}), ContainsSubstring("the same length, got 2 and 1"));
	CHECK_THROWS_WITH(Icc21({1.0, 2.0}, {1.0, 2.0}, {}), ContainsSubstring("at least 3 pairs, got 2"));
	CHECK_THROWS_WITH(CliffsDelta({1.0}, {1.0}, {10, 1, 1.0}), ContainsSubstring("confidence must be between 0"));
	CHECK_THROWS_WITH(CliffsDelta({1.0}, {1.0}, {10, 1, kNaN}), ContainsSubstring("confidence must be between 0"));
}

TEST_CASE("The interval is the same on any number of threads", "[effect_sizes]") {
	// large enough that every statistic's replicates are split over the pool: the paired
	// ones draw n per replicate, Cliff's delta n per sample
	const size_t n = 5000;
	const uint32_t replicates = 999;
	REQUIRE(n * replicates >= kParallelDraws);
	std::vector<double> x(n), y(n);
	for (size_t i = 0; i < n; ++i) {
		x[i] = std::sin(i * 0.37) + 0.1 * (i % 7);
		y[i] = std::cos(i * 0.11) + 0.05 * (i % 5);
	}
	const BootstrapOptions serial {replicates, 17, 0.95, 1};
	const BootstrapOptions three {replicates, 17, 0.95, 3};
	const BootstrapOptions four {replicates, 17, 0.95, 4};
	const auto a = CliffsDelta(x, y, serial);
	const auto b = CliffsDelta(x, y, four);
	CHECK(a.ci_low == b.ci_low);
	CHECK(a.ci_high == b.ci_high);
	const auto c = PairedCohensD(x, y, serial);
	const auto d = PairedCohensD(x, y, three);
	CHECK(c.ci_low == d.ci_low);
	CHECK(c.ci_high == d.ci_high);
	const auto e = Icc21(x, y, serial);
	const auto f = Icc21(x, y, four);
	CHECK(e.ci_low == f.ci_low);
	CHECK(e.ci_high == f.ci_high);
}
