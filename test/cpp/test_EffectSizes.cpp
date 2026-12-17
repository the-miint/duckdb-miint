#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <alignment_functions_internal.hpp>
#include <effect_sizes.hpp>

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

double BruteCohensD(const std::vector<double> &x, const std::vector<double> &y) {
	const size_t n = x.size();
	double mean = 0;
	for (size_t i = 0; i < n; ++i) {
		mean += x[i] - y[i];
	}
	mean /= n;
	double ss = 0;
	for (size_t i = 0; i < n; ++i) {
		ss += (x[i] - y[i] - mean) * (x[i] - y[i] - mean);
	}
	const double sd = n > 1 ? std::sqrt(ss / (n - 1)) : kNaN;
	return sd > 0 ? mean / sd : 0.0;
}

// Shrout & Fleiss ICC(2,1) from the textbook mean squares, k = 2 raters
double BruteIcc(const std::vector<double> &x, const std::vector<double> &y) {
	const double n = x.size();
	double grand = 0, mx = 0, my = 0;
	for (size_t i = 0; i < x.size(); ++i) {
		grand += x[i] + y[i];
		mx += x[i];
		my += y[i];
	}
	grand /= 2 * n;
	mx /= n;
	my /= n;
	double ssr = 0, sst = 0;
	for (size_t i = 0; i < x.size(); ++i) {
		const double row = (x[i] + y[i]) / 2;
		ssr += 2 * (row - grand) * (row - grand);
		sst += (x[i] - grand) * (x[i] - grand) + (y[i] - grand) * (y[i] - grand);
	}
	const double ssc = n * ((mx - grand) * (mx - grand) + (my - grand) * (my - grand));
	const double msr = ssr / (n - 1), msc = ssc, mse = (sst - ssr - ssc) / (n - 1);
	const double denominator = msr + mse + 2 * (msc - mse) / n;
	return denominator == 0 ? 1.0 : (msr - mse) / denominator;
}

const std::vector<double> kX = {3.1, 0.4, 2.2, 2.2, 5.0, -1.0, 2.2, 7.5, 0.4};
const std::vector<double> kY = {2.2, 1.0, 0.4, 4.4, 2.2, 3.3, 6.0, 0.0, 1.5};

} // namespace

TEST_CASE("LinearQuantile is numpy.nanquantile's linear method", "[effect_sizes]") {
	// goldens from numpy 2.x
	CHECK(LinearQuantile({3.0, 1.0, 2.0, kNaN, 5.0}, 0.025) == 1.075);
	CHECK(LinearQuantile({3.0, 1.0, 2.0, kNaN, 5.0}, 0.975) == 4.85);
	CHECK(LinearQuantile({0.1, 0.7}, 0.5) == 0.39999999999999997);
	CHECK(LinearQuantile({4.0}, 0.3) == 4.0);
	CHECK(LinearQuantile({1.0, 2.0}, 0.0) == 1.0);
	CHECK(LinearQuantile({1.0, 2.0}, 1.0) == 2.0);
	CHECK(std::isnan(LinearQuantile({kNaN}, 0.5)));
	CHECK(std::isnan(LinearQuantile({}, 0.5)));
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

TEST_CASE("Degenerate inputs follow mib's conventions", "[effect_sizes]") {
	// one pair, or no spread in the differences: d is 0
	CHECK(PairedCohensD({1.0}, {0.0}, {}).estimate == 0.0);
	CHECK(PairedCohensD({1.0, 2.0, 3.0}, {0.0, 1.0, 2.0}, {}).estimate == 0.0);
	// no variance at all: ICC is 1
	CHECK(Icc21({2.0, 2.0, 2.0}, {2.0, 2.0, 2.0}, {}).estimate == 1.0);
	// a resample of one pair has no sd, so its d is 0 and the interval stays finite
	const auto one = PairedCohensD({1.0}, {0.0}, {20, 1, 0.95});
	CHECK(one.ci_low == 0.0);
	CHECK(one.ci_high == 0.0);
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
	// large enough that the replicates are split over the pool
	std::vector<double> x(4000), y(5000);
	for (size_t i = 0; i < x.size(); ++i) {
		x[i] = std::sin(i * 0.37) + 0.1 * (i % 7);
	}
	for (size_t i = 0; i < y.size(); ++i) {
		y[i] = std::cos(i * 0.11) + 0.05 * (i % 5);
	}
	BootstrapOptions serial {999, 17, 0.95, 1};
	BootstrapOptions parallel {999, 17, 0.95, 4};
	const auto a = CliffsDelta(x, y, serial);
	const auto b = CliffsDelta(x, y, parallel);
	CHECK(a.ci_low == b.ci_low);
	CHECK(a.ci_high == b.ci_high);
	std::vector<double> y4(y.begin(), y.begin() + x.size());
	const auto c = PairedCohensD(x, y4, {999, 17, 0.95, 1});
	const auto d = PairedCohensD(x, y4, {999, 17, 0.95, 3});
	CHECK(c.ci_low == d.ci_low);
	CHECK(c.ci_high == d.ci_high);
}
