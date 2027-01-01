#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <array>
#include <cstdint>
#include <numeric>
#include <vector>

#include "rarefy_core.hpp"

using miint::rarefy::Hypergeometric;
using miint::rarefy::SampleStream;
using miint::rarefy::WithoutReplacement;
using miint::rarefy::WithReplacement;

namespace {

double LogChoose(int64_t n, int64_t k) {
	return std::lgamma(static_cast<double>(n + 1)) - std::lgamma(static_cast<double>(k + 1)) -
	       std::lgamma(static_cast<double>(n - k + 1));
}

// Pearson's chi-square of `draws` hypergeometric variates against the exact pmf, over the cells whose
// expected count is at least 5 (the rest pooled into one cell), over its critical value at p = 1e-4
// (Wilson-Hilferty): below 1 for a correct sampler, but for one draw in 10,000.
double ChiSquareOverCritical(int64_t good, int64_t bad, int64_t sample, int draws, uint64_t seed) {
	const int64_t lo = std::max<int64_t>(0, sample - bad);
	const int64_t hi = std::min(sample, good);
	std::vector<double> observed(hi - lo + 1, 0.0);
	auto rng = SampleStream(seed, "chi-square");
	for (int i = 0; i < draws; ++i) {
		const int64_t k = Hypergeometric(rng, good, bad, sample);
		REQUIRE(k >= lo);
		REQUIRE(k <= hi);
		observed[k - lo] += 1.0;
	}
	const double log_total = LogChoose(good + bad, sample);
	double chi = 0.0, pooled_observed = 0.0, pooled_expected = 0.0;
	int cells = 0;
	for (int64_t k = lo; k <= hi; ++k) {
		const double expected = draws * std::exp(LogChoose(good, k) + LogChoose(bad, sample - k) - log_total);
		if (expected >= 5.0) {
			chi += (observed[k - lo] - expected) * (observed[k - lo] - expected) / expected;
			++cells;
		} else {
			pooled_observed += observed[k - lo];
			pooled_expected += expected;
		}
	}
	if (pooled_expected >= 5.0) {
		chi += (pooled_observed - pooled_expected) * (pooled_observed - pooled_expected) / pooled_expected;
		++cells;
	}
	REQUIRE(cells >= 2);
	const double df = cells - 1;
	const double z = 3.719; // the normal's upper 1e-4 point
	const double critical = df * std::pow(1.0 - 2.0 / (9.0 * df) + z * std::sqrt(2.0 / (9.0 * df)), 3.0);
	return chi / critical;
}

} // namespace

TEST_CASE("Hypergeometric follows the exact distribution", "[rarefy]") {
	// (good, bad, sample): the one-at-a-time path (sample < 10, or within 10 of the population), the
	// rejection path on both sides of good = bad and of half the population, and a deep sample
	const std::vector<std::array<int64_t, 3>> cases = {{5, 7, 4},         {30, 3, 25},           {50, 50, 9},
	                                                   {40, 60, 30},      {60, 40, 30},          {200, 30, 150},
	                                                   {1000, 9000, 500}, {20000, 30000, 10000}, {7, 993, 300}};
	uint64_t seed = 1;
	for (const auto &c : cases) {
		INFO("good " << c[0] << " bad " << c[1] << " sample " << c[2]);
		CHECK(ChiSquareOverCritical(c[0], c[1], c[2], 200000, seed++) < 1.0);
	}
}

TEST_CASE("Hypergeometric edges are exact", "[rarefy]") {
	auto rng = SampleStream(3, "edges");
	CHECK(Hypergeometric(rng, 0, 10, 5) == 0);
	CHECK(Hypergeometric(rng, 10, 0, 5) == 5);
	CHECK(Hypergeometric(rng, 10, 10, 0) == 0);
	CHECK(Hypergeometric(rng, 10, 10, 20) == 10);
	CHECK(Hypergeometric(rng, 1000, 1000, 2000) == 1000);
}

TEST_CASE("WithoutReplacement keeps the contract", "[rarefy]") {
	const std::vector<int64_t> counts = {1, 0, 250, 3, 9000, 17, 40, 1, 1, 688};
	const int64_t total = std::accumulate(counts.begin(), counts.end(), int64_t {0});
	std::vector<int64_t> out(counts.size());
	auto rng = SampleStream(11, "contract");
	// depths below and above half the total exercise both the direct and the complement draw
	for (int64_t depth : {int64_t {0}, int64_t {1}, int64_t {37}, total / 2, total / 2 + 1, total - 3, total}) {
		INFO("depth " << depth);
		WithoutReplacement(rng, counts.data(), counts.size(), total, depth, out.data());
		CHECK(std::accumulate(out.begin(), out.end(), int64_t {0}) == depth);
		for (size_t j = 0; j < counts.size(); ++j) {
			CHECK(out[j] >= 0);
			CHECK(out[j] <= counts[j]);
		}
	}
	WithoutReplacement(rng, counts.data(), counts.size(), total, total, out.data());
	CHECK(out == counts);
}

TEST_CASE("WithoutReplacement's marginals have the hypergeometric mean", "[rarefy]") {
	const std::vector<int64_t> counts = {5, 120, 30, 845};
	const int64_t total = 1000, depth = 300;
	const int draws = 20000;
	std::vector<double> sum(counts.size(), 0.0);
	std::vector<int64_t> out(counts.size());
	auto rng = SampleStream(5, "means");
	for (int i = 0; i < draws; ++i) {
		WithoutReplacement(rng, counts.data(), counts.size(), total, depth, out.data());
		for (size_t j = 0; j < counts.size(); ++j) {
			sum[j] += static_cast<double>(out[j]);
		}
	}
	for (size_t j = 0; j < counts.size(); ++j) {
		const double p = static_cast<double>(counts[j]) / total;
		const double mean = depth * p;
		const double sd = std::sqrt(depth * p * (1 - p) * (total - depth) / (total - 1.0));
		// the mean of `draws` variates is within 5 standard errors
		CHECK(std::abs(sum[j] / draws - mean) < 5 * sd / std::sqrt(static_cast<double>(draws)) + 1e-12);
	}
}

TEST_CASE("WithReplacement sums to depth with the multinomial mean", "[rarefy]") {
	const std::vector<int64_t> counts = {2, 0, 8};
	const int draws = 20000;
	const int64_t depth = 50;
	std::vector<int64_t> out(counts.size());
	double sum0 = 0.0;
	bool exceeded = false;
	auto rng = SampleStream(9, "with");
	for (int i = 0; i < draws; ++i) {
		WithReplacement(rng, counts.data(), counts.size(), 10, depth, out.data());
		REQUIRE(out[0] + out[1] + out[2] == depth);
		REQUIRE(out[1] == 0);
		exceeded = exceeded || out[0] > counts[0];
		sum0 += static_cast<double>(out[0]);
	}
	CHECK(exceeded);
	// out[0] is binomial(50, 0.2): mean 10, sd 2.83
	CHECK(std::abs(sum0 / draws - 10.0) < 5 * 2.83 / std::sqrt(static_cast<double>(draws)));
}

TEST_CASE("SampleStream depends on the seed and the sample id only", "[rarefy]") {
	auto a = SampleStream(42, "s1");
	auto b = SampleStream(42, "s1");
	auto c = SampleStream(42, "s2");
	auto d = SampleStream(43, "s1");
	const auto first = a();
	CHECK(first == b());
	CHECK(first != c());
	CHECK(first != d());
}

TEST_CASE("Rarefaction draws are pinned", "[rarefy]") {
	// std::mt19937_64's sequence is fixed by the standard and no sampler here is the standard library's, so a seed
	// gives these draws on every platform whose log and sqrt round the same at the samplers' acceptance thresholds
	// (docs/diversity.md). The expected draw is this code's own output, not a
	// reference's: a change here changes every seeded rarefaction.
	const std::vector<int64_t> counts = {3, 40, 0, 7, 150, 12, 1, 87};
	std::vector<int64_t> out(counts.size());
	auto rng = SampleStream(42, "sample-A");
	WithoutReplacement(rng, counts.data(), counts.size(), 300, 100, out.data());
	const std::vector<int64_t> expected = {0, 13, 0, 1, 54, 2, 0, 30};
	CHECK(out == expected);
}
