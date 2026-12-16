#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <absquant.hpp>
#include <alignment_functions_internal.hpp>
#include <hypothesis_tests.hpp>

#include <bitset>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <vector>

using namespace miint::stats;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinRel;

// The scipy parity goldens (data/stats_tests/, test/sql/stats_tests_parity.test) pin
// the values. These cases pin what a golden cannot: that the exact null distributions
// are the true ones (against brute-force enumeration), and the edges.

namespace {

// P(U >= u) for x's U, by enumerating every way to split 0..n1+n2-1 into the two
// samples (U counts pairs with x above y).
double BruteMwuSurvival(int n1, int n2, double u) {
	const int n = n1 + n2;
	int64_t at_least = 0, total = 0;
	for (uint32_t mask = 0; mask < (1u << n); ++mask) {
		if (static_cast<int>(std::bitset<32>(mask).count()) != n1) {
			continue;
		}
		double count = 0;
		int ys_below = 0;
		for (int i = 0; i < n; ++i) {
			if (mask & (1u << i)) {
				count += ys_below;
			} else {
				++ys_below;
			}
		}
		++total;
		at_least += count >= u;
	}
	return static_cast<double>(at_least) / static_cast<double>(total);
}

} // namespace

TEST_CASE("Alternatives parse as scipy spells them", "[hypothesis_tests]") {
	CHECK(ParseAlternative("two-sided", "f") == Alternative::TwoSided);
	CHECK(ParseAlternative("less", "f") == Alternative::Less);
	CHECK(ParseAlternative("greater", "f") == Alternative::Greater);
	CHECK_THROWS_WITH(ParseAlternative("two_sided", "mann_whitney_u"),
	                  ContainsSubstring("mann_whitney_u") && ContainsSubstring("two-sided"));
}

TEST_CASE("Exact Mann-Whitney U is the enumerated null distribution", "[hypothesis_tests]") {
	// x's values interleave y's so U takes every value in turn; no ties, sizes <= 8
	for (int n1 = 1; n1 <= 6; ++n1) {
		for (int n2 = 1; n2 <= 8; ++n2) {
			for (int shift = 0; shift <= n2; ++shift) {
				std::vector<double> x, y;
				for (int i = 0; i < n1; ++i) {
					x.push_back(2.0 * i + 2.0 * shift + 0.5);
				}
				for (int j = 0; j < n2; ++j) {
					y.push_back(2.0 * j);
				}
				const auto greater = MannWhitneyU(x, y, Alternative::Greater);
				INFO("n1=" << n1 << " n2=" << n2 << " U=" << greater.statistic);
				CHECK_THAT(greater.pvalue, WithinRel(BruteMwuSurvival(n1, n2, greater.statistic), 1e-14));
				const auto less = MannWhitneyU(x, y, Alternative::Less);
				CHECK(less.statistic == greater.statistic);
				CHECK_THAT(less.pvalue, WithinRel(BruteMwuSurvival(n2, n1, n1 * n2 - less.statistic), 1e-14));
			}
		}
	}
}

TEST_CASE("Exact Mann-Whitney U stays exact past 64 bits, and refuses past its bounds", "[hypothesis_tests]") {
	// 8 against 3000, x all below y: p = 1 / C(3008, 8), about 2.5e-23. C(3008, 8) is
	// above 2^64, where a 64-bit count would wrap.
	std::vector<double> x, y;
	for (int i = 0; i < 8; ++i) {
		x.push_back(i);
	}
	for (int j = 0; j < 3000; ++j) {
		y.push_back(100.0 + j);
	}
	double c = 1.0;
	for (int j = 1; j <= 8; ++j) {
		c *= (3000.0 + j) / j;
	}
	const auto r = MannWhitneyU(x, y, Alternative::Less);
	CHECK(r.statistic == 0.0);
	CHECK_THAT(r.pvalue, WithinRel(1.0 / c, 1e-13));

	std::vector<double> big;
	for (int j = 0; j < 400000; ++j) {
		big.push_back(100.0 + j);
	}
	CHECK_THROWS_WITH(MannWhitneyU(x, big, Alternative::TwoSided), ContainsSubstring("2^127"));
	// two values amid 4.3 million: U sits mid-range, past the 2^22 counts allowed
	std::vector<double> pair = {2.15e6 + 0.5, 2.15e6 + 1.5}, many;
	for (int j = 0; j < 4300000; ++j) {
		many.push_back(j);
	}
	CHECK_THROWS_WITH(MannWhitneyU(pair, many, Alternative::TwoSided), ContainsSubstring("4,194,304 terms"));
	// near either end the tail needs only a few counts, through the complement too
	pair = {0.5, 1.5};
	CHECK(MannWhitneyU(pair, many, Alternative::Less).pvalue > 0.0);
	const double greater = MannWhitneyU(pair, many, Alternative::Greater).pvalue; // 1 - P(U <= 2)
	CHECK(greater < 1.0);
	CHECK(greater > 1.0 - 1e-12);
	// with a tie the asymptotic method applies and there is no limit
	x[1] = x[0];
	CHECK(std::isfinite(MannWhitneyU(x, big, Alternative::TwoSided).pvalue));
}

TEST_CASE("Exact Wilcoxon is the enumerated sign-flip distribution", "[hypothesis_tests]") {
	// differences 1..n with signs from `signs`: R+ is the sum of the positive ones
	for (int n = 1; n <= 10; ++n) {
		for (uint32_t signs = 0; signs < (1u << n); signs += 1 + (signs % 7)) {
			std::vector<double> x(n), y(n, 0.0);
			double r_plus = 0;
			for (int i = 0; i < n; ++i) {
				x[i] = (signs & (1u << i)) ? (i + 1) : -(i + 1);
				r_plus += (signs & (1u << i)) ? (i + 1) : 0;
			}
			int64_t ge = 0;
			for (uint32_t s = 0; s < (1u << n); ++s) {
				double rp = 0;
				for (int i = 0; i < n; ++i) {
					rp += (s & (1u << i)) ? (i + 1) : 0;
				}
				ge += rp >= r_plus;
			}
			const auto r = WilcoxonSignedRank(x, y, Alternative::Greater);
			INFO("n=" << n << " signs=" << signs);
			CHECK(r.statistic == r_plus);
			CHECK(r.pvalue == static_cast<double>(ge) / static_cast<double>(1u << n));
		}
	}
}

TEST_CASE("Wilcoxon with zeros and ties runs the exhaustive permutation test", "[hypothesis_tests]") {
	// |d| = 0, 1, 1, 2: zero dropped, ranks 1.5, 1.5, 3 over the three nonzero. All
	// 8 sign patterns of the nonzero give R+ in {0, 1.5, 1.5, 3, 3, 4.5, 4.5, 6}.
	const std::vector<double> x = {5.0, 6.0, 7.0, 9.0};
	const std::vector<double> y = {5.0, 5.0, 8.0, 7.0}; // d = 0, 1, -1, 2: R+ = 4.5
	const auto greater = WilcoxonSignedRank(x, y, Alternative::Greater);
	CHECK(greater.statistic == 4.5);
	CHECK(greater.pvalue == 3.0 / 8.0);
	const auto less = WilcoxonSignedRank(x, y, Alternative::Less);
	CHECK(less.pvalue == 7.0 / 8.0);
	const auto two = WilcoxonSignedRank(x, y, Alternative::TwoSided);
	CHECK(two.statistic == 1.5);
	CHECK(two.pvalue == 0.75);
	// every difference zero: R+ = 0 in every pattern, so every p-value is 1
	const auto zero = WilcoxonSignedRank(x, x, Alternative::TwoSided);
	CHECK(zero.statistic == 0.0);
	CHECK(zero.pvalue == 1.0);
}

TEST_CASE("Correlations at the edges", "[hypothesis_tests]") {
	const std::vector<double> up = {1.0, 2.0, 3.0, 4.0};
	const std::vector<double> flat = {2.0, 2.0, 2.0, 2.0};
	CHECK(std::isnan(PearsonR(up, flat, Alternative::TwoSided).statistic));
	CHECK(std::isnan(PearsonR(up, flat, Alternative::TwoSided).pvalue));
	CHECK(std::isnan(SpearmanR(flat, up, Alternative::TwoSided).pvalue));
	const auto perfect = PearsonR(up, {3.0, 5.0, 7.0, 9.0}, Alternative::TwoSided);
	CHECK(perfect.statistic == 1.0);
	CHECK(perfect.pvalue == 0.0);
	const auto two = PearsonR({1.0, 2.0}, {5.0, 3.0}, Alternative::Greater);
	CHECK(two.statistic == -1.0);
	CHECK(two.pvalue == 1.0);
}

TEST_CASE("Quantiles invert the distributions and hold their ends", "[hypothesis_tests]") {
	constexpr double inf = std::numeric_limits<double>::infinity();
	CHECK(NormalQuantile(0.5) == 0.0);
	CHECK(NormalQuantile(0.0) == -inf);
	CHECK(NormalQuantile(1.0) == inf);
	CHECK(std::isnan(NormalQuantile(1.5)));
	CHECK(std::isnan(NormalQuantile(std::nan(""))));
	CHECK_THAT(NormalQuantile(0.3), WithinRel(-NormalQuantile(0.7), 1e-15));
	CHECK(StudentTQuantile(0.5, 3.0) == 0.0);
	CHECK(StudentTQuantile(1.0, 3.0) == inf);
	CHECK(std::isnan(StudentTQuantile(0.9, 0.0)));
	for (double df : {1.0, 2.5, 7.0, 40.0}) {
		for (double q : {1e-9, 0.01, 0.2, 0.8, 0.975}) {
			const double t = StudentTQuantile(q, df);
			INFO("df=" << df << " q=" << q);
			CHECK_THAT(miint::absquant::StudentTSurvival(t, df), WithinRel(1.0 - q, 1e-13));
		}
	}
}

TEST_CASE("Benjamini-Hochberg keeps the input order", "[hypothesis_tests]") {
	const auto q = FdrBh({0.04, 0.01, 0.03});
	REQUIRE(q.size() == 3);
	CHECK_THAT(q[0], WithinRel(0.04, 1e-15));
	CHECK_THAT(q[1], WithinRel(0.03, 1e-15));
	CHECK_THAT(q[2], WithinRel(0.04, 1e-15));
	CHECK(FdrBh({}).empty());
	CHECK(FdrBh({0.2}) == std::vector<double> {0.2});
	CHECK_THROWS_WITH(FdrBh({0.2, 1.5}), ContainsSubstring("[0, 1]"));
}

// The mpmath references below are 50-digit evaluations of the defining integrals:
//   sf(t, df) = mpmath.betainc(df/2, 1/2, 0, df/(df + t^2), regularized=True) / 2
//   t quantile: mpmath.findroot of sf(t, df) = p (near 1/2: of 1 - sf(t, df) = q)
//   normal quantile: sqrt(2) * mpmath.erfinv(2q - 1), or findroot of log ncdf(x) = log q
// at the double inputs shown (mpmath.mpf(q) of the double, not of its decimal), with
// mpmath 1.3.0. Far out, a 1e-12 tolerance allows for z = -log(tail) times the
// rounding of z, which exp(-z) turns into relative error.

TEST_CASE("Student's t survival holds up at large degrees of freedom", "[hypothesis_tests]") {
	// ttest_ind's df is n1 + n2 - 2. Values from scipy.stats.t.sf 1.17.1, then mpmath
	// either side of df = 1000 (where StudentTSurvival changes method) and far out.
	using miint::absquant::StudentTSurvival;
	CHECK_THAT(StudentTSurvival(2.0, 1e3), WithinRel(0.022885173246625808, 1e-13));
	CHECK_THAT(StudentTSurvival(2.576, 1e4), WithinRel(0.005004641744998717, 1e-13));
	CHECK_THAT(StudentTSurvival(2.0, 1e5), WithinRel(0.022751481728753246, 1e-13));
	CHECK_THAT(StudentTSurvival(2.576, 1e6), WithinRel(0.004997603389598539, 1e-13));
	CHECK_THAT(StudentTSurvival(5.0, 1e6), WithinRel(2.8669989354453713e-07, 1e-13));
	CHECK_THAT(StudentTSurvival(2.0, 999.0), WithinRel(0.022885308486878501296, 1e-13));
	CHECK_THAT(StudentTSurvival(2.0, 1001.0), WithinRel(0.022885038276710145793, 1e-13));
	CHECK_THAT(StudentTSurvival(5.0, 1e10), WithinRel(2.8665157671103236737e-7, 1e-13));
	CHECK_THAT(StudentTSurvival(30.0, 1e4), WithinRel(1.0221635237127853332e-189, 1e-12));
	CHECK_THAT(StudentTSurvival(40.0, 2000.0), WithinRel(7.1393092667809852942e-258, 1e-12));
	CHECK_THAT(StudentTSurvival(0.3, 1e30), WithinRel(0.38208857781104736693, 1e-14));
	CHECK_THAT(StudentTSurvival(-0.3, 1e30), WithinRel(1.0 - 0.38208857781104736693, 1e-14));
	// t^2/df overflowing, past df = 1000 and below: the tail underflows to 0 (scipy too)
	CHECK(StudentTSurvival(1e160, 2000.0) == 0.0);
	CHECK(StudentTSurvival(-1e160, 2000.0) == 1.0);
	CHECK(StudentTSurvival(1e160, 999.0) == 0.0);
	// df = inf is the normal (scipy.stats.norm.sf(2))
	CHECK_THAT(StudentTSurvival(2.0, std::numeric_limits<double>::infinity()), WithinRel(0.022750131948179195, 1e-15));
}

TEST_CASE("Quantiles keep their relative precision near 1/2 and far out", "[hypothesis_tests]") {
	// near 1/2 only an exact q - 1/2 keeps x's digits (scipy's t.ppf is off by 8e-6 at
	// df = 1, q = 1/2 + 1e-12, so these are mpmath's)
	CHECK_THAT(NormalQuantile(0.5 + 1e-12), WithinRel(2.5065728237018605e-12, 1e-14));
	CHECK_THAT(NormalQuantile(0.5 + 1e-7), WithinRel(2.5066282733116483e-7, 1e-14));
	CHECK_THAT(StudentTQuantile(0.5 + 1e-12, 10.0), WithinRel(2.5699211825956853e-12, 1e-14));
	CHECK_THAT(StudentTQuantile(0.5 + 1e-7, 10.0), WithinRel(2.5699780335778006e-7, 1e-14));
	CHECK_THAT(StudentTQuantile(0.5 + 1e-12, 1.0), WithinRel(3.1415231561563748e-12, 1e-14));
	CHECK_THAT(StudentTQuantile(0.5 + 1e-9, 1e6), WithinRel(2.5066288303958407e-9, 1e-14));
	// the smallest subnormal, where the pdf and cdf are subnormal too
	CHECK_THAT(NormalQuantile(4.9e-324), WithinRel(-38.467405617144346, 1e-15));
	// far tails: past t = 1e154, where t^2/df overflows, and at df = 3, where scipy
	// gives inf
	CHECK_THAT(StudentTQuantile(1e-300, 1.0), WithinRel(-1.0 / (3.14159265358979323846 * 1e-300), 1e-13));
	CHECK_THAT(StudentTQuantile(1e-300, 1.5), WithinRel(-5.2194694273446363e+199, 1e-12));
	CHECK_THAT(StudentTQuantile(1e-300, 3.0), WithinRel(-1.0331108360446529e+100, 1e-12));
	// central q at df below 1: the root runs far out (the bracket must not overflow)
	CHECK_THAT(StudentTQuantile(0.7, 0.5), WithinRel(1.0095258786071656, 1e-14));
	CHECK_THAT(StudentTQuantile(0.6, 0.01), WithinRel(246458794.80554222, 1e-12));
	CHECK_THAT(StudentTQuantile(0.74, 0.003), WithinRel(1.2694551766857648e+93, 1e-12));
	CHECK_THAT(StudentTQuantile(0.74, 0.001), WithinRel(1.5696572690028496e+282, 1e-12));
	CHECK_THAT(StudentTQuantile(0.5 + 1e-12, 0.001), WithinRel(6.3287980799336902e-11, 1e-13));
	CHECK(StudentTQuantile(0.7, 1e-300) == std::numeric_limits<double>::infinity());
	CHECK_THAT(StudentTQuantile(0.7499, 0.001), WithinRel(1.1362164584828254e+299, 1e-12));
	CHECK(StudentTQuantile(0.7499, 0.00097) == std::numeric_limits<double>::infinity()); // 2.26e308
	CHECK(std::isnan(StudentTQuantile(0.7, 4.94e-324)));                                 // df/2 rounds to 0; scipy NaN
	// a quantile past the largest double is infinite
	CHECK(StudentTQuantile(1e-300, 0.5) == -std::numeric_limits<double>::infinity());
	CHECK(StudentTQuantile(1.0 - 1e-16, 0.05) == std::numeric_limits<double>::infinity());
}

TEST_CASE("Infinite inputs: NaN for Pearson, an error for an equal pair, a rank otherwise", "[hypothesis_tests]") {
	const double inf = std::numeric_limits<double>::infinity();
	// scipy's pearsonr gives NaN here; a NaN r must not clamp to a perfect correlation
	auto r = PearsonR({inf, 1.0, 2.0}, {1.0, 2.0, 3.0}, Alternative::TwoSided);
	CHECK(std::isnan(r.statistic));
	CHECK(std::isnan(r.pvalue));
	r = PearsonR({inf, 1.0}, {1.0, 2.0}, Alternative::TwoSided);
	CHECK(std::isnan(r.pvalue));
	CHECK_THROWS_WITH(WilcoxonSignedRank({inf, 1.0, 2.0}, {inf, 3.0, 5.0}, Alternative::TwoSided),
	                  ContainsSubstring("equal infinities"));
	// an infinity ranks like any other value in the rank tests (scipy agrees)
	CHECK(MannWhitneyU({inf, 1.0, 2.0}, {3.0, 4.0}, Alternative::TwoSided).statistic == 2.0);
	CHECK(SpearmanR({inf, 1.0, 2.0}, {1.0, 2.0, 3.0}, Alternative::TwoSided).statistic == -0.5);
	// ttest_ind: NaN, unless the infinity is its sample's only value (scipy agrees)
	CHECK(std::isnan(TTestInd({inf, 1.0}, {1.0, 2.0}, Alternative::TwoSided).pvalue));
	const auto lone = TTestInd({inf}, {1.0, 2.0}, Alternative::TwoSided);
	CHECK((lone.statistic == inf && lone.pvalue == 0.0));
}

TEST_CASE("The incomplete beta keeps the far tail with both parameters large", "[hypothesis_tests]") {
	// pearson_r reaches a = b = n/2 - 1. References from mpmath at 50 digits, for the same
	// double x. What is left (~1e-13 at 1e-212) is the rounding of a log x, about -690.
	using miint::absquant::RegularizedIncompleteBetaC;
	CHECK_THAT(RegularizedIncompleteBetaC(150, 150, 0.01, 0.99), WithinRel(1.0592051042602047728e-212, 1e-12));
	CHECK_THAT(RegularizedIncompleteBetaC(150, 150, 0.3, 0.7), WithinRel(2.4806845671061285074e-13, 1e-13));
	CHECK_THAT(RegularizedIncompleteBetaC(40, 40, 1e-3, 0.999), WithinRel(5.1745826971554545866e-98, 1e-13));
	CHECK_THAT(RegularizedIncompleteBetaC(25, 60, 0.05, 0.95), WithinRel(2.5262687066687600052e-13, 1e-13));
}
