#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <ancombc2.hpp>

#include <cmath>
#include <limits>
#include <vector>

using namespace miint::ancombc;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinRel;

// The whole fit is pinned against scikit-bio by the parity goldens
// (data/ancombc2/expected.csv.gz, test/sql/ancombc2_parity.test). These cases pin its
// pieces against scipy and scikit-bio directly, and its input checks.

namespace {

const double kNaN = std::numeric_limits<double>::quiet_NaN();

// A design of an intercept and one two-level factor over 2k samples.
Design TwoGroups(size_t k) {
	Design d;
	d.x = Eigen::MatrixXd::Ones(2 * k, 2);
	Factor g;
	g.start = 1;
	g.n_levels = 2;
	for (size_t i = 0; i < 2 * k; ++i) {
		g.level.push_back(i < k ? 0 : 1);
		d.x(i, 1) = i < k ? 0 : 1;
	}
	d.factors.push_back(g);
	d.names = {"Intercept", "group[T.b]"};
	return d;
}

} // namespace

TEST_CASE("NelderMead1D takes scipy's steps", "[ancombc2]") {
	// goldens: scipy 1.17.1 minimize(method='Nelder-Mead', bounds=[(0, None)],
	// options={'xatol': 1e-8, 'fatol': 1e-8})
	const auto square = [](double c) {
		return [c](double x) {
			return (x - c) * (x - c);
		};
	};
	CHECK(NelderMead1D([](double x) { return (x - 3) * (x - 3) + 1; }, 1.0, 0.0, 1e-8, 1e-8) == 3.0000000000000044);
	CHECK(NelderMead1D(square(-2), 0.5, 0.0, 1e-8, 1e-8) == 0.0);
	CHECK(NelderMead1D(square(0.7), 0.0, 0.0, 1e-8, 1e-8) == 0.7000000000000007);
	// ANCOM-BC2's kappa objective: 0.5 * sum(w * (r / (v + x) + log(v + x)))
	const double w[] = {0.2, 0.5, 0.9, 0.1}, r[] = {1.0, 2.5, 0.3, 4.0}, v[] = {0.3, 0.05, 1.2, 0.6};
	const auto kappa = [&](double x) {
		double s = 0;
		for (int j = 0; j < 4; ++j) {
			s += w[j] * (r[j] / (v[j] + x) + std::log(v[j] + x));
		}
		return 0.5 * s;
	};
	CHECK_THAT(NelderMead1D(kappa, 1.0, 0.0, 1e-8, 1e-8), WithinRel(1.313749694824219, 1e-14));
	CHECK_THAT(NelderMead1D(kappa, 0.0, 0.0, 1e-8, 1e-8), WithinRel(1.313749633789064, 1e-14));
	CHECK_THAT(NelderMead1D(kappa, 25.0, 0.0, 1e-8, 1e-8), WithinRel(1.3137496635317802, 1e-14));
}

TEST_CASE("AdjustPValues is scikit-bio's, NaN left out", "[ancombc2]") {
	// goldens: skbio.stats.composition._utils._adjust_pvalues (scikit-bio 0.7.4)
	const std::vector<double> p = {0.01, 0.04, kNaN, 0.03, 0.2, 0.04, 0.9};
	const auto check = [&](PAdjust m, std::vector<double> want) {
		const auto got = AdjustPValues(p, m);
		REQUIRE(got.size() == want.size());
		for (size_t i = 0; i < got.size(); ++i) {
			if (std::isnan(want[i])) {
				CHECK(std::isnan(got[i]));
			} else {
				CHECK_THAT(got[i], WithinRel(want[i], 1e-15));
			}
		}
	};
	check(PAdjust::Holm, {0.06, 0.16, kNaN, 0.15, 0.4, 0.16, 0.9});
	check(PAdjust::BenjaminiHochberg,
	      {0.060000000000000005, 0.060000000000000005, kNaN, 0.060000000000000005, 0.24, 0.060000000000000005, 0.9});
	check(PAdjust::Bonferroni, {0.06, 0.24, kNaN, 0.18, 1.0, 0.24, 1.0});
	check(PAdjust::BenjaminiYekutieli, {0.147, 0.147, kNaN, 0.147, 0.588, 0.147, 1.0});
	const auto all_nan = AdjustPValues({kNaN, kNaN}, PAdjust::Holm);
	REQUIRE(all_nan.size() == 2);
	CHECK(std::isnan(all_nan[1]));
}

TEST_CASE("A feature with no counts in one group gets no estimate", "[ancombc2]") {
	// 6 samples a side; f2 has counts only in group b, so its fit has one level left
	Eigen::MatrixXd counts(12, 4);
	for (int i = 0; i < 12; ++i) {
		counts(i, 0) = 20 + 3 * i;
		counts(i, 1) = 50 + (i % 4) * 7;
		counts(i, 2) = i < 6 ? 0 : 10 + i;
		counts(i, 3) = 35 - 2 * (i % 5);
	}
	const Result r = Ancombc2(counts, TwoGroups(6), {});
	REQUIRE(r.log_fc.rows() == 4);
	REQUIRE(r.log_fc.cols() == 2);
	REQUIRE(r.p_value.rows() == 4);
	REQUIRE(r.p_value.cols() == 2);
	REQUIRE(r.significant.rows() == 4);
	REQUIRE(r.significant.cols() == 2);
	for (int c = 0; c < 2; ++c) {
		CHECK(std::isnan(r.log_fc(2, c)));
		CHECK(r.p_value(2, c) == 1.0);
		CHECK_FALSE(r.significant(2, c));
		CHECK(std::isfinite(r.log_fc(0, c)));
	}
}

TEST_CASE("Ancombc2 rejects bad input", "[ancombc2]") {
	Eigen::MatrixXd counts = Eigen::MatrixXd::Constant(6, 3, 5.0);
	const Design d = TwoGroups(3);
	Options o;
	o.alpha = 1.0;
	CHECK_THROWS_WITH(Ancombc2(counts, d, o), ContainsSubstring("alpha"));
	counts(0, 0) = -1;
	CHECK_THROWS_WITH(Ancombc2(counts, d, {}), ContainsSubstring("non-negative"));
	counts(0, 0) = kNaN;
	CHECK_THROWS_WITH(Ancombc2(counts, d, {}), ContainsSubstring("finite"));
	CHECK_THROWS_WITH(Ancombc2(Eigen::MatrixXd::Ones(4, 3), d, {}), ContainsSubstring("does not match"));
	// two samples and two coefficients leave no residual degrees of freedom
	CHECK_THROWS_WITH(Ancombc2(Eigen::MatrixXd::Constant(2, 3, 5.0), TwoGroups(1), {}),
	                  ContainsSubstring("needs more samples than coefficients"));
}
