#include "hypothesis_tests.hpp"

#include "absquant.hpp"
#include "alignment_functions_internal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>

namespace miint {
namespace stats {

using absquant::RegularizedIncompleteBetaC;
using absquant::StudentTSurvival;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kSqrtHalf = 0.70710678118654752440;
constexpr double kInvSqrtTwoPi = 0.39894228040143267794;

// ---------------------------------------------------------------------------------
// Shared pieces

//! Average ranks (1-based) of `values`, as scipy.stats.rankdata(method='average'),
//! and the tie term sum(t^3 - t) over groups of t equal values.
struct Ranks {
	std::vector<double> rank;
	double tie_term = 0.0;
	bool has_ties = false;
};

Ranks AverageRanks(const std::vector<double> &values) {
	const size_t n = values.size();
	std::vector<size_t> order(n);
	std::iota(order.begin(), order.end(), size_t {0});
	std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return values[a] < values[b]; });
	Ranks out;
	out.rank.resize(n);
	for (size_t i = 0; i < n;) {
		size_t j = i + 1;
		while (j < n && values[order[j]] == values[order[i]]) {
			++j;
		}
		// ranks i+1 .. j share their mean, a whole or half integer
		const double rank = 0.5 * static_cast<double>(i + 1 + j);
		for (size_t k = i; k < j; ++k) {
			out.rank[order[k]] = rank;
		}
		const double t = static_cast<double>(j - i);
		out.tie_term += t * t * t - t;
		out.has_ties = out.has_ties || j - i > 1;
		i = j;
	}
	return out;
}

//! Standard normal CDF, as scipy.special.ndtr: erf near 0 and erfc in the tails, so
//! neither side loses relative precision.
double NormalCdf(double x) {
	const double z = x * kSqrtHalf;
	if (std::fabs(z) < kSqrtHalf) {
		return 0.5 + 0.5 * std::erf(z);
	}
	const double tail = 0.5 * std::erfc(std::fabs(z));
	return z > 0 ? 1.0 - tail : tail;
}

double NormalSurvival(double z) {
	return NormalCdf(-z);
}

//! The p-value of a statistic whose null distribution is symmetric about 0, from its
//! survival function (scipy.stats._stats_py._get_pvalue).
template <class Survival>
double SymmetricPValue(double statistic, Alternative alternative, Survival sf) {
	switch (alternative) {
	case Alternative::Less:
		return sf(-statistic);
	case Alternative::Greater:
		return sf(statistic);
	case Alternative::TwoSided:
		return 2.0 * sf(std::fabs(statistic));
	}
	return kNaN;
}

double Mean(const std::vector<double> &v) {
	double sum = 0.0;
	for (double x : v) {
		sum += x;
	}
	return sum / static_cast<double>(v.size());
}

bool IsConstant(const std::vector<double> &v) {
	return std::all_of(v.begin(), v.end(), [&](double x) { return x == v[0]; });
}

//! The p-value from the two tails P(S <= s) and P(S >= s) of a discrete null
//! distribution: one tail, or twice the smaller, capped at 1.
double PValueFromTails(double lower, double upper, Alternative alternative) {
	switch (alternative) {
	case Alternative::Less:
		return lower;
	case Alternative::Greater:
		return upper;
	case Alternative::TwoSided:
		return std::min(1.0, 2.0 * std::min(lower, upper));
	}
	return kNaN;
}

// ---------------------------------------------------------------------------------
// Mann-Whitney U

//! An unsigned 128-bit integer with only the wrapping add and subtract the exact
//! Mann-Whitney count needs. Wrapping is harmless: every intermediate is a
//! coefficient of a polynomial whose final coefficients are nonnegative and below
//! 2^128 (the caller checks), so arithmetic mod 2^128 ends on the true values.
//! (__int128 would do, but MSVC has none.)
struct U128 {
	uint64_t lo = 0;
	uint64_t hi = 0;

	U128 &operator+=(const U128 &b) {
		lo += b.lo;
		hi += b.hi + (lo < b.lo ? 1 : 0);
		return *this;
	}
	U128 &operator-=(const U128 &b) {
		const uint64_t borrow = lo < b.lo ? 1 : 0;
		lo -= b.lo;
		hi -= b.hi + borrow;
		return *this;
	}
	double ToDouble() const {
		return static_cast<double>(hi) * 18446744073709551616.0 + static_cast<double>(lo);
	}
};

//! Largest number of counts the exact Mann-Whitney U distribution builds (16 bytes
//! each, so 64 MiB): past it, mann_whitney_u raises rather than allocate per row.
constexpr size_t kMaxExactCounts = size_t {1} << 22;

//! P(U <= k) for the Mann-Whitney U of untied samples of sizes m and n.
//!
//! The number of arrangements with U = u is the coefficient of q^u in the Gaussian
//! binomial [m + n choose m]_q, built up as
//!     [n + j choose j]_q = [n + j - 1 choose j - 1]_q * (1 - q^(n + j)) / (1 - q^j)
//! for j = 1..m: a subtraction and a running sum per step, each reading only lower
//! coefficients, so truncating at k is exact. O(m * k), m the smaller size. Past the
//! midpoint the complement 1 - P(U <= mn - k - 1) is taken instead (U is symmetric),
//! which keeps k below mn/2 and loses nothing, the result then being at least 1/2.
double MannWhitneyExactCdf(size_t m, size_t n, size_t k) {
	if (m > n) {
		std::swap(m, n);
	}
	const size_t pairs = m * n;
	if (k >= pairs) {
		return 1.0;
	}
	if (2 * k > pairs) {
		return 1.0 - MannWhitneyExactCdf(m, n, pairs - k - 1);
	}
	// C(m + n, m) arrangements, which also bounds every count
	double total = 1.0;
	for (size_t j = 1; j <= m; ++j) {
		total *= static_cast<double>(n + j) / static_cast<double>(j);
	}
	if (!(total < 0x1p127) || k >= kMaxExactCounts) {
		throw InvalidInputException("mann_whitney_u: the exact p-value scipy uses for samples of " + std::to_string(m) +
		                            " and " + std::to_string(n) + " untied values is too large to count here");
	}
	std::vector<U128> coef(k + 1);
	coef[0].lo = 1;
	for (size_t j = 1; j <= m; ++j) {
		const size_t drop = n + j;
		for (size_t u = k; u >= drop && u <= k; --u) {
			coef[u] -= coef[u - drop];
		}
		for (size_t u = j; u <= k; ++u) {
			coef[u] += coef[u - j];
		}
	}
	U128 cdf;
	for (const auto &c : coef) {
		cdf += c;
	}
	return cdf.ToDouble() / total;
}

// ---------------------------------------------------------------------------------
// Wilcoxon signed-rank

//! P(S <= observed) and P(S >= observed), where S is the sum of a uniformly random
//! subset of `weights` (nonnegative integers): counted over all 2^n subsets.
std::pair<double, double> SubsetSumTails(const std::vector<uint64_t> &weights, uint64_t observed) {
	uint64_t max_sum = 0;
	for (auto w : weights) {
		max_sum += w;
	}
	std::vector<uint64_t> counts(max_sum + 1, 0);
	counts[0] = 1;
	uint64_t reach = 0;
	for (auto w : weights) {
		reach += w;
		for (uint64_t s = reach; s >= w && s <= reach; --s) {
			counts[s] += counts[s - w];
		}
	}
	uint64_t lower = 0, upper = 0;
	for (uint64_t s = 0; s <= max_sum; ++s) {
		lower += s <= observed ? counts[s] : 0;
		upper += s >= observed ? counts[s] : 0;
	}
	const double total = std::ldexp(1.0, static_cast<int>(weights.size()));
	return {static_cast<double>(lower) / total, static_cast<double>(upper) / total};
}

// ---------------------------------------------------------------------------------
// Root finding for the t quantile

//! Brent's method: the root of f in [a, b], where f(a) and f(b) differ in sign, to a
//! few ulps.
template <class F>
double Brent(F f, double a, double b) {
	double fa = f(a), fb = f(b);
	if (std::fabs(fa) < std::fabs(fb)) {
		std::swap(a, b);
		std::swap(fa, fb);
	}
	double c = a, fc = fa, d = b - a;
	bool bisected = true;
	for (int iteration = 0; iteration < 500 && fb != 0.0; ++iteration) {
		const double tol = 4.0 * std::numeric_limits<double>::epsilon() * std::fabs(b);
		if (std::fabs(b - a) <= tol) {
			break;
		}
		double s;
		if (fa != fc && fb != fc) {
			s = a * fb * fc / ((fa - fb) * (fa - fc)) + b * fa * fc / ((fb - fa) * (fb - fc)) +
			    c * fa * fb / ((fc - fa) * (fc - fb));
		} else {
			s = b - fb * (b - a) / (fb - fa);
		}
		const double lo = std::min((3.0 * a + b) / 4.0, b), hi = std::max((3.0 * a + b) / 4.0, b);
		if (!(s > lo && s < hi) || (bisected && std::fabs(s - b) >= std::fabs(b - c) / 2.0) ||
		    (!bisected && std::fabs(s - b) >= std::fabs(c - d) / 2.0) || (bisected && std::fabs(b - c) < tol) ||
		    (!bisected && std::fabs(c - d) < tol)) {
			s = (a + b) / 2.0;
			bisected = true;
		} else {
			bisected = false;
		}
		const double fs = f(s);
		d = c;
		c = b;
		fc = fb;
		if ((fa < 0) != (fs < 0)) {
			b = s;
			fb = fs;
		} else {
			a = s;
			fa = fs;
		}
		if (std::fabs(fa) < std::fabs(fb)) {
			std::swap(a, b);
			std::swap(fa, fb);
		}
	}
	return b;
}

} // namespace

Alternative ParseAlternative(const std::string &alternative, const std::string &function) {
	if (alternative == "two-sided") {
		return Alternative::TwoSided;
	}
	if (alternative == "less") {
		return Alternative::Less;
	}
	if (alternative == "greater") {
		return Alternative::Greater;
	}
	throw InvalidInputException(function + ": alternative must be 'two-sided', 'less' or 'greater', got '" +
	                            alternative + "'");
}

TestResult MannWhitneyU(const std::vector<double> &x, const std::vector<double> &y, Alternative alternative) {
	const size_t n1 = x.size(), n2 = y.size();
	std::vector<double> pooled(x);
	pooled.insert(pooled.end(), y.begin(), y.end());
	const Ranks ranks = AverageRanks(pooled);
	double r1 = 0.0;
	for (size_t i = 0; i < n1; ++i) {
		r1 += ranks.rank[i];
	}
	const double d1 = static_cast<double>(n1), d2 = static_cast<double>(n2);
	const double u1 = r1 - d1 * (d1 + 1.0) / 2.0;
	const double u2 = d1 * d2 - u1;
	// the U whose upper tail is the p-value, and the factor for two sides
	double u = u1, factor = 1.0;
	if (alternative == Alternative::Less) {
		u = u2;
	} else if (alternative == Alternative::TwoSided) {
		u = std::max(u1, u2);
		factor = 2.0;
	}
	double p;
	if ((n1 <= 8 || n2 <= 8) && !ranks.has_ties) {
		// P(U >= u) = P(U <= n1*n2 - u) by symmetry; u is whole without ties
		p = MannWhitneyExactCdf(n1, n2, static_cast<size_t>(d1 * d2 - u));
	} else {
		const double n = d1 + d2;
		const double s = std::sqrt(d1 * d2 / 12.0 * ((n + 1.0) - ranks.tie_term / (n * (n - 1.0))));
		// continuity correction: the upper tail includes the mass at u
		p = NormalSurvival((u - d1 * d2 / 2.0 - 0.5) / s);
	}
	return {u1, std::max(0.0, std::min(1.0, p * factor))};
}

TestResult WilcoxonSignedRank(const std::vector<double> &x, const std::vector<double> &y, Alternative alternative) {
	const size_t n_pairs = x.size();
	std::vector<double> nonzero;
	for (size_t i = 0; i < n_pairs; ++i) {
		const double d = x[i] - y[i];
		if (d != 0.0) {
			nonzero.push_back(d);
		}
	}
	const size_t count = nonzero.size();
	const bool has_zeros = count < n_pairs;
	std::vector<double> magnitude(count);
	for (size_t i = 0; i < count; ++i) {
		magnitude[i] = std::fabs(nonzero[i]);
	}
	const Ranks ranks = AverageRanks(magnitude);
	double r_plus = 0.0, r_minus = 0.0;
	for (size_t i = 0; i < count; ++i) {
		(nonzero[i] > 0 ? r_plus : r_minus) += ranks.rank[i];
	}
	const double statistic = alternative == Alternative::TwoSided ? std::min(r_plus, r_minus) : r_plus;

	if (n_pairs <= 13 || (n_pairs <= 50 && !has_zeros && !ranks.has_ties)) {
		// R+ is the sum of a uniformly random subset of the ranks. Untied, that is
		// scipy's exact distribution over ranks 1..n; with zeros or ties (13 pairs at
		// most) it is scipy's exhaustive sign-flip permutation test, where flipping a
		// zero leaves R+ alone. Doubled, the ranks are whole numbers either way.
		std::vector<uint64_t> weights(count);
		for (size_t i = 0; i < count; ++i) {
			weights[i] = static_cast<uint64_t>(2.0 * ranks.rank[i]);
		}
		const auto tails = SubsetSumTails(weights, static_cast<uint64_t>(2.0 * r_plus));
		return {statistic, PValueFromTails(tails.first, tails.second, alternative)};
	}
	const double n = static_cast<double>(count);
	const double mean = n * (n + 1.0) * 0.25;
	const double se = std::sqrt((n * (n + 1.0) * (2.0 * n + 1.0) - ranks.tie_term / 2.0) / 24.0);
	return {statistic, SymmetricPValue((r_plus - mean) / se, alternative, NormalSurvival)};
}

TestResult TTestInd(const std::vector<double> &x, const std::vector<double> &y, Alternative alternative) {
	const double n1 = static_cast<double>(x.size()), n2 = static_cast<double>(y.size());
	const double m1 = Mean(x), m2 = Mean(y);
	double ss1 = 0.0, ss2 = 0.0;
	for (double v : x) {
		ss1 += (v - m1) * (v - m1);
	}
	for (double v : y) {
		ss2 += (v - m2) * (v - m2);
	}
	// a single value has no variance, but contributes nothing to the pooled one
	const double v1 = n1 == 1.0 ? 0.0 : ss1 / (n1 - 1.0), v2 = n2 == 1.0 ? 0.0 : ss2 / (n2 - 1.0);
	const double df = n1 + n2 - 2.0;
	const double pooled = ((n1 - 1.0) * v1 + (n2 - 1.0) * v2) / df;
	const double t = (m1 - m2) / std::sqrt(pooled * (1.0 / n1 + 1.0 / n2));
	return {t, SymmetricPValue(t, alternative, [df](double s) { return StudentTSurvival(s, df); })};
}

TestResult PearsonR(const std::vector<double> &x, const std::vector<double> &y, Alternative alternative) {
	if (IsConstant(x) || IsConstant(y)) {
		return {kNaN, kNaN};
	}
	// centred, each side scaled by its largest deviation before the norm so the
	// squares cannot overflow, then clipped: as scipy forms it
	const size_t n = x.size();
	const double xmean = Mean(x), ymean = Mean(y);
	std::vector<double> xm(n), ym(n);
	double xmax = 0.0, ymax = 0.0;
	for (size_t i = 0; i < n; ++i) {
		xm[i] = x[i] - xmean;
		ym[i] = y[i] - ymean;
		xmax = std::max(xmax, std::fabs(xm[i]));
		ymax = std::max(ymax, std::fabs(ym[i]));
	}
	double xss = 0.0, yss = 0.0;
	for (size_t i = 0; i < n; ++i) {
		xss += (xm[i] / xmax) * (xm[i] / xmax);
		yss += (ym[i] / ymax) * (ym[i] / ymax);
	}
	const double xnorm = xmax * std::sqrt(xss), ynorm = ymax * std::sqrt(yss);
	double r = 0.0;
	for (size_t i = 0; i < n; ++i) {
		r += (xm[i] / xnorm) * (ym[i] / ynorm);
	}
	r = std::max(-1.0, std::min(1.0, r));
	if (n == 2) {
		return {std::round(r), 1.0};
	}
	// Under H0, y = (r + 1)/2 is Beta(n/2 - 1, n/2 - 1). y is rounded as scipy rounds
	// it, so an r within an ulp of 1 gives scipy's p = 0 rather than the 1e-32 the
	// exact r would; each tail then takes the complement 1 - y as well, which is exact
	// for y >= 1/2.
	const double a = static_cast<double>(n) / 2.0 - 1.0;
	const auto cdf = [a](double rv) {
		const double y = (rv + 1.0) / 2.0;
		return RegularizedIncompleteBetaC(a, a, y, 1.0 - y);
	};
	const auto sf = [a](double rv) {
		const double y = (rv + 1.0) / 2.0;
		return RegularizedIncompleteBetaC(a, a, 1.0 - y, y);
	};
	switch (alternative) {
	case Alternative::Less:
		return {r, cdf(r)};
	case Alternative::Greater:
		return {r, sf(r)};
	case Alternative::TwoSided:
		return {r, 2.0 * sf(std::fabs(r))};
	}
	return {r, kNaN};
}

TestResult SpearmanR(const std::vector<double> &x, const std::vector<double> &y, Alternative alternative) {
	if (IsConstant(x) || IsConstant(y)) {
		return {kNaN, kNaN};
	}
	const auto rx = AverageRanks(x).rank, ry = AverageRanks(y).rank;
	// numpy.corrcoef of the ranks: the covariance over each standard deviation
	const size_t n = x.size();
	const double mx = Mean(rx), my = Mean(ry);
	double sxy = 0.0, sxx = 0.0, syy = 0.0;
	for (size_t i = 0; i < n; ++i) {
		sxy += (rx[i] - mx) * (ry[i] - my);
		sxx += (rx[i] - mx) * (rx[i] - mx);
		syy += (ry[i] - my) * (ry[i] - my);
	}
	const double ddof = static_cast<double>(n) - 1.0;
	double rs = sxy / ddof / std::sqrt(sxx / ddof) / std::sqrt(syy / ddof);
	rs = std::max(-1.0, std::min(1.0, rs));
	const double df = static_cast<double>(n) - 2.0;
	const double t = rs * std::sqrt(std::max(df / ((rs + 1.0) * (1.0 - rs)), 0.0));
	return {rs, SymmetricPValue(t, alternative, [df](double s) { return StudentTSurvival(s, df); })};
}

double NormalQuantile(double q) {
	if (std::isnan(q) || q < 0.0 || q > 1.0) {
		return kNaN;
	}
	if (q == 0.0 || q == 1.0) {
		return q == 0.0 ? -kInf : kInf;
	}
	if (q == 0.5) {
		return 0.0;
	}
	// solve in the lower tail, where p keeps its relative precision; 1 - q is exact
	// for q >= 0.5 (Sterbenz)
	const bool upper = q > 0.5;
	const double p = upper ? 1.0 - q : q;
	// Abramowitz and Stegun 26.2.23 to start (error below 4.5e-4), then Halley steps
	// on NormalCdf(x) = p, which converge cubically
	const double t = std::sqrt(-2.0 * std::log(p));
	double x = -(t - (2.515517 + 0.802853 * t + 0.010328 * t * t) /
	                     (1.0 + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t));
	for (int iteration = 0; iteration < 8; ++iteration) {
		const double newton = (NormalCdf(x) - p) / (kInvSqrtTwoPi * std::exp(-0.5 * x * x));
		const double step = newton / (1.0 + 0.5 * x * newton);
		x -= step;
		if (std::fabs(step) <= 1e-17 * std::fabs(x)) {
			break;
		}
	}
	return upper ? -x : x;
}

double StudentTQuantile(double q, double df) {
	if (std::isnan(q) || std::isnan(df) || df <= 0.0 || q < 0.0 || q > 1.0) {
		return kNaN;
	}
	if (std::isinf(df)) {
		return NormalQuantile(q);
	}
	if (q == 0.0 || q == 1.0) {
		return q == 0.0 ? -kInf : kInf;
	}
	if (q == 0.5) {
		return 0.0;
	}
	const bool upper = q > 0.5;
	const double p = upper ? 1.0 - q : q; // the tail probability, exact as above
	// t >= 0 with P(T > t) = p, on the log scale so tiny tails stay well conditioned
	const double log_p = std::log(p);
	const auto f = [&](double t) {
		return std::log(StudentTSurvival(t, df)) - log_p;
	};
	// bracket the root: the survival function falls below p before hi overflows for any
	// df > 0 and p > 0 (it decays like t^-df), unless it fails to evaluate
	double hi = 1.0;
	double f_hi = f(hi);
	while (f_hi > 0.0 && std::isfinite(hi)) {
		hi *= 2.0;
		f_hi = f(hi);
	}
	if (std::isnan(f_hi)) {
		return kNaN;
	}
	if (std::isinf(hi)) {
		return upper ? kInf : -kInf;
	}
	const double t = Brent(f, 0.0, hi);
	return upper ? t : -t;
}

std::vector<double> FdrBh(const std::vector<double> &p) {
	for (double v : p) {
		if (!(v >= 0.0 && v <= 1.0)) {
			throw InvalidInputException("fdr_bh: every p-value must be in [0, 1], got " + std::to_string(v));
		}
	}
	const size_t m = p.size();
	if (m <= 1) {
		return p;
	}
	std::vector<size_t> order(m);
	std::iota(order.begin(), order.end(), size_t {0});
	std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return p[a] < p[b]; });
	// p_(i) * m / i, then a running minimum from the largest p down
	std::vector<double> adjusted(m);
	for (size_t i = 0; i < m; ++i) {
		adjusted[i] = p[order[i]] * (static_cast<double>(m) / static_cast<double>(i + 1));
	}
	for (size_t i = m - 1; i-- > 0;) {
		adjusted[i] = std::min(adjusted[i], adjusted[i + 1]);
	}
	std::vector<double> q(m);
	for (size_t i = 0; i < m; ++i) {
		q[order[i]] = adjusted[i];
	}
	return q;
}

} // namespace stats
} // namespace miint
