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

using absquant::NormalSurvival;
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

double NormalCdf(double x) {
	return NormalSurvival(-x);
}

//! v clamped to [lo, hi], with NaN kept (std::min and std::max would turn it into a
//! bound, reporting a perfect correlation or p = 1 for an undefined one).
double Clamp(double v, double lo, double hi) {
	return std::isnan(v) ? v : std::max(lo, std::min(hi, v));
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

//! P(U <= k) for the Mann-Whitney U of untied samples of sizes n1 and n2.
//!
//! The number of arrangements with U = u is the coefficient of q^u in the Gaussian
//! binomial [m + n choose m]_q (m, n the smaller and larger size), built up as
//!     [n + j choose j]_q = [n + j - 1 choose j - 1]_q * (1 - q^(n + j)) / (1 - q^j)
//! for j = 1..m: a subtraction and a running sum per step, each reading only lower
//! coefficients, so truncating at k is exact. O(m * k). Past the midpoint the
//! complement 1 - P(U <= mn - k - 1) is taken instead (U is symmetric), which keeps k
//! below mn/2 and loses nothing, the result then being at least 1/2.
double MannWhitneyExactCdf(size_t n1, size_t n2, size_t k) {
	const size_t pairs = n1 * n2;
	if (k >= pairs) {
		return 1.0;
	}
	const bool complement = 2 * k > pairs;
	if (complement) {
		k = pairs - k - 1;
	}
	const size_t m = std::min(n1, n2), n = std::max(n1, n2);
	const auto sizes = [&] {
		return "samples of " + std::to_string(n1) + " and " + std::to_string(n2) + " untied values";
	};
	// C(m + n, m) arrangements, which also bounds every count
	double total = 1.0;
	for (size_t j = 1; j <= m; ++j) {
		total *= static_cast<double>(n + j) / static_cast<double>(j);
	}
	if (!(total < 0x1p127)) {
		throw InvalidInputException(
		    "mann_whitney_u: the exact p-value scipy uses for " + sizes() +
		    " counts more than 2^127 arrangements, past the margin miint keeps below its 128-bit counter");
	}
	if (k >= kMaxExactCounts) {
		throw InvalidInputException("mann_whitney_u: the exact p-value scipy uses for " + sizes() +
		                            " needs more than 4,194,304 terms (64 MiB) of the exact distribution at this U");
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
	const double lower = cdf.ToDouble() / total;
	return complement ? 1.0 - lower : lower;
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

//! The root of f in [a, b], where f(a) and f(b) differ in sign, to a few ulps: Brent's
//! procedure `zero` (R. P. Brent, Algorithms for Minimization without Derivatives,
//! 1973, ch. 4), which keeps a bracket [b, c] with b the best estimate and takes an
//! inverse quadratic or secant step when it stays well inside the bracket and shrinks
//! fast enough, and a bisection otherwise.
template <class F>
double Brent(F f, double a, double b) {
	double fa = f(a), fb = f(b);
	double c = a, fc = fa, d = b - a, e = d;
	for (int iteration = 0; iteration < 500; ++iteration) {
		if ((fb > 0.0) == (fc > 0.0)) { // the root left [b, c]: c takes a's side again
			c = a;
			fc = fa;
			d = e = b - a;
		}
		if (std::fabs(fc) < std::fabs(fb)) { // b is the better end
			a = b;
			b = c;
			c = a;
			fa = fb;
			fb = fc;
			fc = fa;
		}
		const double tol = 2.0 * std::numeric_limits<double>::epsilon() * std::fabs(b) + 1e-300;
		const double m = 0.5 * (c - b);
		if (std::fabs(m) <= tol || fb == 0.0) {
			break;
		}
		if (std::fabs(e) < tol || std::fabs(fa) <= std::fabs(fb)) {
			d = e = m; // bisection
		} else {
			double p, q;
			const double sb = fb / fa;
			if (a == c) { // secant
				p = 2.0 * m * sb;
				q = 1.0 - sb;
			} else { // inverse quadratic interpolation
				const double qa = fa / fc, rb = fb / fc;
				p = sb * (2.0 * m * qa * (qa - rb) - (b - a) * (rb - 1.0));
				q = (qa - 1.0) * (rb - 1.0) * (sb - 1.0);
			}
			if (p > 0.0) {
				q = -q;
			} else {
				p = -p;
			}
			const double previous = e;
			e = d;
			if (2.0 * p < 3.0 * m * q - std::fabs(tol * q) && p < std::fabs(0.5 * previous * q)) {
				d = p / q;
			} else {
				d = e = m;
			}
		}
		a = b;
		fa = fb;
		b += std::fabs(d) > tol ? d : (m > 0.0 ? tol : -tol);
		fb = f(b);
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
	return {u1, Clamp(p * factor, 0.0, 1.0)};
}

TestResult WilcoxonSignedRank(const std::vector<double> &x, const std::vector<double> &y, Alternative alternative) {
	const size_t n_pairs = x.size();
	std::vector<double> nonzero;
	for (size_t i = 0; i < n_pairs; ++i) {
		const double d = x[i] - y[i];
		if (std::isnan(d)) {
			throw InvalidInputException("wilcoxon_signed_rank: x - y is NaN for a pair of equal infinities");
		}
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
	r = Clamp(r, -1.0, 1.0);
	if (std::isnan(r)) { // an infinite input
		return {kNaN, kNaN};
	}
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
	rs = Clamp(rs, -1.0, 1.0);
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
	// Halley steps from x on a residual whose derivative is the normal pdf (so its second
	// derivative over its first is -x), to the last bit
	const auto halley = [](double x, auto residual) {
		for (int iteration = 0; iteration < 8; ++iteration) {
			const double newton = residual(x) / (kInvSqrtTwoPi * std::exp(-0.5 * x * x));
			const double step = newton / (1.0 + 0.5 * x * newton);
			x -= step;
			if (std::fabs(step) <= 1e-17 * std::fabs(x)) {
				break;
			}
		}
		return x;
	};
	if (q > 0.25 && q < 0.75) {
		// Central: solve erf(x/sqrt 2)/2 = q - 1/2, exact here (Sterbenz), so x keeps
		// its relative precision however close q is to 1/2. The cubic start is the
		// series of the inverse, then Halley steps converge in two or three.
		const double d = q - 0.5;
		const double s = 2.506628274631000502 * d; // sqrt(2 pi) d
		return halley(s + s * s * s / 6.0, [d](double x) { return 0.5 * std::erf(x * kSqrtHalf) - d; });
	}
	// a tail: solve in the lower one, where p keeps its relative precision; 1 - q is
	// exact for q >= 0.5 (Sterbenz)
	const bool upper = q > 0.5;
	const double p = upper ? 1.0 - q : q;
	// Abramowitz and Stegun 26.2.23 (Hastings' rational approximation) to start, error
	// below 4.5e-4
	const double t = std::sqrt(-2.0 * std::log(p));
	double x = -(t - (2.515517 + 0.802853 * t + 0.010328 * t * t) /
	                     (1.0 + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t));
	if (p >= 1e-290) {
		x = halley(x, [p](double v) { return NormalCdf(v) - p; });
	} else {
		// Far enough out that the pdf and the cdf reach subnormals, where neither is
		// precise: Newton on log cdf(x) = log p instead, with log cdf from the
		// asymptotic series of the Mills ratio, (x < -37: the terms kept leave 1e-17),
		// log cdf(x) = log pdf(x) - log(-x) + log(1 - 1/x^2 + 3/x^4 - ...)
		const double log_p = std::log(p);
		for (int iteration = 0; iteration < 20; ++iteration) {
			const double r = 1.0 / (x * x);
			const double series =
			    1.0 - r * (1.0 - 3.0 * r * (1.0 - 5.0 * r * (1.0 - 7.0 * r * (1.0 - 9.0 * r * (1.0 - 11.0 * r)))));
			const double log_pdf = -0.5 * x * x - 0.91893853320467274178; // log(1/sqrt(2 pi))
			const double log_cdf = log_pdf - std::log(-x) + std::log(series);
			// d/dx log cdf = pdf/cdf = -x / series to the same order
			const double step = (log_cdf - log_p) / (-x / series);
			x -= step;
			if (std::fabs(step) <= 1e-17 * std::fabs(x)) {
				break;
			}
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
	if (q > 0.25 && q < 0.75) {
		// Central: P(0 < T < t) = I_{t^2/(df + t^2)}(1/2, df/2) / 2 = |q - 1/2|, both sides
		// exact (Sterbenz), so t keeps its relative precision near q = 1/2 where the
		// survival function, near 1/2 itself, could not. The root is at most 1 for
		// df >= 1, and about (sqrt(df)/2) (1 - 2|q - 1/2|)^(-1/df) below. Below df = 0.01
		// the tail falls so slowly (as t^-df) that rounding in the incomplete beta's
		// reflection costs about eps/(df |q - 1/2|) of t's relative precision.
		const double d = std::fabs(q - 0.5);
		const auto g = [&](double t) {
			// t^2/(df + t^2) and its complement, from whichever of t^2/df and df/t^2 is
			// below 1. Once df/t^2 underflows, the root is so far out that the tail is far
			// from 1/2, and 1/2 - P(T > t) loses nothing (P(T > t) keeps its leading term)
			const double w = (t / df) * t;
			const double r = (df / t) / t;
			if (w > 1.0 && r < 1e-300) {
				return (0.5 - StudentTSurvival(t, df)) - d;
			}
			const double above = w <= 1.0 ? w / (1.0 + w) : 1.0 / (1.0 + r);
			const double below = w <= 1.0 ? 1.0 / (1.0 + w) : r / (1.0 + r);
			return 0.5 * RegularizedIncompleteBetaC(0.5, 0.5 * df, above, below) - d;
		};
		double hi = 1.0;
		double g_hi = g(hi);
		while (g_hi < 0.0 && std::isfinite(hi)) {
			hi *= 2.0;
			g_hi = g(hi);
		}
		if (std::isnan(g_hi)) { // df/2 rounds to 0 (df subnormal): no distribution
			return std::numeric_limits<double>::quiet_NaN();
		}
		if (std::isinf(hi)) { // the quantile is past the largest double (df below ~0.00097)
			return upper ? kInf : -kInf;
		}
		const double t = Brent(g, 0.0, hi);
		return upper ? t : -t;
	}
	const double p = upper ? 1.0 - q : q; // the tail probability, exact as above
	// t >= 0 with P(T > t) = p, on the log scale so tiny tails stay well conditioned
	const double log_p = std::log(p);
	const auto f = [&](double t) {
		return std::log(StudentTSurvival(t, df)) - log_p;
	};
	// bracket the root: the survival function falls below p for some finite t for any
	// df > 0 and p > 0 (it decays like t^-df); when that t is past the largest double,
	// hi overflows and the quantile is infinite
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
