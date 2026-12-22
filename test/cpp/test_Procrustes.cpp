#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "procrustes_core.hpp"

using Catch::Approx;
using miint::procrustes::AnchorLeverage;
using miint::procrustes::AnchorSpan;
using miint::procrustes::ApplyToOther;
using miint::procrustes::ApplyToReference;
using miint::procrustes::Disparity;
using miint::procrustes::FitProcrustes;
using miint::procrustes::FullDisparity;
using miint::procrustes::MonteCarloPValue;
using miint::procrustes::ProcrustesFit;

namespace {

// Row-major (n x 2) similarity image: out[i] = scale * (in[i] @ M) + t, where M
// is a 2x2 row-major matrix. A negative-determinant M encodes a reflection.
std::vector<double> image2d(const std::vector<double> &in, uint32_t n, const double M[4], double scale,
                            const double t[2]) {
	std::vector<double> out(static_cast<size_t>(n) * 2);
	for (uint32_t i = 0; i < n; ++i) {
		const double x = in[i * 2 + 0];
		const double y = in[i * 2 + 1];
		out[i * 2 + 0] = scale * (x * M[0] + y * M[2]) + t[0];
		out[i * 2 + 1] = scale * (x * M[1] + y * M[3]) + t[1];
	}
	return out;
}

// Row-major (n x d) similarity image for arbitrary d: out[i] = scale * (in[i] @ M)
// + t, where M is a d x d row-major matrix (a d-dimensional generalization of
// image2d, used to exercise the RowMajor Map round-trip at d >= 3).
std::vector<double> imageNd(const std::vector<double> &in, uint32_t n, uint32_t d, const double *M, double scale,
                            const double *t) {
	std::vector<double> out(static_cast<size_t>(n) * d);
	for (uint32_t i = 0; i < n; ++i) {
		for (uint32_t j = 0; j < d; ++j) {
			double acc = 0.0;
			for (uint32_t k = 0; k < d; ++k) {
				acc += in[i * d + k] * M[k * d + j];
			}
			out[i * d + j] = scale * acc + t[j];
		}
	}
	return out;
}

// 5 distinct, non-collinear points spanning 2-D (norm > 0 after centering).
const std::vector<double> kRef5 = {0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.5, 2.0};

// The d + 1 vertices of a regular simplex, row-major (d + 1 x d): the d unit vectors, and
// a * (1, ..., 1), where d a^2 - 2a - 1 = 0 puts it sqrt(2) from each of them, their
// distance from one another.
std::vector<double> regular_simplex(uint32_t d) {
	std::vector<double> out(static_cast<size_t>(d + 1) * d, 0.0);
	for (uint32_t k = 0; k < d; ++k) {
		out[k * d + k] = 1.0;
		out[d * d + k] = (1.0 - std::sqrt(d + 1.0)) / d;
	}
	return out;
}

} // namespace

TEST_CASE("procrustes recovers a pure similarity image (M^2 ~ 0)", "[procrustes]") {
	const double c = std::cos(0.6), s = std::sin(0.6);
	const double rot[4] = {c, -s, s, c}; // proper rotation, det = +1
	const double t[2] = {7.0, -3.0};
	auto other = image2d(kRef5, 5, rot, 2.5, t);

	auto fit = FitProcrustes(kRef5.data(), other.data(), 5, 2);
	std::vector<double> ref_std(10), other_fit(10);
	ApplyToReference(fit, kRef5.data(), 5, ref_std.data());
	ApplyToOther(fit, other.data(), 5, other_fit.data());

	// A similarity image standardizes to the same shape, so the optimal fit is exact.
	REQUIRE(Disparity(ref_std.data(), other_fit.data(), 5, 2) == Approx(0.0).margin(1e-12));
	for (int i = 0; i < 10; ++i) {
		REQUIRE(other_fit[i] == Approx(ref_std[i]).margin(1e-9));
	}
}

TEST_CASE("procrustes recovers an image that includes a reflection", "[procrustes]") {
	const double c = std::cos(0.9), s = std::sin(0.9);
	const double refl[4] = {c, s, s, -c}; // det = -1 (rotation + reflection)
	const double t[2] = {-4.0, 11.0};
	auto other = image2d(kRef5, 5, refl, 1.8, t);

	auto fit = FitProcrustes(kRef5.data(), other.data(), 5, 2);
	std::vector<double> ref_std(10), other_fit(10);
	ApplyToReference(fit, kRef5.data(), 5, ref_std.data());
	ApplyToOther(fit, other.data(), 5, other_fit.data());
	// Procrustes admits reflections, so a reflected image is still recovered exactly.
	REQUIRE(Disparity(ref_std.data(), other_fit.data(), 5, 2) == Approx(0.0).margin(1e-12));
}

TEST_CASE("procrustes recovers a similarity image in 3-D (M^2 ~ 0)", "[procrustes]") {
	// The 2-D cases exercise the RowMajor Map with d == 2; this one guards the
	// column-major/row-major round-trip and the d x d SVD at d == 3.
	// 5 non-coplanar points spanning 3-D.
	const std::vector<double> ref3 = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0};
	// Proper rotation M = Rz(a) * Rx(b) (product of two rotations -> det = +1),
	// written out row-major.
	const double ca = std::cos(0.5), sa = std::sin(0.5), cb = std::cos(0.4), sb = std::sin(0.4);
	const double M[9] = {ca, -sa * cb, sa * sb, sa, ca * cb, -ca * sb, 0.0, sb, cb};
	const double t[3] = {5.0, -2.0, 3.0};
	auto other = imageNd(ref3, 5, 3, M, 2.0, t);

	auto fit = FitProcrustes(ref3.data(), other.data(), 5, 3);
	REQUIRE(fit.d == 3u);
	std::vector<double> ref_std(15), other_fit(15);
	ApplyToReference(fit, ref3.data(), 5, ref_std.data());
	ApplyToOther(fit, other.data(), 5, other_fit.data());
	REQUIRE(Disparity(ref_std.data(), other_fit.data(), 5, 3) == Approx(0.0).margin(1e-12));
	for (int i = 0; i < 15; ++i) {
		REQUIRE(other_fit[i] == Approx(ref_std[i]).margin(1e-9));
	}
}

TEST_CASE("procrustes fits at the n == d + 1 solvability boundary", "[procrustes]") {
	// Exactly d + 1 = 3 non-collinear points is the minimum that determines a
	// 2-D transform after centering; it must succeed (one fewer throws — see the
	// rejection test).
	const std::vector<double> ref3 = {0.0, 0.0, 1.0, 0.0, 0.0, 1.0};
	const double rot[4] = {std::cos(0.4), -std::sin(0.4), std::sin(0.4), std::cos(0.4)};
	const double t[2] = {2.0, -1.0};
	auto other = imageNd(ref3, 3, 2, rot, 1.5, t);

	auto fit = FitProcrustes(ref3.data(), other.data(), 3, 2);
	std::vector<double> ref_std(6), other_fit(6);
	ApplyToReference(fit, ref3.data(), 3, ref_std.data());
	ApplyToOther(fit, other.data(), 3, other_fit.data());
	REQUIRE(Disparity(ref_std.data(), other_fit.data(), 3, 2) == Approx(0.0).margin(1e-12));
}

TEST_CASE("procrustes rotation matrix R is orthogonal", "[procrustes]") {
	const double rot[4] = {std::cos(0.3), -std::sin(0.3), std::sin(0.3), std::cos(0.3)};
	const double t[2] = {1.0, 2.0};
	auto other = image2d(kRef5, 5, rot, 1.0, t);
	auto fit = FitProcrustes(kRef5.data(), other.data(), 5, 2);

	REQUIRE(fit.d == 2u);
	REQUIRE(fit.R.size() == 4u);
	// R^T R == I.
	for (uint32_t i = 0; i < 2; ++i) {
		for (uint32_t j = 0; j < 2; ++j) {
			double dot = 0.0;
			for (uint32_t k = 0; k < 2; ++k) {
				dot += fit.R[k * 2 + i] * fit.R[k * 2 + j];
			}
			REQUIRE(dot == Approx(i == j ? 1.0 : 0.0).margin(1e-12));
		}
	}
}

TEST_CASE("procrustes disparity is in [0, 1] for unrelated clouds", "[procrustes]") {
	// Why the bound is [0, 1] (not [0, 2]): after standardization ref_std has unit
	// Frobenius norm and other_fit = (other_std @ R^T) * s with R orthogonal, so
	// ||other_fit||^2 = s^2. The cross term is <ref_std, other_std @ R^T> = tr(Sigma)
	// = s (the SVD trace identity for R = U V^T), hence
	//   M^2 = ||ref_std||^2 - 2s*s + s^2 = 1 - 2s^2 + s^2 = 1 - s^2.
	// s = sum of singular values of the unit-norm cross product is <= 1 by
	// Cauchy-Schwarz, so M^2 = 1 - s^2 lies in [0, 1]. This matches SciPy's
	// `procrustes` disparity exactly for the full-overlap case.
	// `other` is a genuinely different cloud, not an image of `ref`.
	const std::vector<double> other = {0.2, 1.7, 2.0, 0.1, -1.0, 0.5, 0.3, 0.3, 1.4, -0.8};
	auto fit = FitProcrustes(kRef5.data(), other.data(), 5, 2);
	std::vector<double> ref_std(10), other_fit(10);
	ApplyToReference(fit, kRef5.data(), 5, ref_std.data());
	ApplyToOther(fit, other.data(), 5, other_fit.data());
	const double m2 = Disparity(ref_std.data(), other_fit.data(), 5, 2);
	REQUIRE(m2 >= -1e-12);
	REQUIRE(m2 <= 1.0 + 1e-9);
}

TEST_CASE("procrustes partial: fit on anchors, apply to all (extras land correctly)", "[procrustes]") {
	// ref-space truth for 5 anchors + 3 extra points.
	std::vector<double> ref_all = {0.0, 0.0, 1.0,  0.0, 0.0, 1.0, 1.0, 1.0, 0.5, 2.0, // anchors
	                               2.0, 0.5, -1.0, 1.5, 0.7, -0.9};                   // extras
	const double c = std::cos(0.7), s = std::sin(0.7);
	const double rot[4] = {c, -s, s, c};
	const double t[2] = {3.0, -6.0};
	auto other_all = image2d(ref_all, 8, rot, 4.0, t); // whole cloud transformed identically

	// Reference ordination knows only the 5 anchors; other knows all 8.
	auto fit = FitProcrustes(ref_all.data(), other_all.data(), 5, 2); // fit on anchors
	std::vector<double> ref_std(10), other_fit(16);
	ApplyToReference(fit, ref_all.data(), 5, ref_std.data());
	ApplyToOther(fit, other_all.data(), 8, other_fit.data());

	// Anchors align exactly.
	REQUIRE(Disparity(ref_std.data(), other_fit.data(), 5, 2) == Approx(0.0).margin(1e-12));

	// The extras (rows 5..7 of `other`) must land at the anchor-standardized
	// ref-space positions — this is the crux of the partial technique.
	for (uint32_t r = 5; r < 8; ++r) {
		for (uint32_t j = 0; j < 2; ++j) {
			const double expected = (ref_all[r * 2 + j] - fit.ref_translate[j]) / fit.ref_norm;
			REQUIRE(other_fit[r * 2 + j] == Approx(expected).margin(1e-9));
		}
	}
}

TEST_CASE("procrustes rejects too-few paired points and degenerate input", "[procrustes]") {
	// Need >= d + 1 = 3 paired points for a 2-D transform.
	const std::vector<double> two_pts = {0.0, 0.0, 1.0, 1.0};
	REQUIRE_THROWS_AS(FitProcrustes(two_pts.data(), two_pts.data(), 2, 2), std::invalid_argument);

	// Three identical points -> zero norm after centering (< 2 unique points).
	const std::vector<double> same = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
	REQUIRE_THROWS_AS(FitProcrustes(same.data(), same.data(), 3, 2), std::invalid_argument);

	// Non-finite inputs are rejected up front (SciPy asarray_chkfinite parity);
	// otherwise NaN/Inf silently poisons the SVD and yields a garbage transform.
	std::vector<double> with_nan = kRef5;
	with_nan[4] = std::numeric_limits<double>::quiet_NaN();
	REQUIRE_THROWS_AS(FitProcrustes(kRef5.data(), with_nan.data(), 5, 2), std::invalid_argument);
	std::vector<double> with_inf = kRef5;
	with_inf[7] = std::numeric_limits<double>::infinity();
	REQUIRE_THROWS_AS(FitProcrustes(with_inf.data(), kRef5.data(), 5, 2), std::invalid_argument);
}

TEST_CASE("procrustes FullDisparity equals the fit/apply/score pipeline", "[procrustes]") {
	// FullDisparity is the one-call form of fit-on-all + apply + Disparity; it must
	// reproduce that pipeline exactly (it's what the Monte Carlo test recomputes
	// per permutation) and stay within SciPy's [0, 1] disparity bound.
	const std::vector<double> other = {0.2, 1.7, 2.0, 0.1, -1.0, 0.5, 0.3, 0.3, 1.4, -0.8};
	auto fit = FitProcrustes(kRef5.data(), other.data(), 5, 2);
	std::vector<double> ref_std(10), other_fit(10);
	ApplyToReference(fit, kRef5.data(), 5, ref_std.data());
	ApplyToOther(fit, other.data(), 5, other_fit.data());
	const double manual = Disparity(ref_std.data(), other_fit.data(), 5, 2);

	const double full = FullDisparity(kRef5.data(), other.data(), 5, 2);
	REQUIRE(full == Approx(manual).margin(1e-12));
	REQUIRE(full >= -1e-12);
	REQUIRE(full <= 1.0 + 1e-9);
}

TEST_CASE("procrustes Monte Carlo p-value: determinism, range, and disable path", "[procrustes]") {
	const double c = std::cos(0.6), s = std::sin(0.6);
	const double rot[4] = {c, -s, s, c};
	const double t[2] = {7.0, -3.0};
	auto image = image2d(kRef5, 5, rot, 2.5, t); // a pure similarity image of kRef5

	const uint32_t perms = 49;
	const double true_m2 = FullDisparity(kRef5.data(), image.data(), 5, 2); // ~ 0

	// Deterministic given the seed (q2 is unseeded; we are not).
	const double p1 = MonteCarloPValue(kRef5.data(), image.data(), 5, 2, true_m2, perms, 123);
	const double p2 = MonteCarloPValue(kRef5.data(), image.data(), 5, 2, true_m2, perms, 123);
	REQUIRE(p1 == p2);

	// Range is [1/(perms + 1), 1]: the observed value always counts as one. A perfect fit
	// need not sit at the lower end, because a draw that repeats the observed pairing, or
	// kRef5's mirror image of it, ties and is counted.
	REQUIRE(p1 >= 1.0 / (perms + 1));
	REQUIRE(p1 <= 1.0);

	// permutations == 0 -> NaN (mirrors q2's disable path).
	REQUIRE(std::isnan(MonteCarloPValue(kRef5.data(), image.data(), 5, 2, true_m2, 0, 1)));
}

TEST_CASE("procrustes Monte Carlo p-value is 1 when every permutation ties", "[procrustes]") {
	// WHY: ties count. Relabelling a regular simplex's vertices rotates or reflects it, which
	// the fit removes, so against a simplex every row permutation of any `other` has the
	// observed M^2 and p = (N + 1)/(N + 1) = 1 for every seed. Rounding can put some of those
	// equal values above the observed one.
	const uint32_t perms = 199;
	for (uint32_t d : {1u, 2u, 3u, 10u}) {
		const uint32_t n = d + 1;
		const std::vector<double> simplex = regular_simplex(d);
		std::vector<double> other;
		for (uint32_t i = 0; i < n * d; ++i) {
			other.push_back(std::sin(1.0 + i));
		}
		const double true_m2 = FullDisparity(simplex.data(), other.data(), n, d);
		for (uint64_t seed : {1u, 2u, 3u}) {
			CAPTURE(d, seed);
			REQUIRE(MonteCarloPValue(simplex.data(), other.data(), n, d, true_m2, perms, seed) == 1.0);
		}
	}
}

TEST_CASE("procrustes Monte Carlo p-value counts smaller and equal M^2 together", "[procrustes]") {
	// WHY: on one axis M^2 = 1 - r^2. The observed order has |r| = 11/14; of the six, two fit
	// better (14/14 and 13/14) and only the observed one ties, so p estimates 3/6. Counting
	// only smaller values would give 1/3, only ties 1/6. The bound is five standard errors,
	// which a standard library's draw sequence exceeds with probability about 6e-7.
	const std::vector<double> ref = {0.0, 1.0, 3.0};
	const std::vector<double> other = {1.0, 0.0, 3.0};
	const uint32_t perms = 9999;
	const double true_m2 = FullDisparity(ref.data(), other.data(), 3, 1);
	const double p = MonteCarloPValue(ref.data(), other.data(), 3, 1, true_m2, perms, 42);
	const double expected = 0.5;
	REQUIRE(std::abs(p - expected) < 5.0 * std::sqrt(expected * (1.0 - expected) / perms));
}

TEST_CASE("procrustes Monte Carlo p-value counts the ties a symmetric cloud produces", "[procrustes]") {
	// WHY: 8 of the 24 orderings of a square's corners are symmetries of the square, so with
	// the square as both clouds 8 permutations tie the observed M^2 = 0 and none is below it.
	// Counting ties, p estimates 8/24 = 1/3; counting only smaller values it would sit near 0
	// and call the fit significant. Same bound as above.
	const std::vector<double> square = {0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0};
	const uint32_t perms = 9999;
	const double true_m2 = FullDisparity(square.data(), square.data(), 4, 2);
	const double p = MonteCarloPValue(square.data(), square.data(), 4, 2, true_m2, perms, 42);
	const double expected = 1.0 / 3.0;
	REQUIRE(std::abs(p - expected) < 5.0 * std::sqrt(expected * (1.0 - expected) / perms));
}

TEST_CASE("procrustes Monte Carlo p-value: the tie tolerance is small", "[procrustes]") {
	// WHY: a wide tolerance would inflate p. Against an equilateral triangle every permutation
	// has the same M^2 (see above), so all tie it, and none ties a value 1e-13 smaller.
	const std::vector<double> triangle = regular_simplex(2);
	const std::vector<double> other = {0.2, 1.7, 2.0, 0.1, -1.0, 0.5};
	const uint32_t perms = 99;
	const double m2 = FullDisparity(triangle.data(), other.data(), 3, 2);
	REQUIRE(m2 > 0.01); // a tie away from the perfect fit
	REQUIRE(MonteCarloPValue(triangle.data(), other.data(), 3, 2, m2, perms, 42) == 1.0);
	REQUIRE(MonteCarloPValue(triangle.data(), other.data(), 3, 2, m2 - 1e-13, perms, 42) == 1.0 / (perms + 1));

	// The same over many rows, where rounding accumulates but a tolerance growing as n * d
	// would be too wide. One axis, so M^2 = 1 - r^2; the reference sets one sample apart and
	// `other` is half one value, half another. Whichever value the lone sample is paired
	// with, r only changes sign, so every permutation ties.
	const uint32_t n = 1000;
	std::vector<double> lone(n, 0.1), halves(n, 0.3);
	lone[0] = 0.7;
	for (uint32_t i = 0; i < n; i += 2) {
		halves[i] = 0.7;
	}
	const double m2_many = FullDisparity(lone.data(), halves.data(), n, 1);
	REQUIRE(m2_many == Approx(1.0 - 1.0 / (n - 1)).epsilon(1e-12));
	REQUIRE(MonteCarloPValue(lone.data(), halves.data(), n, 1, m2_many, perms, 1) == 1.0);
	REQUIRE(MonteCarloPValue(lone.data(), halves.data(), n, 1, m2_many - 1e-12, perms, 1) == 1.0 / (perms + 1));
}

TEST_CASE("procrustes Monte Carlo p-value: a perfect fit without ties sits at the floor", "[procrustes]") {
	// WHY: nothing is below a perfect fit, so p is (0 + 1)/(N + 1) unless a draw ties it. The
	// points (i, i^2) lie on a parabola, whose only symmetry is x -> -x, and that does not map
	// i = 0..11 onto itself: only the observed order ties, and one of 99 draws repeats it with
	// probability 99/12! = 2e-7.
	const uint32_t n = 12, perms = 99;
	std::vector<double> parabola;
	for (uint32_t i = 0; i < n; ++i) {
		parabola.push_back(i);
		parabola.push_back(i * i);
	}
	const double true_m2 = FullDisparity(parabola.data(), parabola.data(), n, 2);
	REQUIRE(MonteCarloPValue(parabola.data(), parabola.data(), n, 2, true_m2, perms, 42) == 1.0 / (perms + 1));
}

// ============================================================================
// AnchorLeverage: how well anchors determine the placement of other points
// ============================================================================
//
// A progressive batch is placed through its anchors, so each batch sample is in
// effect an affine combination of them, and the anchors' errors reach it through
// those weights. These tests pin what the leverage measures and when it must read
// +inf. Inputs are exact, so values are compared to 1e-12 relative.

TEST_CASE("anchor leverage is the operator norm of the affine weights", "[procrustes]") {
	// WHY: the anchors' errors reach every batch sample at once, so a bound on the
	// batch's error needs the operator norm of the weights over the whole batch, not a
	// per-sample or an entrywise norm. Anchors {-1, 1} and rows {3, -3}: the weights are
	// (-1, 2) and (2, -1), whose largest row norm is sqrt(5), Frobenius norm sqrt(10)
	// and operator norm 3. Only 3 is right.
	const std::vector<double> anchors = {-1.0, 1.0};
	const std::vector<double> rows = {3.0, -3.0};
	const AnchorSpan span = AnchorLeverage(anchors.data(), 2, rows.data(), 2, 1, 1e-12);
	REQUIRE(span.rank == 1);
	REQUIRE(span.leverage == Approx(3.0).epsilon(1e-12));
}

TEST_CASE("anchor leverage of a row at an anchor", "[procrustes]") {
	// WHY: a sample that sits on an anchor is placed exactly as that anchor is. With
	// d + 1 anchors its weights are unique, that anchor's indicator, so its leverage is 1.
	const std::vector<double> triangle = {0.0, 0.0, 2.0, 0.0, 0.0, 3.0};
	const std::vector<double> at_anchor = {2.0, 0.0};
	const AnchorSpan unique = AnchorLeverage(triangle.data(), 3, at_anchor.data(), 1, 2, 1e-12);
	REQUIRE(unique.rank == 2);
	REQUIRE(unique.leverage == Approx(1.0).epsilon(1e-12));

	// With more anchors the weights are not unique, and the leverage is the minimum-norm
	// weights' (the pseudo-inverse's), which spread over the anchors: for anchors
	// {-1, 0, 1} and a row at 1 it is sqrt(1/3 + 1/2), the square root of that anchor's
	// hat-matrix diagonal.
	const std::vector<double> line = {-1.0, 0.0, 1.0};
	const std::vector<double> at_end = {1.0};
	const AnchorSpan spread = AnchorLeverage(line.data(), 3, at_end.data(), 1, 1, 1e-12);
	REQUIRE(spread.rank == 1);
	REQUIRE(spread.leverage == Approx(std::sqrt(5.0 / 6.0)).epsilon(1e-12));
}

TEST_CASE("anchor leverage is unchanged by an affine map of all the points", "[procrustes]") {
	// WHY: a batch's own ordination has an arbitrary orientation, and the fit that
	// places it is itself an affine map, so a leverage that changed under one would
	// describe the ordination's frame rather than the batch. The map here shears,
	// reflects, scales and translates.
	const std::vector<double> rows = {2.0, 3.0, -1.0, 0.5, 0.3, -2.0};
	const double M[4] = {2.0, 0.5, 1.0, -3.0}; // det -6.5
	const double t[2] = {5.0, -7.0};
	const std::vector<double> anchors_mapped = image2d(kRef5, 5, M, 1.7, t);
	const std::vector<double> rows_mapped = image2d(rows, 3, M, 1.7, t);

	const AnchorSpan before = AnchorLeverage(kRef5.data(), 5, rows.data(), 3, 2, 1e-12);
	const AnchorSpan after = AnchorLeverage(anchors_mapped.data(), 5, rows_mapped.data(), 3, 2, 1e-12);
	REQUIRE(before.rank == 2);
	REQUIRE(after.rank == 2);
	REQUIRE(before.leverage > 1.0); // rows outside the anchors' hull, so not a value any map keeps
	REQUIRE(after.leverage == Approx(before.leverage).epsilon(1e-12));
}

TEST_CASE("anchor leverage of exactly lower-dimensional data is finite", "[procrustes]") {
	// WHY: anchors spanning fewer than d directions are no defect when the data lie in
	// the same directions. Such data are recovered exactly, so the rank drops but the
	// leverage stays finite. Collinear anchors (-1,0), (0,0), (1,0) and a row (2.5, 0):
	// the weights are 1/3 - 1.25, 1/3 and 1/3 + 1.25.
	const std::vector<double> anchors = {-1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
	const std::vector<double> row = {2.5, 0.0};
	const AnchorSpan span = AnchorLeverage(anchors.data(), 3, row.data(), 1, 2, 1e-9);
	REQUIRE(span.rank == 1);
	REQUIRE(span.leverage == Approx(std::sqrt(1.0 / 3.0 + 3.125)).epsilon(1e-12));
}

TEST_CASE("anchor leverage is infinite for a row off the anchors' span", "[procrustes]") {
	// WHY: no affine weights on the anchors reproduce a row off their span, so the
	// anchors do not determine where it is placed. That must read +inf, never a large
	// finite number that a threshold might pass.
	const double tol = 1e-6;
	const std::vector<double> anchors = {-1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
	const std::vector<double> off_line = {0.0, 1.0};
	const AnchorSpan off = AnchorLeverage(anchors.data(), 3, off_line.data(), 1, 2, tol);
	REQUIRE(off.rank == 1);
	REQUIRE(std::isinf(off.leverage));
	REQUIRE(off.leverage > 0.0);

	// One such row makes the whole batch's leverage +inf.
	const std::vector<double> mixed = {2.5, 0.0, 0.0, 1.0};
	REQUIRE(std::isinf(AnchorLeverage(anchors.data(), 3, mixed.data(), 2, 2, tol).leverage));

	// The threshold, from both sides: an out-of-span component of half the tolerance is
	// noise, and the row is placed by its in-span part; twice the tolerance is not.
	const std::vector<double> within = {2.5, 0.5 * tol};
	const AnchorSpan in = AnchorLeverage(anchors.data(), 3, within.data(), 1, 2, tol);
	REQUIRE(in.rank == 1);
	REQUIRE(in.leverage == Approx(std::sqrt(1.0 / 3.0 + 3.125)).epsilon(1e-12));
	const std::vector<double> beyond = {2.5, 2.0 * tol};
	REQUIRE(std::isinf(AnchorLeverage(anchors.data(), 3, beyond.data(), 1, 2, tol).leverage));
}

TEST_CASE("anchor leverage grows with the number of rows placed", "[procrustes]") {
	// WHY: the leverage is the operator norm over the whole batch, so a bigger batch
	// reads higher even when every row is placed well, and batches of different sizes
	// are not comparable (docs/diversity.md says so). Every weight row includes 1/a on
	// each anchor, so the leverage is at least sqrt(b/a), with equality for rows at the
	// anchors' centroid.
	const std::vector<double> triangle = {0.0, 0.0, 2.0, 0.0, 0.0, 3.0}; // centroid (2/3, 1)
	for (uint32_t b : {1u, 4u, 12u}) {
		std::vector<double> rows;
		for (uint32_t i = 0; i < b; ++i) {
			rows.push_back(2.0 / 3.0);
			rows.push_back(1.0);
		}
		const AnchorSpan span = AnchorLeverage(triangle.data(), 3, rows.data(), b, 2, 1e-12);
		REQUIRE(span.leverage == Approx(std::sqrt(b / 3.0)).epsilon(1e-12));
	}
}

TEST_CASE("anchor rank does not depend on the rows placed", "[procrustes]") {
	// WHY: the rank describes the anchors alone, so a caller with no rows to place still
	// gets the anchors' rank, not 0. With no rows there are no weights, and the leverage
	// is 0.
	const std::vector<double> triangle = {0.0, 0.0, 2.0, 0.0, 0.0, 3.0};
	const AnchorSpan none = AnchorLeverage(triangle.data(), 3, nullptr, 0, 2, 1e-12);
	REQUIRE(none.rank == 2);
	REQUIRE(none.leverage == 0.0);
}

TEST_CASE("anchor rank counts singular values above the tolerance", "[procrustes]") {
	// WHY: the rank decides whether a row off the anchors' span reads +inf, so its
	// threshold is pinned from both sides. Anchors (-1,0), (1,0), (0,h), (0,-h) have
	// centered singular values sqrt(2) and h*sqrt(2).
	const double tol = 1e-6;
	const auto anchors_with = [](double sigma2) {
		const double h = sigma2 / std::sqrt(2.0);
		return std::vector<double> {-1.0, 0.0, 1.0, 0.0, 0.0, h, 0.0, -h};
	};
	const std::vector<double> row = {0.5, 0.0};
	const std::vector<double> above = anchors_with(2.0 * tol);
	const std::vector<double> below = anchors_with(0.5 * tol);
	REQUIRE(AnchorLeverage(above.data(), 4, row.data(), 1, 2, tol).rank == 2);
	REQUIRE(AnchorLeverage(below.data(), 4, row.data(), 1, 2, tol).rank == 1);
}

TEST_CASE("anchor leverage of coincident anchors, and of non-finite input", "[procrustes]") {
	// WHY: the diagnostics are finite or +inf, never NaN, and bad input fails loud
	// instead of producing one. Coincident anchors have rank 0: a row at their common
	// point is placed by equal weights 1/a, leverage 1/sqrt(a), and a row anywhere else
	// by none.
	const std::vector<double> same = {1.0, 2.0, 1.0, 2.0, 1.0, 2.0};
	const std::vector<double> at = {1.0, 2.0};
	const AnchorSpan centroid = AnchorLeverage(same.data(), 3, at.data(), 1, 2, 1e-12);
	REQUIRE(centroid.rank == 0);
	REQUIRE(centroid.leverage == Approx(1.0 / std::sqrt(3.0)).epsilon(1e-12));
	const std::vector<double> away = {2.0, 2.0};
	const AnchorSpan elsewhere = AnchorLeverage(same.data(), 3, away.data(), 1, 2, 1e-12);
	REQUIRE(elsewhere.rank == 0);
	REQUIRE(std::isinf(elsewhere.leverage));

	const double nan = std::numeric_limits<double>::quiet_NaN();
	const double inf = std::numeric_limits<double>::infinity();
	const std::vector<double> nan_anchor = {-1.0, 0.0, nan, 0.0, 1.0, 0.0};
	REQUIRE_THROWS_AS(AnchorLeverage(nan_anchor.data(), 3, at.data(), 1, 2, 1e-12), std::invalid_argument);
	const std::vector<double> inf_row = {inf, 0.0};
	REQUIRE_THROWS_AS(AnchorLeverage(kRef5.data(), 5, inf_row.data(), 1, 2, 1e-12), std::invalid_argument);
}

TEST_CASE("anchor leverage rejects inputs it cannot measure", "[procrustes]") {
	// WHY: never NaN, and fail loud. No anchors or no axes leave nothing to place from,
	// and a negative or non-finite tolerance would count zero singular values toward the
	// rank and divide by them.
	const std::vector<double> row = {0.5, 0.5};
	REQUIRE_THROWS_AS(AnchorLeverage(nullptr, 0, row.data(), 1, 2, 1e-12), std::invalid_argument);
	REQUIRE_THROWS_AS(AnchorLeverage(kRef5.data(), 5, row.data(), 1, 0, 1e-12), std::invalid_argument);
	REQUIRE_THROWS_AS(AnchorLeverage(kRef5.data(), 5, row.data(), 1, 2, -1e-12), std::invalid_argument);
	REQUIRE_THROWS_AS(AnchorLeverage(kRef5.data(), 5, row.data(), 1, 2, std::numeric_limits<double>::quiet_NaN()),
	                  std::invalid_argument);
	REQUIRE_THROWS_AS(AnchorLeverage(kRef5.data(), 5, row.data(), 1, 2, std::numeric_limits<double>::infinity()),
	                  std::invalid_argument);
	// tol = 0 is the exact-arithmetic case, and allowed.
	REQUIRE(AnchorLeverage(kRef5.data(), 5, row.data(), 1, 2, 0.0).rank == 2);
}
