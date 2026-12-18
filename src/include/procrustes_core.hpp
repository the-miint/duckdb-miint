#pragma once

#include <cstdint>
#include <vector>

// Procrustes analysis core — a similarity transform (translation, uniform
// scaling, orthogonal rotation/reflection) that optimally superimposes one
// point cloud onto another.
//
// Ported/adapted from SciPy (BSD-3-Clause):
//   scipy.spatial._procrustes.procrustes
//   scipy.linalg._procrustes.orthogonal_procrustes
//   Copyright (c) 2001-2002 Enthought, Inc.; 2003- SciPy Developers.
//
// The "deconstructed" split (fit the transform on a paired subset, then apply
// it to all rows) generalizes the standard full-overlap case and supports the
// partial / reference-anchored use (McDonald, q2-diversity#338).
// Full procrustes == the degenerate case where the paired subset is every row.
namespace miint::procrustes {

// Parameters of the fitted similarity transform. Enough to map either input
// into the shared standardized frame; SciPy's `procrustes` bakes fit+apply into
// one call, we keep them separable so a fit on anchors can be applied to a
// larger set.
struct ProcrustesFit {
	uint32_t d = 0;                      // dimensionality (columns)
	std::vector<double> ref_translate;   // d: column means of the centered reference block
	std::vector<double> other_translate; // d: column means of the centered other block
	double ref_norm = 0.0;               // Frobenius norm of the centered reference block
	double other_norm = 0.0;             // Frobenius norm of the centered other block
	std::vector<double> R;               // d*d row-major orthogonal matrix (U * V^T)
	double scale = 0.0;                  // s = sum of singular values of ref_std^T * other_std
};

// Fit the transform on paired points. `ref_paired` / `other_paired` are
// (n_paired x d) row-major. Throws std::invalid_argument when n_paired < d + 1
// (too few points to determine a d-dimensional transform after centering) or
// when either centered block has zero Frobenius norm (< 2 unique points —
// mirrors SciPy's "must contain >1 unique points").
ProcrustesFit FitProcrustes(const double *ref_paired, const double *other_paired, uint32_t n_paired, uint32_t d);

// Map reference rows into the standardized frame: (X - ref_translate) / ref_norm.
// `ref` and `out` are (n x d) row-major; `out` must not alias `ref`.
void ApplyToReference(const ProcrustesFit &fit, const double *ref, uint32_t n, double *out);

// Map other rows into the standardized frame:
//   ((X - other_translate) / other_norm) * R^T * scale
// `other` and `out` are (n x d) row-major; `out` must not alias `other`.
void ApplyToOther(const ProcrustesFit &fit, const double *other, uint32_t n, double *out);

// Disparity M^2 = sum of squared pointwise differences between the standardized
// reference and fitted other over `n` rows. Both are (n x d) row-major. For the
// full case this equals SciPy's `procrustes` disparity; for the partial case it
// is evaluated over the paired points the transform was fit on.
double Disparity(const double *ref_std, const double *other_fit, uint32_t n, uint32_t d);

// Convenience: the full-overlap disparity M^2 between two (n x d) row-major point
// clouds — fit the transform on all n points, apply, and score. Equals SciPy's
// `scipy.spatial.procrustes` disparity. Throws the same std::invalid_argument as
// FitProcrustes on degenerate/non-finite input.
double FullDisparity(const double *ref, const double *other, uint32_t n, uint32_t d);

// How well a set of anchor points determines the placement of other points from
// them. The leverage is ||H_B H_A^+||_op with H = [1, X] over the anchors (A) and the
// other points (B): the largest singular value of the minimum-norm affine weights W
// with W H_A = H_B, i.e. how far the anchors' errors can move the other points. It
// is over all the other points at once, so it grows with their number: every row of W
// includes 1/a on each anchor, so it is at least sqrt(b/a). In exact arithmetic with
// tol = 0 it is unchanged by any invertible affine map of all the points; tol is
// absolute, so a map that rescales the points can change the rank, and whether the
// leverage is finite.
struct AnchorSpan {
	uint32_t rank = 0;     // numerical rank of the centered anchors (singular values above tol)
	double leverage = 0.0; // ||H_B H_A^+||_op; +inf when a row leaves the anchors' affine span by more than tol
};

// `anchors` is (a x d) and `others` (b x d), row-major. The rank counts the centered
// anchors' singular values above `tol`. When the rank is below d and some other
// row's component outside the anchors' affine span has Euclidean norm above `tol`, no
// affine weights reproduce that row and the leverage is +inf. Never NaN; throws
// std::invalid_argument on non-finite input, on a == 0 or d == 0, and on a negative or
// non-finite tol.
AnchorSpan AnchorLeverage(const double *anchors, uint32_t a, const double *others, uint32_t b, uint32_t d, double tol);

// Monte Carlo PROTEST p-value for a full procrustes fit — the Procrustean
// randomization test of Jackson (1995), Écoscience 2(3), 297-303; see also
// Peres-Neto & Jackson (2001), Oecologia 129(2), 169-178. Permutes `other`'s rows
// `permutations` times, recomputes the full-overlap disparity each trial, counts
// trials that fit at least as well as the data, and returns
// (count + 1)/(permutations + 1) — the +1 avoids a zero p-value (scikit-bio
// convention). As vegan's protest, a trial counts when its Procrustes
// correlation t = sqrt(1 - M^2) is at least the data's less sqrt(DBL_EPSILON),
// an absolute tolerance on t, so ties count: a permutation that reproduces the
// data, or one of its symmetries, is as extreme as the data, and without them a
// few samples would give p-values below the 1/n! an exact test allows. The
// tolerance absorbs the last bits the trial's path and the fit's differ in.
// `ref`/`other` are the (n x d) row-major clouds the true fit used.
// A `seed` gives the same permutations on any platform: the shuffles draw from
// mt19937_64 through a portable bounded draw (procrustes_core.cpp), not
// std::uniform_int_distribution, whose mapping is implementation-defined. It gives
// the same p-value wherever the trials compare the same with the cutoff: a trial
// whose t is within rounding of it can fall on either side on another platform.
// `permutations == 0` returns NaN.
//
// NOTE: this is an independent implementation of the published test, not a port.
// Bit-for-bit agreement with q2-diversity's `procrustes_analysis` is impossible
// and is not attempted — that implementation leaves its RNG unseeded, and NumPy's
// PRNG differs from this std::mt19937_64 regardless. Agreement is statistical,
// within Monte Carlo error.
double MonteCarloPValue(const double *ref, const double *other, uint32_t n, uint32_t d, double true_m2,
                        uint32_t permutations, uint64_t seed);

} // namespace miint::procrustes
