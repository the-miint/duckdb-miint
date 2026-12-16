#pragma once

#include <cstdint>
#include <vector>

// Robust Aitchison PCA (RPCA) and phylogenetic RPCA, DuckDB-free.
//
// Ported from gemelli 0.0.13 (BSD-3-Clause, Copyright (c) 2019, Cameron
// Martino; see THIRD_PARTY_LICENSES.md): gemelli.preprocessing.matrix_rclr and fast_unifrac,
// gemelli.optspace.OptSpace, gemelli.matrix_completion.MatrixCompletion and
// gemelli.rpca.optspace_helper. Martino et al. 2019, mSystems 4:e00016-19;
// Martino et al. 2022, mSystems 7:e00050-22 (phylogenetic RPCA).
//
// Where this port differs from gemelli, on purpose:
//  - OptSpace's initial truncated SVD is exact (gemelli uses ARPACK from a random
//    start). OptSpace's fit is invariant to the signs and rotation of the factors
//    it starts from, so the result is gemelli's up to rounding, and needs no seed.
//  - The final ordination's SVD uses the fit's rank-k factors instead of a full
//    SVD of the (samples x features) matrix: the same singular triplets, in
//    O((n + m) k^2) instead of O(n m min(n, m)).
//  - Phylogenetic RPCA drops nodes whose (collapsed) branch length is zero, as
//    gemelli's fast_unifrac means to: its filter `branch_lengths.sum(0) > 0` is
//    taken over a vector, so it keeps every node, and a zero-length node becomes
//    a feature with no observed value.
//  - Each axis's sign is fixed (the largest-magnitude sample coordinate is
//    positive), so results do not depend on the SVD library.
namespace miint::rpca {

// The robust centered log-ratio of a dense (n x m) row-major matrix of
// non-negative values, one row per sample: log of each row's closure, minus the
// mean of the row's finite logs. A zero is missing (NaN) in the result. With
// `weights` (m values, one per column), each row's closure is multiplied by them
// and closed again before the log, as phylogenetic RPCA weights by branch length.
// Throws std::invalid_argument on a negative or non-finite value or a row that
// sums to zero.
std::vector<double> Rclr(const double *values, uint32_t n, uint32_t m, const double *weights = nullptr);

// OptSpace matrix completion of a (n x m) row-major matrix in which NaN, and an
// exact zero, are missing. Returns the rank-k factors with obs ~ U S V^T, the
// columns ordered by S's diagonal, largest first.
struct OptSpaceFit {
	uint32_t n = 0;
	uint32_t m = 0;
	uint32_t k = 0;
	std::vector<double> U; // n x k row-major
	std::vector<double> S; // k x k row-major
	std::vector<double> V; // m x k row-major
};
// Throws std::invalid_argument unless 2 <= k <= min(n, m) - 1 and
// max_iterations >= 1, or when the matrix has an infinite value or no observed
// value.
OptSpaceFit OptSpace(const std::vector<double> &obs, uint32_t n, uint32_t m, uint32_t k, uint32_t max_iterations = 5,
                     double tol = 1e-5);

// An RPCA biplot: the SVD of the completed matrix, doubly centered, and the
// sample weights gemelli's distances come from.
struct Ordination {
	uint32_t n = 0;
	uint32_t m = 0;
	uint32_t k = 0;
	std::vector<double> samples;              // n x k row-major
	std::vector<double> features;             // m x k row-major
	std::vector<double> eigenvalues;          // k singular values, largest first
	std::vector<double> proportion_explained; // k
	std::vector<double> sample_weights;       // n x k: OptSpace's U
};
// RPCA of a matrix Rclr returned. Throws as OptSpace does.
Ordination Rpca(const std::vector<double> &rclr, uint32_t n, uint32_t m, uint32_t k, uint32_t max_iterations = 5);

// The Euclidean distances between the rows of a (n x k) row-major matrix, as a
// dense (n x n) row-major matrix. RPCA's distances are those of sample_weights.
std::vector<double> RowDistances(const std::vector<double> &points, uint32_t n, uint32_t k);

// The features phylogenetic RPCA builds from a tree: every node above a used tip,
// after the tree is sheared to those tips and single-child nodes are collapsed
// into their child (whose branch length absorbs theirs), keeping the nodes whose
// branch length and total count are positive. A node's count in a sample is the
// sum of the counts of the used tips below it.
struct NodeFeatures {
	std::vector<uint32_t> node;        // the node, as an index into the tree's arrays, ascending
	std::vector<double> branch_length; // its collapsed branch length
	std::vector<int64_t> column;       // the input column it is, for a tip; -1 for an internal node
	std::vector<double> counts;        // n x node.size() row-major
};
// `parent` and `branch_length` describe a rooted tree as TreeIndex::Build
// validates it (one root, no cycles; NO_PARENT, UINT32_MAX, above the root); a
// NaN length counts as 0, and the root's own length counts too, as it does when
// the root is collapsed into its child. `tip_of_column[j]` is the node column j
// of `counts` (n x m row-major) is counted at; it must be a tip, and no two
// columns may share one. Throws std::invalid_argument when a node is not a tip,
// a tip is used twice, a used branch length is negative, or no node is left.
NodeFeatures BuildNodeFeatures(const std::vector<uint32_t> &parent, const std::vector<double> &branch_length,
                               const std::vector<uint32_t> &tip_of_column, const double *counts, uint32_t n,
                               uint32_t m);

} // namespace miint::rpca
