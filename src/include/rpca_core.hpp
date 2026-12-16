#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "TreeIndex.hpp"

// Robust Aitchison PCA (RPCA) and phylogenetic RPCA, DuckDB-free.
//
// Ported from gemelli 0.0.13 (BSD-3-Clause, Copyright (c) 2019, Cameron
// Martino; see THIRD_PARTY_LICENSES.md): gemelli.preprocessing.matrix_rclr and
// fast_unifrac, gemelli.optspace.OptSpace, gemelli.matrix_completion.MatrixCompletion
// and gemelli.rpca.optspace_helper. Martino et al. 2019, mSystems 4:e00016-19;
// Martino et al. 2022, mSystems 7:e00050-22 (phylogenetic RPCA).
//
// Where this port differs from gemelli, on purpose:
//  - Everything is sparse: only a table's nonzero cells are held, where gemelli
//    holds dense (samples x features) matrices.
//  - OptSpace's initial truncated SVD is computed by block subspace iteration
//    from a fixed start, converged to rounding (gemelli uses ARPACK from a random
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
//    positive), and the sample weights are rotated to their principal axes, so
//    results do not depend on the linear-algebra library.
namespace miint::rpca {

// A sparse matrix by rows: row r's entries are [row_start[r], row_start[r + 1])
// of `col` and `val`, columns ascending within a row.
struct SparseRows {
	uint32_t n = 0; // rows
	uint32_t m = 0; // columns
	std::vector<size_t> row_start = {0};
	std::vector<uint32_t> col;
	std::vector<double> val;

	size_t nnz() const {
		return val.size();
	}
};

// The robust centered log-ratio of a matrix of non-negative values, one row per
// sample: log of each row's closure, minus the mean of the row's logs. A zero is
// absent in the result (OptSpace's missing value). With `weights` (m values, one
// per column), each row's closure is multiplied by them and closed again before
// the log, as phylogenetic RPCA weights by branch length. A row with no positive
// value stays empty. Throws std::invalid_argument on a negative or non-finite
// value or weight.
SparseRows Rclr(const SparseRows &values, const double *weights = nullptr);

// OptSpace matrix completion of a sparse matrix whose absent entries, and exact
// zeros (as in gemelli), are missing. Returns the rank-k factors with
// obs ~ U S V^T, the columns ordered by S's diagonal, largest first.
struct OptSpaceFit {
	uint32_t n = 0;
	uint32_t m = 0;
	uint32_t k = 0;
	std::vector<double> U; // n x k row-major
	std::vector<double> S; // k x k row-major
	std::vector<double> V; // m x k row-major
};
// Throws std::invalid_argument unless 2 <= k <= min(n, m) - 1 and
// max_iterations >= 1, or when the matrix has a non-finite value or no observed
// value.
OptSpaceFit OptSpace(const SparseRows &obs, uint32_t k, uint32_t max_iterations = 5, double tol = 1e-5);

// An RPCA biplot: the SVD of the completed matrix, doubly centered, and the
// sample weights gemelli's distances come from.
struct Ordination {
	uint32_t n = 0;
	uint32_t m = 0;
	uint32_t k = 0;
	std::vector<double> samples;              // n x k row-major, orthonormal columns
	std::vector<double> features;             // m x k row-major, orthonormal columns
	std::vector<double> eigenvalues;          // k singular values, largest first
	std::vector<double> proportion_explained; // k
	// n x k: OptSpace's U rotated to its principal axes (orthogonal columns, by
	// decreasing norm). RPCA's distances are the Euclidean distances between rows.
	std::vector<double> sample_weights;
};
// RPCA of a matrix Rclr returned. Throws as OptSpace does.
Ordination Rpca(const SparseRows &rclr, uint32_t k, uint32_t max_iterations = 5);

// The Euclidean distance between rows i and j of a (n x k) row-major matrix.
double RowDistance(const std::vector<double> &points, uint32_t k, uint32_t i, uint32_t j);

// The features phylogenetic RPCA builds from a tree: every node above a used tip,
// after the tree is sheared to those tips and single-child nodes are collapsed
// into their child (whose branch length absorbs theirs), keeping the nodes whose
// branch length and total count are positive. A node's count in a sample is the
// sum of the counts of the used tips below it.
struct NodeFeatures {
	std::vector<uint32_t> node;        // the node, as a TreeIndex node, ascending
	std::vector<double> branch_length; // its collapsed branch length
	std::vector<int64_t> column;       // the input column it is, for a tip; -1 for an internal node
	SparseRows counts;                 // samples x features
};
// `branch_length` holds each node's length as the tree table does: NaN counts as
// 0, and the root's own length counts too, when the root is collapsed into its
// child. `tip_of_column[j]` is the node column j of `counts` is counted at; it
// must be a tip, and no two columns may share one. Throws std::invalid_argument
// when a node is not a tip, a tip is used twice, a count is negative or
// non-finite, a used branch length is negative, or no node is left.
NodeFeatures BuildNodeFeatures(const TreeIndex &tree, const std::vector<double> &branch_length,
                               const std::vector<uint32_t> &tip_of_column, const SparseRows &counts);

} // namespace miint::rpca
