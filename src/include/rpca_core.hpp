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
// What follows gemelli step by step: rclr, OptSpace's cost, penalties, gradient,
// line search and least-squares S (gemelli.optspace), and the constants of all
// of them. What is written against gemelli instead, and how it differs (this is
// the one place the reasons are given; the function reference states the
// consequences):
//  - The table is held sparse: only its nonzero cells, where gemelli holds dense
//    (samples x features) matrices, so memory grows with the nonzero cells.
//  - OptSpace's initial truncated SVD (gemelli: ARPACK svds from a random start)
//    is block subspace iteration with Rayleigh-Ritz from a fixed start, run until
//    each of the k triplets' residual is below 1e-13 of the largest singular value,
//    or has stopped falling below 1e-9 of it (rounding's floor on a large table);
//    an error after 1000 steps. The non-finite and step-cap errors guard states
//    no tested input reaches, as ARPACK's no-convergence error does in gemelli. OptSpace's result does not depend on
//    the signs or rotation of the factors it starts from, so given a gap between the k-th and (k+1)-th singular values
//    it is gemelli's up to rounding, with no seed.
//  - The biplot's SVD is taken from the fit's rank-k factors (a QR of each and an
//    SVD of the k x k core) instead of a full SVD of the (samples x features)
//    matrix: the same k singular triplets.
//  - Phylogenetic RPCA drops nodes whose collapsed branch length is zero.
//    gemelli's fast_unifrac filters with `branch_lengths.sum(0) > 0`, which on a
//    vector of lengths is one boolean, true when any length is positive, so it
//    keeps every node, and a zero-length node becomes a feature with no observed
//    value. Dropping them changes the matrix's width, and with it OptSpace's
//    constants, so phylo_rpca differs from gemelli's on trees with zero-length
//    branches.
//  - Signs: each axis's sign is set so its largest-magnitude sample coordinate
//    (the first sample of a tie) is positive. The sample weights are OptSpace's U
//    times the right singular vectors of U (an orthogonal rotation, so their
//    distances are unchanged; U is not centered first), signs set the same way.
//    Barring ties in those, results do not depend on the linear-algebra library.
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
// value or weight, or a row whose sum overflows.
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
// Runs at most max_iterations gradient steps, fewer once the residual's RMS is
// below `tol`. Throws std::invalid_argument unless 2 <= k <= min(n, m) - 1 and
// max_iterations >= 1, when the matrix has a non-finite value or no observed
// value, when the initial SVD does not converge, or when the fit becomes
// non-finite.
OptSpaceFit OptSpace(const SparseRows &obs, uint32_t k, uint32_t max_iterations = 5, double tol = 1e-5);

// An RPCA biplot: the SVD of the completed matrix, doubly centered, and the
// sample weights its distances come from.
struct Ordination {
	uint32_t n = 0;
	uint32_t m = 0;
	uint32_t k = 0;
	std::vector<double> samples;              // n x k row-major, orthonormal columns
	std::vector<double> features;             // m x k row-major, orthonormal columns
	std::vector<double> singular_values;      // k, largest first
	std::vector<double> proportion_explained; // k
	// n x k: OptSpace's U, rotated (see the header comment): orthogonal columns,
	// by decreasing norm. RPCA's distances are the Euclidean distances between rows.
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
// non-finite, a used branch length is negative or infinite, or no node is left.
NodeFeatures BuildNodeFeatures(const TreeIndex &tree, const std::vector<double> &branch_length,
                               const std::vector<uint32_t> &tip_of_column, const SparseRows &counts);

} // namespace miint::rpca
