#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "TreeIndex.hpp"
#include "rpca_core.hpp"
#include "rpca_oracle.hpp"

using miint::LengthPolicy;
using miint::TreeIndex;
using miint::rpca::BuildNodeFeatures;
using miint::rpca::NodeFeatures;
using miint::rpca::OptSpace;
using miint::rpca::OptSpaceFit;
using miint::rpca::Ordination;
using miint::rpca::Rclr;
using miint::rpca::RowDistance;
using miint::rpca::Rpca;
using miint::rpca::SparseRows;

namespace {

constexpr double NaN = std::numeric_limits<double>::quiet_NaN();
constexpr uint32_t NO_PARENT = TreeIndex::NO_PARENT;

// A dense n x m row-major matrix as SparseRows, NaN cells absent (zeros kept
// when `keep_zeros`).
SparseRows Sparse(const std::vector<double> &dense, uint32_t n, uint32_t m, bool keep_zeros = false) {
	REQUIRE(dense.size() == static_cast<size_t>(n) * m);
	SparseRows s;
	s.n = n;
	s.m = m;
	for (uint32_t r = 0; r < n; ++r) {
		for (uint32_t c = 0; c < m; ++c) {
			const double v = dense[static_cast<size_t>(r) * m + c];
			if (!std::isnan(v) && (keep_zeros || v != 0.0)) {
				s.col.push_back(c);
				s.val.push_back(v);
			}
		}
		s.row_start.push_back(s.val.size());
	}
	return s;
}

// SparseRows as a dense matrix, absent cells NaN.
std::vector<double> Dense(const SparseRows &s) {
	std::vector<double> out(static_cast<size_t>(s.n) * s.m, NaN);
	for (uint32_t r = 0; r < s.n; ++r) {
		for (size_t e = s.row_start[r]; e < s.row_start[r + 1]; ++e) {
			out[static_cast<size_t>(r) * s.m + s.col[e]] = s.val[e];
		}
	}
	return out;
}

// Every value within `tol` of the expected one, relative to the expected
// matrix's largest magnitude; NaN only where NaN is expected.
void RequireClose(const std::vector<double> &got, const std::vector<double> &want, double tol) {
	REQUIRE(got.size() == want.size());
	double scale = 0.0;
	for (double w : want) {
		if (!std::isnan(w)) {
			scale = std::max(scale, std::abs(w));
		}
	}
	for (size_t i = 0; i < want.size(); ++i) {
		INFO("index " << i << ": got " << got[i] << ", want " << want[i]);
		REQUIRE(std::isnan(got[i]) == std::isnan(want[i]));
		if (!std::isnan(want[i])) {
			REQUIRE(std::abs(got[i] - want[i]) <= tol * scale);
		}
	}
}

// The n x n distance matrix between the rows of a (n x k) matrix.
std::vector<double> Distances(const std::vector<double> &points, uint32_t n, uint32_t k) {
	std::vector<double> out(static_cast<size_t>(n) * n);
	for (uint32_t i = 0; i < n; ++i) {
		for (uint32_t j = 0; j < n; ++j) {
			out[static_cast<size_t>(i) * n + j] = RowDistance(points, k, i, j);
		}
	}
	return out;
}

// U S V^T of a fit, n x m row-major.
std::vector<double> Product(const OptSpaceFit &fit) {
	std::vector<double> out(static_cast<size_t>(fit.n) * fit.m, 0.0);
	for (uint32_t r = 0; r < fit.n; ++r) {
		for (uint32_t c = 0; c < fit.m; ++c) {
			double acc = 0.0;
			for (uint32_t a = 0; a < fit.k; ++a) {
				for (uint32_t b = 0; b < fit.k; ++b) {
					acc += fit.U[r * fit.k + a] * fit.S[a * fit.k + b] * fit.V[c * fit.k + b];
				}
			}
			out[static_cast<size_t>(r) * fit.m + c] = acc;
		}
	}
	return out;
}

const SparseRows &SmallRclr() {
	static const SparseRows s = Sparse(rpca_oracle::SMALL_RCLR, rpca_oracle::SMALL_N, rpca_oracle::SMALL_M);
	return s;
}

TreeIndex Index(const std::vector<uint32_t> &parent, const std::vector<double> &length) {
	return TreeIndex::Build(parent, length, nullptr, LengthPolicy::UnknownAllowed);
}

// The oracle tree, its lengths, and each table column's tip.
struct OracleTree {
	TreeIndex index;
	std::vector<double> length;
	std::vector<uint32_t> tip_of_column;
};

OracleTree LoadOracleTree() {
	std::vector<uint32_t> parent;
	for (int p : rpca_oracle::PHYLO_TREE_PARENT) {
		parent.push_back(p < 0 ? NO_PARENT : static_cast<uint32_t>(p));
	}
	OracleTree t {Index(parent, rpca_oracle::PHYLO_TREE_LENGTHS), rpca_oracle::PHYLO_TREE_LENGTHS, {}};
	for (const auto &f : rpca_oracle::PHYLO_TABLE_FEATURES) {
		const auto &names = rpca_oracle::PHYLO_TREE_NAMES;
		const auto it = std::find(names.begin(), names.end(), f);
		REQUIRE(it != names.end());
		t.tip_of_column.push_back(static_cast<uint32_t>(it - names.begin()));
	}
	return t;
}

// The counts table of phylo_small: PHYLO_COUNTS_BY_NODE's tip columns.
SparseRows OracleTipCounts() {
	const uint32_t n = rpca_oracle::PHYLO_N;
	const uint32_t p = rpca_oracle::PHYLO_NODES;
	const auto &features = rpca_oracle::PHYLO_TABLE_FEATURES;
	const auto &nodes = rpca_oracle::PHYLO_NODE_NAMES;
	const auto m = static_cast<uint32_t>(features.size());
	std::vector<double> counts(static_cast<size_t>(n) * m, 0.0);
	for (uint32_t j = 0; j < m; ++j) {
		const auto it = std::find(nodes.begin(), nodes.end(), features[j]);
		REQUIRE(it != nodes.end()); // every tip of the oracle has a positive length
		const size_t col = it - nodes.begin();
		for (uint32_t r = 0; r < n; ++r) {
			counts[r * m + j] = rpca_oracle::PHYLO_COUNTS_BY_NODE[r * p + col];
		}
	}
	return Sparse(counts, n, m);
}

// A node's position among the features of a NodeFeatures, by its oracle tree name.
std::map<std::string, size_t> FeatureByName(const NodeFeatures &nf) {
	std::map<std::string, size_t> out;
	for (size_t i = 0; i < nf.node.size(); ++i) {
		out[rpca_oracle::PHYLO_TREE_NAMES[nf.node[i]]] = i;
	}
	return out;
}

// A deterministic sparse (n x m) rclr-like matrix, about a third observed.
SparseRows Synthetic(uint32_t n, uint32_t m) {
	std::vector<double> dense(static_cast<size_t>(n) * m, NaN);
	uint64_t z = 12345;
	for (auto &v : dense) {
		z = z * 6364136223846793005ULL + 1442695040888963407ULL;
		if ((z >> 33) % 3 == 0) {
			v = static_cast<double>((z >> 11) % 2000) / 1000.0 - 1.0;
		}
	}
	return Sparse(dense, n, m);
}

} // namespace

// ── rclr ──

TEST_CASE("Rclr matches gemelli's matrix_rclr", "[rpca]") {
	const auto counts = Sparse(rpca_oracle::SMALL_COUNTS, rpca_oracle::SMALL_N, rpca_oracle::SMALL_M);
	RequireClose(Dense(Rclr(counts)), rpca_oracle::SMALL_RCLR, 1e-13);
}

TEST_CASE("Rclr with weights matches gemelli's branch-length rclr", "[rpca]") {
	const auto counts = Sparse(rpca_oracle::PHYLO_COUNTS_BY_NODE, rpca_oracle::PHYLO_N, rpca_oracle::PHYLO_NODES);
	const auto got = Rclr(counts, rpca_oracle::PHYLO_BRANCH_LENGTHS.data());
	RequireClose(Dense(got), rpca_oracle::PHYLO_RCLR, 1e-13);
}

TEST_CASE("Rclr centers each row on its observed logs", "[rpca]") {
	const auto got = Rclr(Sparse({1, 0, 4, 0, 2, 2}, 2, 3));
	// row 0: log(1/5), log(4/5), centered on their mean; row 1: equal parts, 0
	const double a = std::log(0.2), b = std::log(0.8), mean = (a + b) / 2;
	RequireClose(Dense(got), {a - mean, NaN, b - mean, NaN, 0.0, 0.0}, 1e-15);
}

TEST_CASE("Rclr leaves a row with no positive value empty", "[rpca]") {
	// row 0 has none; row 1's only value has zero weight
	const std::vector<double> weights = {1, 0};
	const auto got = Rclr(Sparse({0, 0, 0, 3}, 2, 2, true), weights.data());
	CHECK(got.row_start == std::vector<size_t> {0, 0, 0});
}

TEST_CASE("Rclr rejects negative and non-finite values and weights", "[rpca]") {
	CHECK_THROWS_AS(Rclr(Sparse({1, -1, 2, 3}, 2, 2)), std::invalid_argument);
	auto nan = Sparse({1, 1, 2, 3}, 2, 2);
	nan.val[1] = NaN;
	CHECK_THROWS_AS(Rclr(nan), std::invalid_argument);
	CHECK_THROWS_AS(Rclr(Sparse({1, std::numeric_limits<double>::infinity(), 2, 3}, 2, 2)), std::invalid_argument);
	const std::vector<double> negative = {1, -1};
	CHECK_THROWS_AS(Rclr(Sparse({1, 1, 2, 3}, 2, 2), negative.data()), std::invalid_argument);
}

// ── OptSpace ──

TEST_CASE("OptSpace completes the matrix as gemelli does", "[rpca]") {
	const auto fit = OptSpace(SmallRclr(), 2);
	REQUIRE(fit.k == 2);
	// U S V^T and cdist(U) are invariant to the factors' signs and rotation
	RequireClose(Product(fit), rpca_oracle::SMALL_SOLUTION, 1e-8);
	RequireClose(Distances(fit.U, fit.n, fit.k), rpca_oracle::SMALL_DISTANCES, 1e-8);
	// S is ordered by its diagonal, largest first
	CHECK(fit.S[0] >= fit.S[3]);
}

TEST_CASE("OptSpace treats an exact zero as missing, as gemelli does", "[rpca]") {
	auto with_zero = rpca_oracle::SMALL_RCLR;
	for (double &v : with_zero) {
		if (std::isnan(v)) {
			v = 0.0;
		}
	}
	const auto a = OptSpace(SmallRclr(), 2);
	const auto b = OptSpace(Sparse(with_zero, rpca_oracle::SMALL_N, rpca_oracle::SMALL_M, true), 2);
	RequireClose(Product(a), Product(b), 0.0);
}

TEST_CASE("OptSpace's iterative start converges whatever the column order", "[rpca]") {
	// 40 x 30 at rank 3 is wider than the subspace iteration's block, so the
	// start is iterated; reversing the columns changes its fixed start vectors
	const uint32_t n = 40, m = 30;
	const auto x = Synthetic(n, m);
	auto dense = Dense(x);
	std::vector<double> reversed(dense.size());
	for (uint32_t r = 0; r < n; ++r) {
		for (uint32_t c = 0; c < m; ++c) {
			reversed[r * m + c] = dense[r * m + (m - 1 - c)];
		}
	}
	const auto a = Product(OptSpace(x, 3));
	const auto b = Product(OptSpace(Sparse(reversed, n, m), 3));
	std::vector<double> b_back(b.size());
	for (uint32_t r = 0; r < n; ++r) {
		for (uint32_t c = 0; c < m; ++c) {
			b_back[r * m + c] = b[r * m + (m - 1 - c)];
		}
	}
	RequireClose(b_back, a, 1e-10);
}

TEST_CASE("OptSpace refuses a rank it cannot fit", "[rpca]") {
	const auto &x = SmallRclr();
	const uint32_t n = rpca_oracle::SMALL_N, m = rpca_oracle::SMALL_M;
	CHECK_THROWS_AS(OptSpace(x, 1), std::invalid_argument);
	CHECK_THROWS_AS(OptSpace(x, std::min(n, m)), std::invalid_argument);
	CHECK_NOTHROW(OptSpace(x, std::min(n, m) - 1));
	CHECK_THROWS_AS(OptSpace(x, 2, 0), std::invalid_argument);
	auto inf = x;
	inf.val[0] = std::numeric_limits<double>::infinity();
	CHECK_THROWS_AS(OptSpace(inf, 2), std::invalid_argument);
	const std::vector<double> none(static_cast<size_t>(n) * m, NaN);
	CHECK_THROWS_AS(OptSpace(Sparse(none, n, m), 2), std::invalid_argument);
}

// ── the ordination ──

TEST_CASE("Rpca's singular values, proportions and distances match gemelli's", "[rpca]") {
	const auto ord = Rpca(SmallRclr(), 2);
	RequireClose(ord.singular_values, rpca_oracle::SMALL_EIGVALS, 1e-8);
	RequireClose(ord.proportion_explained, rpca_oracle::SMALL_PROPORTION, 1e-8);
	RequireClose(Distances(ord.sample_weights, ord.n, ord.k), rpca_oracle::SMALL_DISTANCES, 1e-8);
}

TEST_CASE("Rpca's scores are orthonormal, its weights orthogonal, and their signs fixed", "[rpca]") {
	const auto ord = Rpca(SmallRclr(), 2);
	const uint32_t k = ord.k;
	REQUIRE(ord.samples.size() == static_cast<size_t>(ord.n) * k);
	REQUIRE(ord.features.size() == static_cast<size_t>(ord.m) * k);
	REQUIRE(ord.sample_weights.size() == static_cast<size_t>(ord.n) * k);
	auto gram = [&](const std::vector<double> &x, uint32_t rows, uint32_t a, uint32_t b) {
		double acc = 0.0;
		for (uint32_t r = 0; r < rows; ++r) {
			acc += x[r * k + a] * x[r * k + b];
		}
		return acc;
	};
	for (uint32_t a = 0; a < k; ++a) {
		for (uint32_t b = 0; b < k; ++b) {
			CHECK(gram(ord.samples, ord.n, a, b) == Catch::Approx(a == b ? 1.0 : 0.0).margin(1e-12));
			CHECK(gram(ord.features, ord.m, a, b) == Catch::Approx(a == b ? 1.0 : 0.0).margin(1e-12));
			if (a != b) {
				CHECK(gram(ord.sample_weights, ord.n, a, b) == Catch::Approx(0.0).margin(1e-9));
			}
		}
		if (a + 1 < k) {
			CHECK(gram(ord.sample_weights, ord.n, a, a) >= gram(ord.sample_weights, ord.n, a + 1, a + 1));
		}
		for (const auto *x : {&ord.samples, &ord.sample_weights}) {
			double largest = 0.0;
			for (uint32_t r = 0; r < ord.n; ++r) {
				const double v = (*x)[r * k + a];
				if (std::abs(v) > std::abs(largest)) {
					largest = v;
				}
			}
			CHECK(largest > 0.0);
		}
	}
}

TEST_CASE("RowDistance is the Euclidean distance between rows", "[rpca]") {
	const std::vector<double> pts = {0, 0, 3, 4, 6, 8};
	RequireClose(Distances(pts, 3, 2), {0, 5, 10, 5, 0, 5, 10, 5, 0}, 1e-15);
}

// ── phylogenetic features ──

TEST_CASE("BuildNodeFeatures shears, collapses and drops zero-length nodes as gemelli does", "[rpca]") {
	const auto tree = LoadOracleTree();
	const uint32_t n = rpca_oracle::PHYLO_N;
	const auto nf = BuildNodeFeatures(tree.index, tree.length, tree.tip_of_column, OracleTipCounts());
	const auto &want = rpca_oracle::PHYLO_NODE_NAMES;
	REQUIRE(nf.node.size() == want.size());
	REQUIRE(std::is_sorted(nf.node.begin(), nf.node.end()));
	const auto by_name = FeatureByName(nf);
	const size_t p = nf.node.size();
	REQUIRE(nf.branch_length.size() == p);
	REQUIRE(nf.column.size() == p);
	REQUIRE(nf.counts.n == n);
	REQUIRE(nf.counts.m == p);
	const auto counts = Dense(nf.counts);
	for (size_t w = 0; w < want.size(); ++w) {
		INFO("node " << want[w]);
		REQUIRE(by_name.count(want[w]) == 1);
		const size_t i = by_name.at(want[w]);
		CHECK(nf.branch_length[i] == Catch::Approx(rpca_oracle::PHYLO_BRANCH_LENGTHS[w]).epsilon(1e-14));
		for (uint32_t r = 0; r < n; ++r) {
			const double expected = rpca_oracle::PHYLO_COUNTS_BY_NODE[r * want.size() + w];
			const double got = counts[r * p + i];
			CHECK((expected == 0.0 ? std::isnan(got) : got == expected));
		}
		const auto &features = rpca_oracle::PHYLO_TABLE_FEATURES;
		const auto col = std::find(features.begin(), features.end(), want[w]);
		CHECK(nf.column[i] == (col == features.end() ? -1 : col - features.begin()));
	}
}

TEST_CASE("phylogenetic RPCA's distances match gemelli's", "[rpca]") {
	const auto tree = LoadOracleTree();
	const auto nf = BuildNodeFeatures(tree.index, tree.length, tree.tip_of_column, OracleTipCounts());
	const auto ord = Rpca(Rclr(nf.counts, nf.branch_length.data()), 3);
	RequireClose(Distances(ord.sample_weights, ord.n, 3), rpca_oracle::PHYLO_DISTANCES, 1e-7);
}

TEST_CASE("BuildNodeFeatures collapses a chain into the root's child, root length included", "[rpca]") {
	// ((((a:1,b:1)ab:0.5,c:1)lca:3,d:2)u1:2)root:4, with columns a, b, d:
	// c is sheared off, lca collapses into ab (0.5 + 3) and root into u1 (2 + 4)
	//              0     1   2    3    4   5   6   7
	// names:       root  u1  lca  ab   a   b   c   d
	const std::vector<uint32_t> parent = {NO_PARENT, 0, 1, 2, 3, 3, 2, 1};
	const std::vector<double> length = {4, 2, 3, 0.5, 1, 1, 1, 2};
	const auto nf = BuildNodeFeatures(Index(parent, length), length, {4, 5, 7}, Sparse({1, 3, 0, 2, 0, 5}, 2, 3));
	CHECK(nf.node == std::vector<uint32_t> {1, 3, 4, 5, 7});
	CHECK(nf.branch_length == std::vector<double> {6.0, 3.5, 1.0, 1.0, 2.0});
	CHECK(nf.column == std::vector<int64_t> {-1, -1, 0, 1, 2});
	RequireClose(Dense(nf.counts), {4, 4, 1, 3, NaN, 7, 2, 2, NaN, 5}, 0.0);
}

TEST_CASE("BuildNodeFeatures counts a NaN length as zero", "[rpca]") {
	// (a:1,b:NaN)root: b has no length and is dropped, the root (no length) too
	const std::vector<uint32_t> parent = {NO_PARENT, 0, 0};
	const std::vector<double> length = {NaN, 1, NaN};
	const auto nf = BuildNodeFeatures(Index(parent, length), length, {1, 2}, Sparse({1, 2}, 1, 2));
	CHECK(nf.node == std::vector<uint32_t> {1});
	CHECK(nf.column == std::vector<int64_t> {0});
}

TEST_CASE("BuildNodeFeatures keeps a sample whose tips are all dropped, empty", "[rpca]") {
	// (a:1,b:0)root: sample 1 has only b, which has no length
	const std::vector<uint32_t> parent = {NO_PARENT, 0, 0};
	const std::vector<double> length = {0, 1, 0};
	const auto nf = BuildNodeFeatures(Index(parent, length), length, {1, 2}, Sparse({1, 0, 0, 2}, 2, 2));
	CHECK(nf.node == std::vector<uint32_t> {1});
	CHECK(nf.counts.n == 2);
	CHECK(nf.counts.row_start == std::vector<size_t> {0, 1, 1});
}

TEST_CASE("BuildNodeFeatures refuses columns it cannot place", "[rpca]") {
	const std::vector<uint32_t> parent = {NO_PARENT, 0, 0, 2, 2};
	const std::vector<double> length = {0, 1, 1, 1, 1};
	const auto tree = Index(parent, length);
	const auto counts = Sparse({1, 2}, 1, 2);
	// an internal node
	CHECK_THROWS_AS(BuildNodeFeatures(tree, length, {1, 2}, counts), std::invalid_argument);
	// one tip twice
	CHECK_THROWS_AS(BuildNodeFeatures(tree, length, {3, 3}, counts), std::invalid_argument);
	// out of range
	CHECK_THROWS_AS(BuildNodeFeatures(tree, length, {3, 9}, counts), std::invalid_argument);
	// a negative length on a used branch
	const std::vector<double> negative = {0, 1, 1, -1, 1};
	CHECK_THROWS_AS(BuildNodeFeatures(Index(parent, negative), negative, {3, 4}, counts), std::invalid_argument);
	// every used branch has zero length
	const std::vector<double> zero = {0, 0, 0, 0, 0};
	CHECK_THROWS_AS(BuildNodeFeatures(Index(parent, zero), zero, {3, 4}, counts), std::invalid_argument);
	// collapsed lengths that overflow: 1e308 + 1e308 down a single-child chain
	const std::vector<uint32_t> chain = {NO_PARENT, 0, 1, 2, 2};
	const std::vector<double> big = {0, 1e308, 1e308, 1, 1};
	CHECK_THROWS_AS(BuildNodeFeatures(Index(chain, big), big, {3, 4}, counts), std::invalid_argument);
	// a negative count
	CHECK_THROWS_AS(BuildNodeFeatures(tree, length, {3, 4}, Sparse({1, -2}, 1, 2)), std::invalid_argument);
}
