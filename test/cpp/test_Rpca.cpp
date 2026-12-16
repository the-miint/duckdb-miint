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

#include "rpca_core.hpp"
#include "rpca_oracle.hpp"

using miint::rpca::BuildNodeFeatures;
using miint::rpca::NodeFeatures;
using miint::rpca::OptSpace;
using miint::rpca::OptSpaceFit;
using miint::rpca::Ordination;
using miint::rpca::Rclr;
using miint::rpca::RowDistances;
using miint::rpca::Rpca;

namespace {

constexpr double NaN = std::numeric_limits<double>::quiet_NaN();
constexpr uint32_t NO_PARENT = UINT32_MAX;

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

// The oracle tree as the arrays BuildNodeFeatures takes, and each table
// column's tip.
struct OracleTree {
	std::vector<uint32_t> parent;
	std::vector<double> length;
	std::vector<uint32_t> tip_of_column;
};

OracleTree LoadOracleTree() {
	OracleTree t;
	for (int p : rpca_oracle::PHYLO_TREE_PARENT) {
		t.parent.push_back(p < 0 ? NO_PARENT : static_cast<uint32_t>(p));
	}
	t.length = rpca_oracle::PHYLO_TREE_LENGTHS;
	for (const auto &f : rpca_oracle::PHYLO_TABLE_FEATURES) {
		const auto &names = rpca_oracle::PHYLO_TREE_NAMES;
		const auto it = std::find(names.begin(), names.end(), f);
		REQUIRE(it != names.end());
		t.tip_of_column.push_back(static_cast<uint32_t>(it - names.begin()));
	}
	return t;
}

// The counts table of phylo_small, dense n x m: PHYLO_COUNTS_BY_NODE's tip columns.
std::vector<double> OracleTipCounts() {
	const uint32_t n = rpca_oracle::PHYLO_N;
	const uint32_t p = rpca_oracle::PHYLO_NODES;
	const auto &features = rpca_oracle::PHYLO_TABLE_FEATURES;
	const auto &nodes = rpca_oracle::PHYLO_NODE_NAMES;
	std::vector<double> counts(static_cast<size_t>(n) * features.size(), 0.0);
	for (size_t j = 0; j < features.size(); ++j) {
		const auto it = std::find(nodes.begin(), nodes.end(), features[j]);
		REQUIRE(it != nodes.end()); // every tip of the oracle has a positive length
		const size_t col = it - nodes.begin();
		for (uint32_t r = 0; r < n; ++r) {
			counts[r * features.size() + j] = rpca_oracle::PHYLO_COUNTS_BY_NODE[r * p + col];
		}
	}
	return counts;
}

// A node's position among the features of a NodeFeatures, by its oracle tree name.
std::map<std::string, size_t> FeatureByName(const NodeFeatures &nf) {
	std::map<std::string, size_t> out;
	for (size_t i = 0; i < nf.node.size(); ++i) {
		out[rpca_oracle::PHYLO_TREE_NAMES[nf.node[i]]] = i;
	}
	return out;
}

} // namespace

// ── rclr ──

TEST_CASE("Rclr matches gemelli's matrix_rclr", "[rpca]") {
	const auto got = Rclr(rpca_oracle::SMALL_COUNTS.data(), rpca_oracle::SMALL_N, rpca_oracle::SMALL_M);
	RequireClose(got, rpca_oracle::SMALL_RCLR, 1e-13);
}

TEST_CASE("Rclr with weights matches gemelli's branch-length rclr", "[rpca]") {
	const auto got = Rclr(rpca_oracle::PHYLO_COUNTS_BY_NODE.data(), rpca_oracle::PHYLO_N, rpca_oracle::PHYLO_NODES,
	                      rpca_oracle::PHYLO_BRANCH_LENGTHS.data());
	RequireClose(got, rpca_oracle::PHYLO_RCLR, 1e-13);
}

TEST_CASE("Rclr centers each row on its observed logs", "[rpca]") {
	const std::vector<double> x = {1, 0, 4, 0, 2, 2};
	const auto got = Rclr(x.data(), 2, 3);
	// row 0: log(1/5), log(4/5), centered on their mean; row 1: equal parts, 0
	const double a = std::log(0.2), b = std::log(0.8), mean = (a + b) / 2;
	RequireClose(got, {a - mean, NaN, b - mean, NaN, 0.0, 0.0}, 1e-15);
}

TEST_CASE("Rclr rejects negative, non-finite and empty rows", "[rpca]") {
	const std::vector<double> negative = {1, -1, 2, 3};
	CHECK_THROWS_AS(Rclr(negative.data(), 2, 2), std::invalid_argument);
	const std::vector<double> nan = {1, NaN, 2, 3};
	CHECK_THROWS_AS(Rclr(nan.data(), 2, 2), std::invalid_argument);
	const std::vector<double> inf = {1, std::numeric_limits<double>::infinity(), 2, 3};
	CHECK_THROWS_AS(Rclr(inf.data(), 2, 2), std::invalid_argument);
	const std::vector<double> empty = {0, 0, 2, 3};
	CHECK_THROWS_AS(Rclr(empty.data(), 2, 2), std::invalid_argument);
}

// ── OptSpace ──

TEST_CASE("OptSpace completes the matrix as gemelli does", "[rpca]") {
	const auto fit = OptSpace(rpca_oracle::SMALL_RCLR, rpca_oracle::SMALL_N, rpca_oracle::SMALL_M, 2);
	REQUIRE(fit.k == 2);
	// U S V^T and cdist(U) are invariant to the factors' signs and rotation
	RequireClose(Product(fit), rpca_oracle::SMALL_SOLUTION, 1e-8);
	RequireClose(RowDistances(fit.U, fit.n, fit.k), rpca_oracle::SMALL_DISTANCES, 1e-8);
	// S is ordered by its diagonal, largest first
	CHECK(fit.S[0] >= fit.S[3]);
}

TEST_CASE("OptSpace treats an exact zero as missing, as gemelli does", "[rpca]") {
	auto with_nan = rpca_oracle::SMALL_RCLR;
	auto with_zero = with_nan;
	for (double &v : with_zero) {
		if (std::isnan(v)) {
			v = 0.0;
		}
	}
	const auto a = OptSpace(with_nan, rpca_oracle::SMALL_N, rpca_oracle::SMALL_M, 2);
	const auto b = OptSpace(with_zero, rpca_oracle::SMALL_N, rpca_oracle::SMALL_M, 2);
	RequireClose(Product(a), Product(b), 0.0);
}

TEST_CASE("OptSpace refuses a rank it cannot fit", "[rpca]") {
	const auto &x = rpca_oracle::SMALL_RCLR;
	const uint32_t n = rpca_oracle::SMALL_N, m = rpca_oracle::SMALL_M;
	CHECK_THROWS_AS(OptSpace(x, n, m, 1), std::invalid_argument);
	CHECK_THROWS_AS(OptSpace(x, n, m, std::min(n, m)), std::invalid_argument);
	CHECK_NOTHROW(OptSpace(x, n, m, std::min(n, m) - 1));
	CHECK_THROWS_AS(OptSpace(x, n, m, 2, 0), std::invalid_argument);
	auto inf = x;
	inf[0] = std::numeric_limits<double>::infinity();
	CHECK_THROWS_AS(OptSpace(inf, n, m, 2), std::invalid_argument);
	const std::vector<double> none(static_cast<size_t>(n) * m, NaN);
	CHECK_THROWS_AS(OptSpace(none, n, m, 2), std::invalid_argument);
}

// ── the ordination ──

TEST_CASE("Rpca's eigenvalues and proportions match gemelli's", "[rpca]") {
	const auto ord = Rpca(rpca_oracle::SMALL_RCLR, rpca_oracle::SMALL_N, rpca_oracle::SMALL_M, 2);
	RequireClose(ord.eigenvalues, rpca_oracle::SMALL_EIGVALS, 1e-8);
	RequireClose(ord.proportion_explained, rpca_oracle::SMALL_PROPORTION, 1e-8);
	RequireClose(RowDistances(ord.sample_weights, ord.n, ord.k), rpca_oracle::SMALL_DISTANCES, 1e-8);
}

TEST_CASE("Rpca's scores are orthonormal and their signs fixed", "[rpca]") {
	const auto ord = Rpca(rpca_oracle::SMALL_RCLR, rpca_oracle::SMALL_N, rpca_oracle::SMALL_M, 2);
	for (uint32_t a = 0; a < ord.k; ++a) {
		for (uint32_t b = 0; b < ord.k; ++b) {
			double su = 0.0, sv = 0.0;
			for (uint32_t r = 0; r < ord.n; ++r) {
				su += ord.samples[r * ord.k + a] * ord.samples[r * ord.k + b];
			}
			for (uint32_t c = 0; c < ord.m; ++c) {
				sv += ord.features[c * ord.k + a] * ord.features[c * ord.k + b];
			}
			CHECK(su == Catch::Approx(a == b ? 1.0 : 0.0).margin(1e-12));
			CHECK(sv == Catch::Approx(a == b ? 1.0 : 0.0).margin(1e-12));
		}
		double largest = 0.0;
		for (uint32_t r = 0; r < ord.n; ++r) {
			const double v = ord.samples[r * ord.k + a];
			if (std::abs(v) > std::abs(largest)) {
				largest = v;
			}
		}
		CHECK(largest > 0.0);
	}
}

TEST_CASE("RowDistances is the Euclidean distance matrix", "[rpca]") {
	const std::vector<double> pts = {0, 0, 3, 4, 6, 8};
	RequireClose(RowDistances(pts, 3, 2), {0, 5, 10, 5, 0, 5, 10, 5, 0}, 1e-15);
}

// ── phylogenetic features ──

TEST_CASE("BuildNodeFeatures shears, collapses and drops zero-length nodes as gemelli does", "[rpca]") {
	const auto tree = LoadOracleTree();
	const auto counts = OracleTipCounts();
	const uint32_t n = rpca_oracle::PHYLO_N;
	const auto nf = BuildNodeFeatures(tree.parent, tree.length, tree.tip_of_column, counts.data(), n,
	                                  static_cast<uint32_t>(tree.tip_of_column.size()));
	const auto &want = rpca_oracle::PHYLO_NODE_NAMES;
	REQUIRE(nf.node.size() == want.size());
	REQUIRE(std::is_sorted(nf.node.begin(), nf.node.end()));
	const auto by_name = FeatureByName(nf);
	const size_t p = nf.node.size();
	for (size_t w = 0; w < want.size(); ++w) {
		INFO("node " << want[w]);
		REQUIRE(by_name.count(want[w]) == 1);
		const size_t i = by_name.at(want[w]);
		CHECK(nf.branch_length[i] == Catch::Approx(rpca_oracle::PHYLO_BRANCH_LENGTHS[w]).epsilon(1e-14));
		for (uint32_t r = 0; r < n; ++r) {
			CHECK(nf.counts[r * p + i] == rpca_oracle::PHYLO_COUNTS_BY_NODE[r * want.size() + w]);
		}
		const auto &features = rpca_oracle::PHYLO_TABLE_FEATURES;
		const auto col = std::find(features.begin(), features.end(), want[w]);
		CHECK(nf.column[i] == (col == features.end() ? -1 : col - features.begin()));
	}
}

TEST_CASE("phylogenetic RPCA's distances match gemelli's", "[rpca]") {
	const auto tree = LoadOracleTree();
	const auto counts = OracleTipCounts();
	const uint32_t n = rpca_oracle::PHYLO_N;
	const auto nf = BuildNodeFeatures(tree.parent, tree.length, tree.tip_of_column, counts.data(), n,
	                                  static_cast<uint32_t>(tree.tip_of_column.size()));
	const auto p = static_cast<uint32_t>(nf.node.size());
	const auto rclr = Rclr(nf.counts.data(), n, p, nf.branch_length.data());
	const auto ord = Rpca(rclr, n, p, 3);
	RequireClose(RowDistances(ord.sample_weights, n, 3), rpca_oracle::PHYLO_DISTANCES, 1e-7);
}

TEST_CASE("BuildNodeFeatures collapses a chain into the root's child, root length included", "[rpca]") {
	// ((((a:1,b:1)ab:0.5,c:1)lca:3,d:2)u1:2)root:4, with columns a, b, d:
	// c is sheared off, lca collapses into ab (0.5 + 3) and root into u1 (2 + 4)
	//              0     1   2    3    4   5   6   7
	// names:       root  u1  lca  ab   a   b   c   d
	const std::vector<uint32_t> parent = {NO_PARENT, 0, 1, 2, 3, 3, 2, 1};
	const std::vector<double> length = {4, 2, 3, 0.5, 1, 1, 1, 2};
	const std::vector<uint32_t> tips = {4, 5, 7};
	const std::vector<double> counts = {1, 3, 0, 2, 0, 5}; // 2 samples x 3 columns
	const auto nf = BuildNodeFeatures(parent, length, tips, counts.data(), 2, 3);
	CHECK(nf.node == std::vector<uint32_t> {1, 3, 4, 5, 7});
	CHECK(nf.branch_length == std::vector<double> {6.0, 3.5, 1.0, 1.0, 2.0});
	CHECK(nf.column == std::vector<int64_t> {-1, -1, 0, 1, 2});
	CHECK(nf.counts == std::vector<double> {4, 4, 1, 3, 0, 7, 2, 2, 0, 5});
}

TEST_CASE("BuildNodeFeatures counts a NaN length as zero", "[rpca]") {
	// (a:1,b:NaN)root: b has no length and is dropped, the root (no length) too
	const std::vector<uint32_t> parent = {NO_PARENT, 0, 0};
	const std::vector<double> length = {NaN, 1, NaN};
	const std::vector<uint32_t> tips = {1, 2};
	const std::vector<double> counts = {1, 2};
	const auto nf = BuildNodeFeatures(parent, length, tips, counts.data(), 1, 2);
	CHECK(nf.node == std::vector<uint32_t> {1});
	CHECK(nf.column == std::vector<int64_t> {0});
}

TEST_CASE("BuildNodeFeatures refuses columns it cannot place", "[rpca]") {
	const std::vector<uint32_t> parent = {NO_PARENT, 0, 0, 2, 2};
	const std::vector<double> length = {0, 1, 1, 1, 1};
	const std::vector<double> counts = {1, 2};
	// an internal node
	CHECK_THROWS_AS(BuildNodeFeatures(parent, length, {1, 2}, counts.data(), 1, 2), std::invalid_argument);
	// one tip twice
	CHECK_THROWS_AS(BuildNodeFeatures(parent, length, {3, 3}, counts.data(), 1, 2), std::invalid_argument);
	// out of range
	CHECK_THROWS_AS(BuildNodeFeatures(parent, length, {3, 9}, counts.data(), 1, 2), std::invalid_argument);
	// a negative length on a used branch
	const std::vector<double> negative = {0, 1, 1, -1, 1};
	CHECK_THROWS_AS(BuildNodeFeatures(parent, negative, {3, 4}, counts.data(), 1, 2), std::invalid_argument);
	// every used branch has zero length
	const std::vector<double> zero = {0, 0, 0, 0, 0};
	CHECK_THROWS_AS(BuildNodeFeatures(parent, zero, {3, 4}, counts.data(), 1, 2), std::invalid_argument);
}
