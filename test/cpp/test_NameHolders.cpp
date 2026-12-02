#include <catch2/catch_test_macros.hpp>

#include "NewickTree.hpp"
#include "tree_test_util.hpp"

#include <cmath>
#include <cstdint>
#include <numeric>
#include <optional>
#include <random>
#include <string>
#include <vector>

// tax2tree never labels a tip, so a taxon held by one tip (a strain, or a species of one genome)
// needs an internal node of its own to be named on: a name-holder, a zero-length unnamed node
// spliced above the tip (tax2tree's _add_nameholders, in scripts/t2t). tax2tree appends
// the holder to the parent's children, which reorders them; ours takes the tip's place, so sibling
// order, which decides decoration's tie-breaks and the Newick child order, is unchanged. The tip
// keeps its length and edge_id, so a placement on its edge lands below the holder and inherits the
// holder's name.

using miint::NewickTree;
using miint::NodeInput;
using miint::Placement;

namespace {

constexpr uint32_t kCreated = NewickTree::CREATED_NODE;
constexpr uint32_t kRoot = NewickTree::NO_PARENT;

bool SameLength(double a, double b) {
	return (std::isnan(a) && std::isnan(b)) || a == b;
}

// One node of an expected tree.
struct Expected {
	std::string name;
	double length;
	std::optional<int64_t> edge_id;
	uint32_t parent;
	std::vector<uint32_t> children;
};

void CheckNodes(const NewickTree &tree, const std::vector<Expected> &expected) {
	REQUIRE(tree.num_nodes() == expected.size());
	for (uint32_t v = 0; v < expected.size(); v++) {
		INFO("node " << v);
		CHECK(tree.name(v) == expected[v].name);
		CHECK(SameLength(tree.branch_length(v), expected[v].length));
		CHECK(tree.edge_id(v) == expected[v].edge_id);
		CHECK(tree.parent(v) == expected[v].parent);
		CHECK(tree.children(v) == expected[v].children);
	}
}

std::vector<uint32_t> Iota(size_t n) {
	std::vector<uint32_t> out(n);
	std::iota(out.begin(), out.end(), 0u);
	return out;
}

} // namespace

TEST_CASE("insert_name_holders puts a holder right after every tip", "[NewickTree][holders]") {
	// a=0, b=1, c=2, d=3, e=4, numbered in postorder as read_newick numbers them.
	const auto tree = NewickTree::parse("((a:1{0},b:2{1})c:3{2},d:4{3})e:0.5{4};");
	std::vector<uint32_t> source;
	const auto out = tree.insert_name_holders(&source);

	// Each tip keeps its name, length and edge_id; its holder, numbered next, has length 0, no
	// edge_id and no name, and takes the tip's place, so c's and e's children keep their order.
	CheckNodes(out, {
	                    {"a", 1.0, 0, 1, {}},
	                    {"", 0.0, std::nullopt, 4, {0}},
	                    {"b", 2.0, 1, 3, {}},
	                    {"", 0.0, std::nullopt, 4, {2}},
	                    {"c", 3.0, 2, 7, {1, 3}},
	                    {"d", 4.0, 3, 6, {}},
	                    {"", 0.0, std::nullopt, 7, {5}},
	                    {"e", 0.5, 4, kRoot, {4, 6}},
	                });
	CHECK(out.root() == 7);
	CHECK(source == std::vector<uint32_t> {0, kCreated, 1, kCreated, 2, 3, kCreated, 4});
	// The input is not changed.
	REQUIRE(tree.num_nodes() == 5);
	CHECK(tree.children(2) == std::vector<uint32_t> {0, 1});
}

// A holder numbered right after its tip finishes the tip's subtree, so postorder numbering, which
// read_newick gives and some readers of a tree table expect, survives.
TEST_CASE("insert_name_holders keeps a postorder-numbered tree postorder-numbered", "[NewickTree][holders]") {
	for (const char *newick :
	     {"((a,b)c,d)e;", "(a,b,c)r;", "((a)x,b)r;", "(((((a,b),c),d),e),f);", "((a,(b,c,d)),((e,f),g),h);"}) {
		INFO(newick);
		const auto tree = NewickTree::parse(newick);
		REQUIRE(tree.postorder() == Iota(tree.num_nodes()));
		const auto out = tree.insert_name_holders();
		CHECK(out.num_nodes() == tree.num_nodes() + tree.num_tips());
		CHECK(out.postorder() == Iota(out.num_nodes()));
	}
}

TEST_CASE("insert_name_holders gives a one-node tree a holder as its root", "[NewickTree][holders]") {
	const auto tree = NewickTree::parse("A:0.5{7};");
	std::vector<uint32_t> source;
	const auto out = tree.insert_name_holders(&source);
	CheckNodes(out, {
	                    {"A", 0.5, 7, 1, {}},
	                    {"", 0.0, std::nullopt, kRoot, {0}},
	                });
	CHECK(out.root() == 1);
	CHECK(source == std::vector<uint32_t> {0, kCreated});
}

// Holders go above every tip, whatever is above it already, as tax2tree's do: a unary node stays,
// and a second call gives each tip a second holder, between the tip and its first.
TEST_CASE("insert_name_holders adds holders under unary nodes and over holders", "[NewickTree][holders]") {
	// a=0, x=1, b=2, r=3
	const auto tree = NewickTree::parse("((a:1)x:2,b:3)r;");
	const auto once = tree.insert_name_holders();
	CheckNodes(once, {
	                     {"a", 1.0, std::nullopt, 1, {}},
	                     {"", 0.0, std::nullopt, 2, {0}},
	                     {"x", 2.0, std::nullopt, 5, {1}},
	                     {"b", 3.0, std::nullopt, 4, {}},
	                     {"", 0.0, std::nullopt, 5, {3}},
	                     {"r", NAN, std::nullopt, kRoot, {2, 4}},
	                 });

	std::vector<uint32_t> source;
	const auto twice = once.insert_name_holders(&source);
	CheckNodes(twice, {
	                      {"a", 1.0, std::nullopt, 1, {}},
	                      {"", 0.0, std::nullopt, 2, {0}},
	                      {"", 0.0, std::nullopt, 3, {1}},
	                      {"x", 2.0, std::nullopt, 7, {2}},
	                      {"b", 3.0, std::nullopt, 5, {}},
	                      {"", 0.0, std::nullopt, 6, {4}},
	                      {"", 0.0, std::nullopt, 7, {5}},
	                      {"r", NAN, std::nullopt, kRoot, {3, 6}},
	                  });
	CHECK(source == std::vector<uint32_t> {0, kCreated, 1, 2, 3, kCreated, 4, 5});
}

// A tree resolved in memory can hold a child list out of index order: insert_fully_resolved
// appends the node it creates on an edge to the edge's parent, and puts the fragment before the
// edge's old child. The holders keep that order rather than sorting it.
TEST_CASE("insert_name_holders keeps a child order that is not by index", "[NewickTree][holders]") {
	// A=0, B=1, root=2; a placement on A's edge adds I=3 (root's second child) and F=4 (I's first).
	auto tree = NewickTree::parse("(A:1{0},B:1{1}):0{2};");
	tree.insert_fully_resolved({Placement {"F", 0, 0.5, 0.1, 1.0}});
	REQUIRE(tree.children(2) == std::vector<uint32_t> {1, 3});
	REQUIRE(tree.children(3) == std::vector<uint32_t> {4, 0});

	std::vector<uint32_t> source;
	const auto out = tree.insert_name_holders(&source);
	// A=0, A's holder=1, B=2, B's holder=3, root=4, I=5, F=6, F's holder=7
	CHECK(source == std::vector<uint32_t> {0, kCreated, 1, kCreated, 2, 3, 4, kCreated});
	REQUIRE(out.num_nodes() == 8);
	CHECK(out.children(4) == std::vector<uint32_t> {3, 5});
	CHECK(out.children(5) == std::vector<uint32_t> {7, 1});
	CHECK(out.root() == 4);
}

// On random trees, numbered in no particular order and with unary chains: removing the holders
// gives back the input, node for node and child list for child list, and every holder is right
// after its tip.
TEST_CASE("insert_name_holders on random trees", "[NewickTree][holders]") {
	for (uint32_t seed : {1u, 2u, 3u, 4u, 5u, 6u, 7u, 8u}) {
		std::mt19937 rng(seed);
		for (uint32_t n : {1u, 2u, 3u, 7u, 40u, 200u}) {
			INFO("seed " << seed << ", n " << n);
			const auto arrays = miint::test::random_tree(rng, n, seed % 2 == 0);
			std::vector<NodeInput> rows;
			for (uint32_t v = 0; v < n; v++) {
				std::optional<int64_t> parent;
				if (arrays.parent[v] != miint::test::kNoParent) {
					parent = arrays.parent[v];
				}
				// Every third node has no edge_id, so a missing one is carried as well as a present one.
				std::optional<int64_t> edge_id;
				if (v % 3 != 0) {
					edge_id = 1000 + v;
				}
				rows.push_back({v, parent, "n" + std::to_string(v), arrays.length[v], edge_id});
			}
			const auto tree = NewickTree::build(rows);

			std::vector<uint32_t> source;
			const auto out = tree.insert_name_holders(&source);
			REQUIRE(out.num_nodes() == tree.num_nodes() + tree.num_tips());
			REQUIRE(source.size() == out.num_nodes());

			// The input's nodes in their order, each holder right after a tip.
			std::vector<uint32_t> kept;
			std::vector<uint32_t> out_of(n, kCreated);
			for (uint32_t j = 0; j < source.size(); j++) {
				REQUIRE((source[j] == kCreated || source[j] < n));
				if (source[j] == kCreated) {
					REQUIRE(j > 0);
					REQUIRE(source[j - 1] != kCreated);
					CHECK(tree.is_tip(source[j - 1]));
					CHECK(out.children(j) == std::vector<uint32_t> {j - 1});
					CHECK(out.name(j).empty());
					CHECK(out.branch_length(j) == 0.0);
					CHECK_FALSE(out.edge_id(j).has_value());
				} else {
					kept.push_back(source[j]);
					out_of[source[j]] = j;
				}
			}
			REQUIRE(kept == Iota(n));

			// Above each kept node: its holder when it is a tip, then its input parent.
			const auto above = [&](uint32_t v) {
				const uint32_t j = out_of[v];
				return tree.is_tip(v) ? out.parent(j) : j;
			};
			for (uint32_t v = 0; v < n; v++) {
				const uint32_t j = out_of[v];
				CHECK(out.name(j) == tree.name(v));
				CHECK(SameLength(out.branch_length(j), tree.branch_length(v)));
				CHECK(out.edge_id(j) == tree.edge_id(v));
				CHECK(out.is_tip(j) == tree.is_tip(v));
				if (tree.is_tip(v)) {
					CHECK(out.parent(j) == j + 1);
				}
				const uint32_t parent = tree.parent(v);
				CHECK(out.parent(above(v)) == (parent == kRoot ? kRoot : out_of[parent]));
				std::vector<uint32_t> children;
				for (const uint32_t c : tree.children(v)) {
					children.push_back(above(c));
				}
				CHECK(out.children(j) == children);
			}
			CHECK(out.root() == above(tree.root()));
		}
	}
}
