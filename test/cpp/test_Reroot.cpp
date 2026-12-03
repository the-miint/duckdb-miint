#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "NewickTree.hpp"
#include "tree_test_util.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

// Rerooting turns an arbitrarily rooted tree into one rooted where its taxonomy says it should be
// (tax2tree's reroot, t2t/util.py:97-135 at b737947), before decoration names its clades. The root
// goes on one edge, chosen by a set of tips: the edge above their lowest common ancestor. Rerooting
// changes nothing a tree measures: every tip-to-tip path keeps its length and the unrooted splits
// stay the same, so these tests hold reroot to those invariants on random trees as well as to the
// rules for what moves. Names stay on nodes (tax2tree moves them with edges): a node keeps its name
// only while it spans the same tips, so the nodes on the reversed path, which now span other tips,
// lose theirs. Lengths and edge ids follow edges, so a placement made on the input still finds its
// edge.

using Catch::Matchers::ContainsSubstring;
using miint::NewickTree;
using miint::NodeInput;
using miint::test::CheckNodes;
using miint::test::Expected;
using miint::test::SameLength;

namespace {

constexpr uint32_t kCreated = NewickTree::CREATED_NODE;
constexpr uint32_t kRoot = NewickTree::NO_PARENT;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

std::unordered_set<std::string> Names(std::initializer_list<const char *> names) {
	std::unordered_set<std::string> out;
	for (const char *name : names) {
		out.insert(name);
	}
	return out;
}

// ((a,b)c,d)e and (f,g)h under a binary root r, every node numbered {0}..{8}. Postorder: a=0, b=1,
// c=2, d=3, e=4, f=5, g=6, h=7, r=8.
constexpr const char *kTree = "(((a:1{0},b:2{1})c:3{2},d:4{3})e:5{4},(f:6{5},g:7{6})h:8{7})r:0{8};";

// kTree rooted on c's edge, as {a, b} roots it: the new root N (index 8, numbered last) halves c's
// edge; the path from c's old parent e up to r is reversed, so e, now under N, takes the edge's
// upper half and a new number (8 + 1), and loses its name; r, left with only h, is spliced out,
// h taking r's new length (e's old 5) on top of its own 8. The number r's splice frees (e's old 4)
// is not reused; N gets 8 + 2.
const std::vector<Expected> kOnC = {
    {"a", 1.0, 0, 2, {}}, {"b", 2.0, 1, 2, {}},      {"c", 1.5, 2, 8, {0, 1}},
    {"d", 4.0, 3, 4, {}}, {"", 1.5, 9, 8, {3, 7}},   {"f", 6.0, 5, 7, {}},
    {"g", 7.0, 6, 7, {}}, {"h", 13.0, 7, 4, {5, 6}}, {"", kNaN, 10, kRoot, {2, 4}},
};
const std::vector<uint32_t> kOnCSource = {0, 1, 2, 3, kCreated, 5, 6, 7, kCreated};

// kTree rooted on e's edge ({a, d} with allow_nonmonophyletic): r is e's old parent and the root,
// so the reversed path is r alone; r takes the upper half (2.5) and the number 9, and, left with
// only h, is spliced out, freeing 9. h takes 8 + 2.5. e keeps its name: it spans the same tips.
const std::vector<Expected> kOnE = {
    {"a", 1.0, 0, 2, {}}, {"b", 2.0, 1, 2, {}},      {"c", 3.0, 2, 4, {0, 1}},
    {"d", 4.0, 3, 4, {}}, {"e", 2.5, 4, 8, {2, 3}},  {"f", 6.0, 5, 7, {}},
    {"g", 7.0, 6, 7, {}}, {"h", 10.5, 7, 8, {5, 6}}, {"", kNaN, 10, kRoot, {4, 7}},
};

} // namespace

TEST_CASE("reroot on the edge above the targets' LCA splices a binary old root", "[NewickTree][reroot]") {
	const auto tree = NewickTree::parse(kTree);
	std::vector<uint32_t> source;
	const auto out = tree.reroot(Names({"a", "b"}), false, false, &source);
	CheckNodes(out, kOnC);
	CHECK(source == kOnCSource);
}

TEST_CASE("reroot with the targets' LCA at the root uses the other tips' LCA", "[NewickTree][reroot]") {
	// {d, f, g} span the root, so their LCA's edge cannot hold it; the other tips, {a, b}, are a
	// clade, and the edge above it splits the tree exactly where {d, f, g} would: the same tree.
	const auto tree = NewickTree::parse(kTree);
	std::vector<uint32_t> source;
	const auto out = tree.reroot(Names({"d", "f", "g"}), false, false, &source);
	CheckNodes(out, kOnC);
	CHECK(source == kOnCSource);
}

TEST_CASE("reroot refuses targets with no edge to root on", "[NewickTree][reroot]") {
	const auto tree = NewickTree::parse(kTree);
	// {a, f} span the root, and so do the other tips {b, d, g}: no edge separates them.
	CHECK_THROWS_WITH(tree.reroot(Names({"a", "f"}), false, false), ContainsSubstring("both the root"));
	CHECK_THROWS_WITH(tree.reroot(Names({"a", "f"}), true, false), ContainsSubstring("both the root"));
	// Every tip: no other side.
	CHECK_THROWS_WITH(tree.reroot(Names({"a", "b", "d", "f", "g"}), true, false),
	                  ContainsSubstring("every tip is a target"));
	CHECK_THROWS_WITH(NewickTree::parse("a;").reroot(Names({"a"}), true, false),
	                  ContainsSubstring("every tip is a target"));
}

TEST_CASE("reroot reports foreign tips, and roots anyway when allowed", "[NewickTree][reroot]") {
	// {a, d}'s LCA is e, whose side also holds b: b is foreign, and the targets are no clade of the
	// rerooted tree. tax2tree roots there silently.
	const auto tree = NewickTree::parse(kTree);
	const auto refused = [&] {
		tree.reroot(Names({"a", "d"}), false, false);
	};
	CHECK_THROWS_WITH(refused(), ContainsSubstring("not monophyletic"));
	CHECK_THROWS_WITH(refused(), ContainsSubstring("1 foreign tip(s)"));
	CHECK_THROWS_WITH(refused(), ContainsSubstring("'b'"));
	CHECK_THROWS_WITH(refused(), ContainsSubstring("0 stray tip(s)"));

	std::vector<uint32_t> source;
	const auto out = tree.reroot(Names({"a", "d"}), true, false, &source);
	CheckNodes(out, kOnE);
	CHECK(source == std::vector<uint32_t> {0, 1, 2, 3, 4, 5, 6, 7, kCreated});
}

TEST_CASE("reroot reports stray tips, and roots anyway when allowed", "[NewickTree][reroot]") {
	// {a, f, g} span the root; the other tips {b, d} meet at e, whose side also holds a: a is a
	// stray target, left on the far side of the edge.
	const auto tree = NewickTree::parse(kTree);
	const auto refused = [&] {
		tree.reroot(Names({"a", "f", "g"}), false, false);
	};
	CHECK_THROWS_WITH(refused(), ContainsSubstring("not monophyletic"));
	CHECK_THROWS_WITH(refused(), ContainsSubstring("0 foreign tip(s)"));
	CHECK_THROWS_WITH(refused(), ContainsSubstring("1 stray tip(s)"));
	CHECK_THROWS_WITH(refused(), ContainsSubstring("'a'"));

	CheckNodes(tree.reroot(Names({"a", "f", "g"}), true, false), kOnE);
}

TEST_CASE("reroot below a binary root frees the new number the splice removes", "[NewickTree][reroot]") {
	// {f, g} root on h's edge, whose upper node is r itself: r takes the upper half (4) and the
	// number 9, then is spliced out with e, which keeps its number 4 and its name, and takes 5 + 4.
	// 9 is never seen; N still gets 10.
	const auto tree = NewickTree::parse(kTree);
	const auto out = tree.reroot(Names({"f", "g"}), false, false);
	CheckNodes(out, {
	                    {"a", 1.0, 0, 2, {}},
	                    {"b", 2.0, 1, 2, {}},
	                    {"c", 3.0, 2, 4, {0, 1}},
	                    {"d", 4.0, 3, 4, {}},
	                    {"e", 9.0, 4, 8, {2, 3}},
	                    {"f", 6.0, 5, 7, {}},
	                    {"g", 7.0, 6, 7, {}},
	                    {"h", 4.0, 7, 8, {5, 6}},
	                    {"", kNaN, 10, kRoot, {4, 7}},
	                });
}

TEST_CASE("reroot on one tip splits that tip's edge", "[NewickTree][reroot]") {
	// d's edge: e takes the upper half (2) and the number 9 and loses its name; r, reversed under
	// e and left with h, is spliced out, h taking e's old 5 on top of its 8.
	const auto tree = NewickTree::parse(kTree);
	std::vector<uint32_t> source;
	const auto out = tree.reroot(Names({"d"}), false, false, &source);
	CheckNodes(out, {
	                    {"a", 1.0, 0, 2, {}},
	                    {"b", 2.0, 1, 2, {}},
	                    {"c", 3.0, 2, 4, {0, 1}},
	                    {"d", 2.0, 3, 8, {}},
	                    {"", 2.0, 9, 8, {2, 7}},
	                    {"f", 6.0, 5, 7, {}},
	                    {"g", 7.0, 6, 7, {}},
	                    {"h", 13.0, 7, 4, {5, 6}},
	                    {"", kNaN, 10, kRoot, {3, 4}},
	                });
	CHECK(source == std::vector<uint32_t> {0, 1, 2, 3, kCreated, 5, 6, 7, kCreated});
}

TEST_CASE("reroot keeps an old root with three children", "[NewickTree][reroot]") {
	// r keeps d and e after giving up c's side, so it stays, on the upper half of c's edge, with
	// the number 5 + 1 and no name.
	const auto tree = NewickTree::parse("((a:1{0},b:2{1})c:3{2},d:4{3},e:5{4})r:0{5};");
	std::vector<uint32_t> source;
	const auto out = tree.reroot(Names({"a", "b"}), false, false, &source);
	CheckNodes(out, {
	                    {"a", 1.0, 0, 2, {}},
	                    {"b", 2.0, 1, 2, {}},
	                    {"c", 1.5, 2, 6, {0, 1}},
	                    {"d", 4.0, 3, 5, {}},
	                    {"e", 5.0, 4, 5, {}},
	                    {"", 1.5, 6, 6, {3, 4}},
	                    {"", kNaN, 7, kRoot, {2, 5}},
	                });
	CHECK(source == std::vector<uint32_t> {0, 1, 2, 3, 4, kCreated, kCreated});
}

TEST_CASE("reroot keeps a missing length missing, and sums one with a known one", "[NewickTree][reroot]") {
	// c's length is missing, so both halves are; r's splice adds e's old 5 to h's missing length,
	// counted as 0. No node has an edge id, so the new ones get none.
	const auto tree = NewickTree::parse("(((a:1,b:2)c,d:4)e:5,(f:6,g:7)h)r;");
	CheckNodes(tree.reroot(Names({"a", "b"}), false, false), {
	                                                             {"a", 1.0, std::nullopt, 2, {}},
	                                                             {"b", 2.0, std::nullopt, 2, {}},
	                                                             {"c", kNaN, std::nullopt, 8, {0, 1}},
	                                                             {"d", 4.0, std::nullopt, 4, {}},
	                                                             {"", kNaN, std::nullopt, 8, {3, 7}},
	                                                             {"f", 6.0, std::nullopt, 7, {}},
	                                                             {"g", 7.0, std::nullopt, 7, {}},
	                                                             {"h", 5.0, std::nullopt, 4, {5, 6}},
	                                                             {"", kNaN, std::nullopt, kRoot, {2, 4}},
	                                                         });
	// Both missing: the sum stays missing, as a topology-only tree should.
	const auto both = NewickTree::parse("(((a:1,b:2)c,d:4)e,(f:6,g:7)h)r;").reroot(Names({"a", "b"}), false, false);
	REQUIRE(both.num_nodes() == 9);
	CHECK(both.name(7) == "h");
	CHECK(std::isnan(both.branch_length(7)));
}

TEST_CASE("reroot numbers new edges only on a fully numbered tree", "[NewickTree][reroot]") {
	// kTree with r unnumbered: krepp wants {N} on every node or none, and a number given here would
	// not make a partly numbered tree whole, so the new edge and the new root get none.
	const auto tree = NewickTree::parse("(((a:1{0},b:2{1})c:3{2},d:4{3})e:5{4},(f:6{5},g:7{6})h:8{7})r:0;");
	auto expected = kOnC;
	expected[4].edge_id = std::nullopt;
	expected[8].edge_id = std::nullopt;
	CheckNodes(tree.reroot(Names({"a", "b"}), false, false), expected);
}

TEST_CASE("reroot numbers new edges when only the dropped nodes lack an edge id", "[NewickTree][reroot]") {
	// Reroot works on the tree from the LCA of every tip down, and drops the single-child nodes above
	// it. When only those lack edge ids, every node it returns is numbered, so the new ones are
	// numbered too: krepp wants {N} on every node or none.
	const auto chain = NewickTree::parse("((((a:1{0},b:1{1})c:1{2},(d:1{3},e:1{4})f:1{5})g:1{6})top:1);");
	CheckNodes(chain.reroot(Names({"a", "b"}), false, false), {
	                                                              {"a", 1.0, 0, 2, {}},
	                                                              {"b", 1.0, 1, 2, {}},
	                                                              {"c", 0.5, 2, 6, {0, 1}},
	                                                              {"d", 1.0, 3, 5, {}},
	                                                              {"e", 1.0, 4, 5, {}},
	                                                              {"f", 1.5, 5, 6, {3, 4}},
	                                                              {"", kNaN, 8, kRoot, {2, 5}},
	                                                          });
	// A dropped node's number is still taken: the new ones go above it.
	const auto top = NewickTree::parse("(((a:1{0},b:1{1})c:1{2},(d:1{3},e:1{4})f:1{5})g:1{6})top{9};");
	const auto out = top.reroot(Names({"a", "b"}), false, false);
	REQUIRE(out.num_nodes() == 7);
	CHECK(out.edge_id(out.root()) == 11);
}

TEST_CASE("reroot refuses new edge ids past the largest an edge id can be", "[NewickTree][reroot]") {
	// (a, b) with a fully numbered root at the top of int64: largest + 2 would wrap, giving the new
	// root an id below every other, or one already in use. Two below the top still fits.
	const auto tree_at = [](int64_t top) {
		return NewickTree::build({{0, std::nullopt, "", kNaN, top}, {1, 0, "a", 1.0, 0}, {2, 0, "b", 2.0, 1}});
	};
	constexpr int64_t kTop = std::numeric_limits<int64_t>::max();
	CHECK_THROWS_WITH(tree_at(kTop).reroot(Names({"a"}), false, false), ContainsSubstring("no room"));
	CHECK_THROWS_WITH(tree_at(kTop - 1).reroot(Names({"a"}), false, false), ContainsSubstring("no room"));
	const auto out = tree_at(kTop - 2).reroot(Names({"a"}), false, false);
	REQUIRE(out.num_nodes() == 3);
	CHECK(out.edge_id(out.root()) == kTop);
}

TEST_CASE("reroot keeps name-holders, and clears the names on the reversed path", "[NewickTree][reroot]") {
	// Holders: a=0, holder 1, b=2, holder 3, c=4, d=5, holder 6, e=7. Rooting on a's edge reverses
	// a's holder, c and e; e, left with d's holder, is spliced out. Every holder stays, each with one
	// child; only the nodes on the path lose their names (here c's), and the holder above b keeps
	// its place under c.
	const auto held = NewickTree::parse("((a:1,b:2)c:3,d:4)e;").insert_name_holders();
	std::vector<uint32_t> source;
	const auto out = held.reroot(Names({"a"}), false, false, &source);
	CheckNodes(out, {
	                    {"a", 0.5, std::nullopt, 7, {}},
	                    {"", 0.5, std::nullopt, 7, {4}},
	                    {"b", 2.0, std::nullopt, 3, {}},
	                    {"", 0.0, std::nullopt, 4, {2}},
	                    {"", 0.0, std::nullopt, 1, {3, 6}},
	                    {"d", 4.0, std::nullopt, 6, {}},
	                    {"", 3.0, std::nullopt, 4, {5}},
	                    {"", kNaN, std::nullopt, kRoot, {0, 1}},
	                });
	CHECK(source == std::vector<uint32_t> {0, kCreated, 2, 3, kCreated, 5, 6, kCreated});
}

TEST_CASE("reroot drops single-child nodes above the LCA of every tip", "[NewickTree][reroot]") {
	// f has one child, e, the LCA of every tip, which is the root for rerooting's purposes. f would
	// otherwise end up a leaf with no name, an extra tip. f's edge lies on no tip-to-tip path, so
	// dropping it changes no distance; its number (5) and e's (4) are not reused.
	const auto tree = NewickTree::parse("(((a:1{0},b:2{1})c:3{2},d:4{3})e:5{4})f:6{5};");
	std::vector<uint32_t> source;
	const auto out = tree.reroot(Names({"a", "b"}), false, false, &source);
	CheckNodes(out, {
	                    {"a", 1.0, 0, 2, {}},
	                    {"b", 2.0, 1, 2, {}},
	                    {"c", 1.5, 2, 4, {0, 1}},
	                    {"d", 5.5, 3, 4, {}},
	                    {"", kNaN, 7, kRoot, {2, 3}},
	                });
	CHECK(source == std::vector<uint32_t> {0, 1, 2, 3, kCreated});

	// {a, d} meet at e: at the root, though r is above it, so the other tips' LCA, b, chooses the
	// edge. Read literally, e's edge (to r) would hold the root, with b a foreign tip.
	const auto chain = NewickTree::parse("(((a:1,b:2)c:3,d:4)e:5)r;");
	CheckNodes(chain.reroot(Names({"a", "d"}), false, false), {
	                                                              {"a", 1.0, std::nullopt, 2, {}},
	                                                              {"b", 1.0, std::nullopt, 4, {}},
	                                                              {"", 1.0, std::nullopt, 4, {0, 3}},
	                                                              {"d", 7.0, std::nullopt, 2, {}},
	                                                              {"", kNaN, std::nullopt, kRoot, {1, 2}},
	                                                          });
}

TEST_CASE("reroot matches targets to tip names", "[NewickTree][reroot]") {
	const auto tree = NewickTree::parse(kTree);
	// A name no tip has is an error naming it, unless ignore_missing; an internal node's name is not
	// a tip's.
	CHECK_THROWS_WITH(tree.reroot(Names({"a", "b", "zz"}), false, false), ContainsSubstring("not found as tips"));
	CHECK_THROWS_WITH(tree.reroot(Names({"a", "b", "zz"}), false, false), ContainsSubstring("'zz'"));
	CHECK_THROWS_WITH(tree.reroot(Names({"c"}), false, false), ContainsSubstring("'c'"));
	CheckNodes(tree.reroot(Names({"a", "b", "zz"}), false, true), kOnC);
	CHECK_THROWS_WITH(tree.reroot(Names({"zz"}), false, true), ContainsSubstring("no tips from the requested set"));
	CHECK_THROWS_WITH(tree.reroot(Names({}), false, true), ContainsSubstring("no tips from the requested set"));
	// A tip with no name cannot be matched, and two would look like one name on two tips: refused, as
	// the other functions that match tips by name refuse it.
	CHECK_THROWS_WITH(NewickTree::parse("((,)c,(d,e)f)r;").reroot(Names({"d", "e"}), false, false),
	                  ContainsSubstring("2 tip(s) without a name"));
	CHECK_THROWS_WITH(NewickTree::parse("((a,)c,(d,e)f)r;").reroot(Names({"d", "e"}), false, false),
	                  ContainsSubstring("1 tip(s) without a name"));
	// Two tips named alike cannot be told apart, so the targets would be ambiguous.
	CHECK_THROWS_WITH(NewickTree::parse("((a:1,a:2)c:3,d:4)e;").reroot(Names({"d"}), false, false),
	                  ContainsSubstring("'a' is on 2 tips"));
}

namespace {

uint32_t Lca(const NewickTree &tree, const std::vector<uint32_t> &nodes) {
	std::vector<uint32_t> path;
	for (uint32_t v = nodes.front(); v != kRoot; v = tree.parent(v)) {
		path.push_back(v);
	}
	std::reverse(path.begin(), path.end()); // root first
	size_t depth = path.size();
	for (const uint32_t node : nodes) {
		std::unordered_set<uint32_t> above;
		for (uint32_t v = node; v != kRoot; v = tree.parent(v)) {
			above.insert(v);
		}
		size_t d = 0;
		while (d < depth && above.count(path[d])) {
			d++;
		}
		depth = d;
	}
	return path[depth - 1];
}

std::vector<uint32_t> TipsBelow(const NewickTree &tree, uint32_t node) {
	std::vector<uint32_t> out;
	std::vector<uint32_t> stack = {node};
	while (!stack.empty()) {
		const uint32_t v = stack.back();
		stack.pop_back();
		if (tree.is_tip(v)) {
			out.push_back(v);
		}
		for (const uint32_t c : tree.children(v)) {
			stack.push_back(c);
		}
	}
	return out;
}

// The root's own length is no edge's, whatever it holds.
double RootDistance(const NewickTree &tree, uint32_t v) {
	double d = 0.0;
	for (; tree.parent(v) != kRoot; v = tree.parent(v)) {
		d += tree.branch_length(v);
	}
	return d;
}

double TipDistance(const NewickTree &tree, uint32_t a, uint32_t b) {
	return RootDistance(tree, a) + RootDistance(tree, b) - 2.0 * RootDistance(tree, Lca(tree, {a, b}));
}

std::map<std::string, uint32_t> TipsByName(const NewickTree &tree) {
	std::map<std::string, uint32_t> out;
	for (uint32_t v = 0; v < tree.num_nodes(); v++) {
		if (tree.is_tip(v)) {
			out.emplace(tree.name(v), v);
		}
	}
	return out;
}

// The tree's nontrivial unrooted splits, each as the tips on the side without the first tip by
// name, in name order.
std::set<std::vector<bool>> Splits(const NewickTree &tree) {
	const auto tips = TipsByName(tree);
	std::map<uint32_t, size_t> position;
	for (const auto &tip : tips) {
		position.emplace(tip.second, position.size());
	}
	std::set<std::vector<bool>> out;
	for (uint32_t v = 0; v < tree.num_nodes(); v++) {
		if (v == tree.root()) {
			continue;
		}
		std::vector<bool> side(tips.size(), false);
		size_t count = 0;
		for (const uint32_t tip : TipsBelow(tree, v)) {
			side[position.at(tip)] = true;
			count++;
		}
		if (side[0]) {
			side.flip();
			count = tips.size() - count;
		}
		if (count > 1 && count < tips.size() - 1) {
			out.insert(side);
		}
	}
	return out;
}

double Half(double length) {
	return length / 2.0;
}

double Sum(double a, double b) {
	if (std::isnan(a) && std::isnan(b)) {
		return kNaN;
	}
	return (std::isnan(a) ? 0.0 : a) + (std::isnan(b) ? 0.0 : b);
}

// Reroot one random tree on one target set, and check the result against the rules, computed here
// directly from the input, and against the invariants, which hold whatever the rules.
void CheckReroot(const NewickTree &tree, const std::vector<uint32_t> &target_tips) {
	const uint32_t n = static_cast<uint32_t>(tree.num_nodes());
	std::vector<uint32_t> all_tips;
	for (uint32_t v = 0; v < n; v++) {
		if (tree.is_tip(v)) {
			all_tips.push_back(v);
		}
	}
	const std::set<uint32_t> targets(target_tips.begin(), target_tips.end());
	std::unordered_set<std::string> names;
	std::vector<uint32_t> others;
	for (const uint32_t tip : all_tips) {
		if (targets.count(tip)) {
			names.insert(tree.name(tip));
		} else {
			others.push_back(tip);
		}
	}

	// The edge: above the targets' LCA, or the other tips' when that is the root.
	const uint32_t root = Lca(tree, all_tips);
	uint32_t edge = Lca(tree, target_tips);
	std::set<uint32_t> side;
	if (edge != root) {
		const auto below = TipsBelow(tree, edge);
		side.insert(below.begin(), below.end());
	} else {
		edge = Lca(tree, others);
		if (edge == root) {
			CHECK_THROWS_WITH(tree.reroot(names, true, false), ContainsSubstring("both the root"));
			return;
		}
		side.insert(all_tips.begin(), all_tips.end());
		for (const uint32_t tip : TipsBelow(tree, edge)) {
			side.erase(tip);
		}
	}
	if (side != targets) {
		CHECK_THROWS_WITH(tree.reroot(names, false, false), ContainsSubstring("not monophyletic"));
	}

	std::vector<uint32_t> source;
	const auto out = tree.reroot(names, true, false, &source);

	// The path from the edge's upper node to the root; above the root, the dropped chain.
	std::vector<uint32_t> path;
	for (uint32_t v = tree.parent(edge); v != tree.parent(root); v = tree.parent(v)) {
		path.push_back(v);
	}
	const std::set<uint32_t> on_path(path.begin(), path.end());
	std::set<uint32_t> removed;
	for (uint32_t v = tree.parent(root); v != kRoot; v = tree.parent(v)) {
		removed.insert(v);
	}
	// New edge ids when every node from the root down has one: the dropped nodes above it do not
	// count, though their numbers are still taken.
	bool fully_numbered = true;
	for (uint32_t v = 0; v < n; v++) {
		if (!removed.count(v) && !tree.edge_id(v)) {
			fully_numbered = false;
		}
	}
	const bool spliced = tree.children(root).size() == 2;
	uint32_t spliced_into = kRoot; // the old root's other child, which takes its place
	if (spliced) {
		removed.insert(root);
		const uint32_t gone = path.size() == 1 ? edge : path[path.size() - 2];
		for (const uint32_t c : tree.children(root)) {
			if (c != gone) {
				spliced_into = c;
			}
		}
	}

	// Numbering: the input's nodes in their order, less those removed, then the new root.
	std::vector<uint32_t> kept;
	std::vector<uint32_t> out_of(n, kCreated);
	for (uint32_t v = 0; v < n; v++) {
		if (!removed.count(v)) {
			out_of[v] = static_cast<uint32_t>(kept.size());
			kept.push_back(v);
		}
	}
	const uint32_t new_root = static_cast<uint32_t>(kept.size());
	REQUIRE(out.num_nodes() == kept.size() + 1);
	REQUIRE(source.size() == out.num_nodes());
	CHECK(out.root() == new_root);

	int64_t largest = 0;
	for (uint32_t v = 0; v < n; v++) {
		largest = std::max(largest, tree.edge_id(v).value_or(0));
	}
	const auto added = [&](int64_t k) {
		return fully_numbered ? std::optional<int64_t>(largest + k) : std::nullopt;
	};

	std::vector<uint32_t> expected_parent(out.num_nodes(), kRoot);
	for (const uint32_t v : kept) {
		const uint32_t j = out_of[v];
		INFO("input node " << v << ", output node " << j);
		uint32_t parent;
		double length;
		std::optional<int64_t> edge_id;
		if (v == edge) {
			parent = new_root;
			length = Half(tree.branch_length(v));
			edge_id = tree.edge_id(v);
		} else if (v == path.front()) {
			parent = new_root;
			length = Half(tree.branch_length(edge));
			edge_id = added(1);
		} else if (on_path.count(v)) {
			const uint32_t below = *(std::find(path.begin(), path.end(), v) - 1);
			parent = out_of[below];
			length = tree.branch_length(below);
			edge_id = tree.edge_id(below);
		} else if (v == spliced_into) {
			if (path.size() == 1) {
				parent = new_root;
				length = Sum(tree.branch_length(v), Half(tree.branch_length(edge)));
			} else {
				const uint32_t above = path[path.size() - 2];
				parent = out_of[above];
				length = Sum(tree.branch_length(v), tree.branch_length(above));
			}
			edge_id = tree.edge_id(v);
		} else {
			parent = out_of[tree.parent(v)];
			length = tree.branch_length(v);
			edge_id = tree.edge_id(v);
		}
		expected_parent[j] = parent;
		CHECK(out.parent(j) == parent);
		CHECK(SameLength(out.branch_length(j), length));
		CHECK(out.edge_id(j) == edge_id);
		CHECK(out.name(j) == (on_path.count(v) ? std::string() : tree.name(v)));
		CHECK(source[j] == (on_path.count(v) ? kCreated : v));
	}
	CHECK(out.name(new_root).empty());
	CHECK(std::isnan(out.branch_length(new_root)));
	CHECK(out.edge_id(new_root) == added(2));
	CHECK(source[new_root] == kCreated);
	for (uint32_t j = 0; j < out.num_nodes(); j++) {
		std::vector<uint32_t> children;
		for (uint32_t c = 0; c < out.num_nodes(); c++) {
			if (expected_parent[c] == j) {
				children.push_back(c);
			}
		}
		CHECK(out.children(j) == children);
	}

	// The invariants. The tips are the input's, and so are the lengths of the paths between them.
	const auto tips_in = TipsByName(tree);
	const auto tips_out = TipsByName(out);
	REQUIRE(tips_out.size() == tips_in.size());
	std::vector<std::string> tip_names;
	for (const auto &tip : tips_in) {
		REQUIRE(tips_out.count(tip.first));
		tip_names.push_back(tip.first);
	}
	const size_t step = std::max<size_t>(1, tip_names.size() / 25);
	for (size_t i = 0; i < tip_names.size(); i += step) {
		for (size_t k = i + 1; k < tip_names.size(); k++) {
			const double before = TipDistance(tree, tips_in.at(tip_names[i]), tips_in.at(tip_names[k]));
			const double after = TipDistance(out, tips_out.at(tip_names[i]), tips_out.at(tip_names[k]));
			INFO(tip_names[i] << " to " << tip_names[k]);
			CHECK(std::abs(before - after) <= 1e-9 * (1.0 + std::abs(before)));
		}
	}
	// The unrooted splits are the input's.
	CHECK(Splits(out) == Splits(tree));
	// The targets are one side of the new root's split, when they were a clade.
	if (side == targets) {
		bool found = false;
		for (const uint32_t c : out.children(new_root)) {
			std::set<std::string> below;
			for (const uint32_t tip : TipsBelow(out, c)) {
				below.insert(out.name(tip));
			}
			found = found || below == std::set<std::string>(names.begin(), names.end());
		}
		CHECK(found);
	}
	// A fully numbered tree stays fully numbered, each number once.
	if (fully_numbered) {
		std::set<int64_t> seen;
		for (uint32_t j = 0; j < out.num_nodes(); j++) {
			REQUIRE(out.edge_id(j).has_value());
			CHECK(seen.insert(*out.edge_id(j)).second);
		}
	}
}

} // namespace

TEST_CASE("reroot on random trees", "[NewickTree][reroot]") {
	for (uint32_t seed : {1u, 2u, 3u, 4u, 5u, 6u, 7u, 8u}) {
		std::mt19937 rng(seed);
		for (uint32_t n : {3u, 7u, 40u, 200u}) {
			const auto arrays = miint::test::random_tree(rng, n, seed % 2 == 0);
			// Odd seeds number every node; even seeds leave every third without a number.
			const bool number_all = seed % 2 == 1;
			std::vector<NodeInput> rows;
			for (uint32_t v = 0; v < n; v++) {
				std::optional<int64_t> parent;
				if (arrays.parent[v] != miint::test::kNoParent) {
					parent = arrays.parent[v];
				}
				std::optional<int64_t> edge_id;
				if (number_all || v % 3 != 0) {
					edge_id = 1000 + v;
				}
				rows.push_back({v, parent, "n" + std::to_string(v), arrays.length[v], edge_id});
			}
			const auto tree = NewickTree::build(rows);
			std::vector<uint32_t> tips;
			for (uint32_t v = 0; v < n; v++) {
				if (tree.is_tip(v)) {
					tips.push_back(v);
				}
			}
			if (tips.size() < 2) {
				continue;
			}

			// A clade, its complement, a random set and one tip; most random sets are no clade, so
			// they exercise allow_nonmonophyletic, and complements often span the root.
			std::vector<std::vector<uint32_t>> target_sets;
			const uint32_t all = Lca(tree, tips);
			std::vector<uint32_t> below_all;
			for (uint32_t v = 0; v < n; v++) {
				if (v != all && Lca(tree, {v, all}) == all) {
					below_all.push_back(v);
				}
			}
			const uint32_t clade_root = below_all[std::uniform_int_distribution<size_t>(0, below_all.size() - 1)(rng)];
			const auto clade = TipsBelow(tree, clade_root);
			target_sets.push_back(clade);
			std::vector<uint32_t> complement;
			for (const uint32_t tip : tips) {
				if (std::find(clade.begin(), clade.end(), tip) == clade.end()) {
					complement.push_back(tip);
				}
			}
			target_sets.push_back(complement);
			std::vector<uint32_t> random;
			for (const uint32_t tip : tips) {
				if (rng() % 2) {
					random.push_back(tip);
				}
			}
			if (!random.empty() && random.size() < tips.size()) {
				target_sets.push_back(random);
			}
			target_sets.push_back({tips[std::uniform_int_distribution<size_t>(0, tips.size() - 1)(rng)]});

			for (size_t s = 0; s < target_sets.size(); s++) {
				INFO("seed " << seed << ", n " << n << ", target set " << s);
				CheckReroot(tree, target_sets[s]);
			}
		}
	}
}
