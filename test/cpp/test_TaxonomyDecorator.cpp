#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "TaxonomyDecorator.hpp"
#include "TaxonomyStore.hpp"
#include "TreeIndex.hpp"
#include "taxonomy_decorator_fixtures.hpp"

#include <algorithm>
#include <cmath>
#include <compare>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

using namespace miint;
using namespace miint::test;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinRel;

namespace {
enum Rank : size_t { kDomain, kPhylum, kClass, kOrder, kFamily, kGenus, kSpecies, kStrain };

// A hand-built tree, numbered out of preorder so that a node id read as a preorder position,
// or the reverse, gives wrong counts:
//
//   root(3) +-- n1(7) +-- t4(1)  A: D1; P1; C1
//           |         +-- t5(6)  B: D1; P1; C2; O1
//           +-- n2(0) --- n3(8) +-- t6(2)  C: D1; P2; C3
//               (one child)     +-- t7(4)  D: D1 only, so cleaning wipes it (no phylum)
//                               +-- t8(5)  no row
//   Row E (D1; P3) is on no tip.
constexpr uint32_t kRoot = 3, kN1 = 7, kN2 = 0, kN3 = 8, kT4 = 1, kT5 = 6, kT6 = 2, kT7 = 4, kT8 = 5;
constexpr uint32_t kNodes = 9;

TaxonomyRow Row(std::string id, std::initializer_list<std::string> names) {
	TaxonomyRow row {std::move(id), {}};
	size_t i = 0;
	for (const auto &name : names) {
		row.ranks[i++] = name;
	}
	return row;
}

TaxonomyStore HandStore() {
	return TaxonomyStore({Row("A", {"D1", "P1", "C1"}), Row("B", {"D1", "P1", "C2", "O1"}),
	                      Row("C", {"D1", "P2", "C3"}), Row("D", {"D1"}), Row("E", {"D1", "P3"})});
}

TreeIndex HandTree() {
	std::vector<uint32_t> parent(kNodes);
	parent[kRoot] = kNoParent;
	parent[kN1] = kRoot;
	parent[kN2] = kRoot;
	parent[kN3] = kN2;
	parent[kT4] = kN1;
	parent[kT5] = kN1;
	parent[kT6] = kN3;
	parent[kT7] = kN3;
	parent[kT8] = kN3;
	return TreeIndex::Build(parent, std::vector<double>(kNodes, 1.0));
}

std::vector<std::optional<size_t>> HandRows() {
	std::vector<std::optional<size_t>> rows(kNodes);
	rows[kT4] = 0;
	rows[kT5] = 1;
	rows[kT6] = 2;
	rows[kT7] = 3;
	return rows;
}

// Per-node values, from (node, value) pairs; unlisted nodes are 0.
std::vector<uint32_t> ByNode(std::initializer_list<std::pair<uint32_t, uint32_t>> values) {
	std::vector<uint32_t> out(kNodes, 0);
	for (const auto &[node, value] : values) {
		out[node] = value;
	}
	return out;
}

template <class F>
std::vector<uint32_t> Observed(F f) {
	std::vector<uint32_t> out(kNodes);
	for (uint32_t v = 0; v < kNodes; v++) {
		out[v] = f(v);
	}
	return out;
}

std::string ErrorOf(const std::vector<std::optional<size_t>> &rows) {
	auto store = HandStore();
	try {
		CladeCountIndex index(HandTree(), store, rows);
	} catch (const std::invalid_argument &e) {
		return e.what();
	}
	return "";
}

int Sign(std::strong_ordering o) {
	return o == std::strong_ordering::less ? -1 : o == std::strong_ordering::greater ? 1 : 0;
}
} // namespace

// Precision is c / InformativeTipCount and score ties are broken by TipCount, so the two must differ in
// exactly one way: a tip with no row, or one whose lineage cleaning wiped, is a tip but not an
// informative one. Counts must also follow the tree through a one-child node and a
// three-child node.
TEST_CASE("CladeCountIndex counts a hand-built tree", "[taxonomy_decorator]") {
	auto store = HandStore();
	REQUIRE_FALSE(store.IsInformative(3));
	const NameId d1 = store.Name(0, kDomain), p1 = store.Name(0, kPhylum), p2 = store.Name(2, kPhylum);
	const NameId c1 = store.Name(0, kClass), c2 = store.Name(1, kClass), c3 = store.Name(2, kClass);
	const NameId o1 = store.Name(1, kOrder);
	REQUIRE(store.NameText(kPhylum, p2) == "P2");
	REQUIRE(store.NameText(kClass, c3) == "C3");

	CladeCountIndex index(HandTree(), store, HandRows());
	REQUIRE(index.Tree().size() == kNodes);

	CHECK(Observed([&](uint32_t v) { return index.TipCount(v); }) ==
	      ByNode({{kRoot, 5}, {kN1, 2}, {kN2, 3}, {kN3, 3}, {kT4, 1}, {kT5, 1}, {kT6, 1}, {kT7, 1}, {kT8, 1}}));
	CHECK(Observed([&](uint32_t v) { return index.InformativeTipCount(v); }) ==
	      ByNode({{kRoot, 3}, {kN1, 2}, {kN2, 1}, {kN3, 1}, {kT4, 1}, {kT5, 1}, {kT6, 1}}));

	CHECK(Observed([&](uint32_t v) { return index.CladeCount(v, kDomain, d1); }) ==
	      ByNode({{kRoot, 3}, {kN1, 2}, {kN2, 1}, {kN3, 1}, {kT4, 1}, {kT5, 1}, {kT6, 1}}));
	CHECK(Observed([&](uint32_t v) { return index.CladeCount(v, kPhylum, p1); }) ==
	      ByNode({{kRoot, 2}, {kN1, 2}, {kT4, 1}, {kT5, 1}}));
	CHECK(Observed([&](uint32_t v) { return index.CladeCount(v, kPhylum, p2); }) ==
	      ByNode({{kRoot, 1}, {kN2, 1}, {kN3, 1}, {kT6, 1}}));
	CHECK(Observed([&](uint32_t v) { return index.CladeCount(v, kClass, c1); }) ==
	      ByNode({{kRoot, 1}, {kN1, 1}, {kT4, 1}}));
	CHECK(Observed([&](uint32_t v) { return index.CladeCount(v, kClass, c2); }) ==
	      ByNode({{kRoot, 1}, {kN1, 1}, {kT5, 1}}));
	CHECK(Observed([&](uint32_t v) { return index.CladeCount(v, kClass, c3); }) ==
	      ByNode({{kRoot, 1}, {kN2, 1}, {kN3, 1}, {kT6, 1}}));
	CHECK(Observed([&](uint32_t v) { return index.CladeCount(v, kOrder, o1); }) ==
	      ByNode({{kRoot, 1}, {kN1, 1}, {kT5, 1}}));

	CHECK(index.Total(kPhylum, p1) == 2);
	CHECK(index.Total(kPhylum, p2) == 1);
	CHECK(index.Total(kClass, c1) == 1);
	CHECK(index.Total(kOrder, o1) == 1);
}

// Total is the denominator of recall, so it counts the tree's informative tips, not the
// store's rows: D1 is on five rows, but one sits on no tip and one was wiped, so its total is
// 3. A name only on rows that no tip carries (P3) counts nowhere.
TEST_CASE("CladeCountIndex totals count the tree's tips, not the taxonomy's rows", "[taxonomy_decorator]") {
	auto store = HandStore();
	const NameId d1 = store.Name(0, kDomain), p3 = store.Name(4, kPhylum);
	REQUIRE(store.NameText(kPhylum, p3) == "P3");
	CladeCountIndex index(HandTree(), store, HandRows());

	CHECK(index.Total(kDomain, d1) == 3);
	CHECK(index.Total(kPhylum, p3) == 0);
	CHECK(Observed([&](uint32_t v) { return index.CladeCount(v, kPhylum, p3); }) == ByNode({}));
}

// A row is a tip's taxonomy: one on an internal node, or one that does not exist, is a caller
// bug that would otherwise be counted silently or read out of bounds.
TEST_CASE("CladeCountIndex rejects a bad row mapping", "[taxonomy_decorator]") {
	auto rows = HandRows();
	rows.pop_back();
	auto message = ErrorOf(rows);
	CHECK_THAT(message, ContainsSubstring("8 entries"));
	CHECK_THAT(message, ContainsSubstring("9 nodes"));

	rows = HandRows();
	rows[kN1] = 0;
	CHECK_THAT(ErrorOf(rows), ContainsSubstring("node 7 is not a tip"));

	rows = HandRows();
	rows[kT8] = 99;
	message = ErrorOf(rows);
	CHECK_THAT(message, ContainsSubstring("row 99"));
	CHECK_THAT(message, ContainsSubstring("5 rows"));

	// The boundaries: one entry too many, and the first row past the end.
	rows = HandRows();
	rows.push_back(std::nullopt);
	message = ErrorOf(rows);
	CHECK_THAT(message, ContainsSubstring("10 entries"));
	CHECK_THAT(message, ContainsSubstring("9 nodes"));

	rows = HandRows();
	rows[kT8] = 5;
	message = ErrorOf(rows);
	CHECK_THAT(message, ContainsSubstring("row 5,"));
	CHECK_THAT(message, ContainsSubstring("5 rows"));
}

// Pinned here (the rule itself is documented at F1Score::Threshold): a clade holding exactly
// half of an even total is eligible, min_count matters only for small totals, and 0 is
// rejected.
TEST_CASE("F1Score::Threshold is max(min_count, ceil(total/2))", "[taxonomy_decorator]") {
	struct Case {
		uint32_t total, min_count, expected;
	};
	const Case cases[] = {{0, 1, 1}, {0, 2, 2}, {1, 1, 1}, {1, 2, 2}, {2, 1, 1}, {2, 2, 2},  {3, 1, 2},
	                      {3, 2, 2}, {4, 1, 2}, {4, 2, 2}, {5, 1, 3}, {5, 2, 3}, {10, 2, 5}, {11, 2, 6}};
	for (const auto &c : cases) {
		INFO("total " << c.total << ", min_count " << c.min_count);
		CHECK(F1Score::Threshold(c.total, c.min_count) == c.expected);
	}
	// The largest total a tree can have; ceil must not overflow.
	CHECK(F1Score::Threshold(F1Score::kMaxTips, 2) == F1Score::kMaxTips / 2);
	CHECK_THROWS_AS(F1Score::Threshold(4, 0), std::invalid_argument);
}

// A name is assigned to its best-scoring node, so Compare must order exactly: equal rationals
// tie, and values doubles cannot tell apart are still ordered.
TEST_CASE("F1Score::Compare orders scores by F1, exactly", "[taxonomy_decorator]") {
	// Same c, fewer tips below: higher precision wins.
	CHECK(Sign(F1Score::Compare(3, 4, 3, 6, 4)) == 1);
	CHECK(Sign(F1Score::Compare(3, 6, 3, 4, 4)) == -1);
	// More of the name but much less precise: 8/12 against 6/7.
	CHECK(Sign(F1Score::Compare(4, 8, 3, 3, 4)) == -1);
	// Different (c, m), equal F1: 4/6 and 6/9. A divergence from tax2tree, whose doubles rank
	// the first higher (see F1Score).
	CHECK(Sign(F1Score::Compare(2, 2, 3, 5, 4)) == 0);
	CHECK(Sign(F1Score::Compare(3, 5, 2, 2, 4)) == 0);

	// At the tip cap the cross products reach 2^63 and must not overflow.
	constexpr uint32_t kCap = F1Score::kMaxTips;
	CHECK(Sign(F1Score::Compare(kCap, kCap, kCap, kCap, kCap)) == 0);
	CHECK(Sign(F1Score::Compare(kCap, kCap, kCap - 1, kCap, kCap)) == 1);
	// Cross products c1(total+m2) = 7794523695057664824 and c2(total+m1) = 7794523695057664825:
	// (c1, m1)'s cross product is lower by one, so its F1 is lower, yet the two F1 values are the
	// same double: only exact integer arithmetic orders them.
	const uint32_t c1 = 1839998538, m1 = 2139392963, c2 = 1818229075, m2 = 2088673900;
	REQUIRE(F1Score::ScoreForReport(c1, m1, kCap) == F1Score::ScoreForReport(c2, m2, kCap));
	CHECK(Sign(F1Score::Compare(c1, m1, c2, m2, kCap)) == -1);
	CHECK(Sign(F1Score::Compare(c2, m2, c1, m1, kCap)) == 1);
}

// ScoreForReport is what a user reads beside an assigned name, so it must be F1 itself.
TEST_CASE("F1Score::ScoreForReport is 2c/(total+m)", "[taxonomy_decorator]") {
	CHECK_THAT(F1Score::ScoreForReport(3, 4, 4), WithinRel(0.75, 1e-15));
	CHECK_THAT(F1Score::ScoreForReport(2, 2, 4), WithinRel(2.0 / 3.0, 1e-15));
	CHECK_THAT(F1Score::ScoreForReport(1, 1, 1), WithinRel(1.0, 1e-15));
}

// Decoration reads every count from this index, so each must equal the count found by walking
// up from every tip, on trees with chains, multifurcations, tips with no row or a wiped one, and
// names down to strain.
TEST_CASE("CladeCountIndex matches counts made by walking up from every tip", "[taxonomy_decorator]") {
	std::mt19937 rng(20261116);
	for (int trial = 0; trial < 300; trial++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 40)(rng);
		const auto c = random_taxonomy_case(rng, n);
		TaxonomyStore store(c.rows);
		const auto naive = naive_counts(c, store);
		const auto index = build_index(c, store);
		const uint32_t root = root_of(c.tree);
		INFO("trial " << trial << ", " << n << " nodes");
		for (uint32_t v = 0; v < n; v++) {
			INFO("node " << v);
			REQUIRE(index.TipCount(v) == naive.tip_count[v]);
			REQUIRE(index.InformativeTipCount(v) == naive.informative_tip_count[v]);
			if (v != root) {
				REQUIRE(index.InformativeTipCount(c.tree.parent[v]) >= index.InformativeTipCount(v));
			}
			for (size_t r = 0; r < kRanks; r++) {
				for (NameId name = 0; name < store.NameCount(r); name++) {
					REQUIRE(index.CladeCount(v, r, name) == naive.clade[r][name][v]);
				}
			}
		}
		for (size_t r = 0; r < kRanks; r++) {
			for (NameId name = 0; name < store.NameCount(r); name++) {
				REQUIRE(index.Total(r, name) == naive.Total(r, name, root));
			}
		}
	}
}

// Decoration searches at most two root paths for a name's lowest eligible nodes, which part 1
// of F1Score's contract makes sound. This checks that contract on the index's counts.
TEST_CASE("CladeCountIndex eligible nodes are closed upward with at most two lowest", "[taxonomy_decorator]") {
	std::mt19937 rng(20261117);
	bool saw_two = false;
	for (int trial = 0; trial < 300; trial++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 40)(rng);
		const auto c = random_taxonomy_case(rng, n);
		TaxonomyStore store(c.rows);
		const auto index = build_index(c, store);
		INFO("trial " << trial << ", " << n << " nodes");
		for (uint32_t min_count = 1; min_count <= 3; min_count++) {
			for (size_t r = 0; r < kRanks; r++) {
				for (NameId name = 0; name < store.NameCount(r); name++) {
					const uint32_t total = index.Total(r, name);
					const uint32_t threshold = F1Score::Threshold(total, min_count);
					auto eligible = [&](uint32_t v) {
						return index.CladeCount(v, r, name) >= threshold;
					};
					// A lowest eligible node: one with no eligible child.
					std::vector<bool> has_eligible_child(n, false);
					for (uint32_t v = 0; v < n; v++) {
						if (eligible(v) && c.tree.parent[v] != kNoParent) {
							REQUIRE(eligible(c.tree.parent[v]));
							has_eligible_child[c.tree.parent[v]] = true;
						}
					}
					std::vector<uint32_t> lowest;
					for (uint32_t v = 0; v < n; v++) {
						if (eligible(v) && !has_eligible_child[v]) {
							lowest.push_back(v);
						}
					}
					INFO("min_count " << min_count << ", rank " << r << ", name " << name << ", total " << total);
					REQUIRE(lowest.size() <= 2);
					if (lowest.size() == 2) {
						saw_two = true;
						REQUIRE(total % 2 == 0);
						CHECK(index.CladeCount(lowest[0], r, name) == total / 2);
						CHECK(index.CladeCount(lowest[1], r, name) == total / 2);
					}
				}
			}
		}
	}
	// The 50/50 case must actually occur, or this test proves nothing about it.
	CHECK(saw_two);
}

// Compare's integer formula, against F1 reduced to lowest terms: equal reduced fractions must
// tie, and every other pair must be ordered as the fractions are.
TEST_CASE("F1Score::Compare agrees with exact fractions", "[taxonomy_decorator]") {
	std::mt19937 rng(20261118);
	bool saw_tie = false, saw_less = false, saw_greater = false;
	auto random_score = [&](uint32_t total) {
		const uint32_t c = std::uniform_int_distribution<uint32_t>(1, total)(rng);
		const uint32_t m = std::uniform_int_distribution<uint32_t>(c, 40)(rng);
		return std::pair<uint32_t, uint32_t>(c, m);
	};
	for (int trial = 0; trial < 20000; trial++) {
		const uint32_t total = std::uniform_int_distribution<uint32_t>(1, 30)(rng);
		const auto [c1, m1] = random_score(total);
		const auto [c2, m2] = random_score(total);
		const uint64_t n1 = 2 * c1, d1 = total + m1, g1 = std::gcd(n1, d1);
		const uint64_t n2 = 2 * c2, d2 = total + m2, g2 = std::gcd(n2, d2);
		int expected;
		if (n1 / g1 == n2 / g2 && d1 / g1 == d2 / g2) {
			expected = 0;
		} else {
			const long double f1 = static_cast<long double>(n1) / d1, f2 = static_cast<long double>(n2) / d2;
			expected = f1 < f2 ? -1 : 1;
		}
		saw_tie |= expected == 0 && (c1 != c2 || m1 != m2);
		saw_less |= expected < 0;
		saw_greater |= expected > 0;
		INFO("(" << c1 << ", " << m1 << ") vs (" << c2 << ", " << m2 << "), total " << total);
		REQUIRE(Sign(F1Score::Compare(c1, m1, c2, m2, total)) == expected);
	}
	CHECK(saw_tie);
	CHECK(saw_less);
	CHECK(saw_greater);
}

// LowestEligibleNodes walks up from a name's middle tip in preorder, so it needs each name's
// tips by preorder position and the node at a position.
TEST_CASE("CladeCountIndex lists a hand-built tree's names in preorder", "[taxonomy_decorator]") {
	auto store = HandStore();
	const NameId d1 = store.Name(0, kDomain), p1 = store.Name(0, kPhylum), p2 = store.Name(2, kPhylum);
	const NameId p3 = store.Name(4, kPhylum);
	CladeCountIndex index(HandTree(), store, HandRows());

	// Children are visited in ascending index, so n2(0) comes before n1(7).
	std::vector<uint32_t> node_at(kNodes);
	for (uint32_t p = 0; p < kNodes; p++) {
		node_at[p] = index.NodeAtPreorder(p);
	}
	CHECK(node_at == std::vector<uint32_t> {kRoot, kN2, kN3, kT6, kT7, kT8, kN1, kT4, kT5});

	auto occurrences = [&](size_t rank, NameId name) {
		const auto occ = index.Occurrences(rank, name);
		return std::vector<uint32_t>(occ.begin(), occ.end());
	};
	// t6, t4 and t5 are at positions 3, 7 and 8. The wiped t7 and the rowless t8 carry nothing.
	CHECK(occurrences(kDomain, d1) == std::vector<uint32_t> {3, 7, 8});
	CHECK(occurrences(kPhylum, p1) == std::vector<uint32_t> {7, 8});
	CHECK(occurrences(kPhylum, p2) == std::vector<uint32_t> {3});
	CHECK(occurrences(kPhylum, p3).empty());

	// Every name in the store has an id, including P3, which is on no tip.
	CHECK(index.NameCount(kDomain) == 1);
	CHECK(index.NameCount(kPhylum) == 3);
	CHECK(index.NameCount(kClass) == 3);
	CHECK(index.NameCount(kOrder) == 1);
	CHECK(index.NameCount(kStrainRank) == 0);
}

// The same on random trees: each name's list must be exactly the informative tips carrying it,
// strictly ascending.
TEST_CASE("CladeCountIndex lists each name's tips in preorder", "[taxonomy_decorator]") {
	std::mt19937 rng(20261119);
	for (int trial = 0; trial < 300; trial++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 40)(rng);
		const auto c = random_taxonomy_case(rng, n);
		TaxonomyStore store(c.rows);
		const auto naive = naive_counts(c, store);
		const auto index = build_index(c, store);
		const uint32_t root = root_of(c.tree);
		INFO("trial " << trial << ", " << n << " nodes");
		for (uint32_t v = 0; v < n; v++) {
			REQUIRE(index.NodeAtPreorder(index.Tree().pre(v)) == v);
		}
		for (size_t r = 0; r < kRanks; r++) {
			REQUIRE(index.NameCount(r) == store.NameCount(r));
			for (NameId name = 0; name < store.NameCount(r); name++) {
				INFO("rank " << r << ", name " << name);
				const auto occ = index.Occurrences(r, name);
				REQUIRE(occ.size() == naive.Total(r, name, root));
				REQUIRE(std::adjacent_find(occ.begin(), occ.end(), std::greater_equal<>()) == occ.end());
				for (uint32_t p : occ) {
					const uint32_t v = index.NodeAtPreorder(p);
					REQUIRE(index.Tree().is_tip(v));
					REQUIRE(naive.clade[r][name][v] == 1);
				}
			}
		}
	}
}

namespace {
// An index over a tree given by parent pointers, where each listed tip carries its lineage
// (domain first) and every other tip carries no row.
struct HandCase {
	TaxonomyStore store;
	CladeCountIndex index;

	NameId Name(size_t rank, std::string_view text) const {
		for (NameId k = 0; k < store.NameCount(rank); k++) {
			if (store.NameText(rank, k) == text) {
				return k;
			}
		}
		throw std::logic_error("HandCase: no name " + std::string(text));
	}
};

using Lineages = std::vector<std::pair<uint32_t, std::vector<std::string>>>;

HandCase MakeCase(const std::vector<uint32_t> &parent, const Lineages &lineage_of) {
	std::vector<TaxonomyRow> rows;
	std::vector<std::optional<size_t>> row_of_node(parent.size());
	for (const auto &[tip, lineage] : lineage_of) {
		TaxonomyRow row {"T" + std::to_string(tip), {}};
		std::copy(lineage.begin(), lineage.end(), row.ranks.begin());
		row_of_node[tip] = rows.size();
		rows.push_back(std::move(row));
	}
	TaxonomyStore store(rows);
	CladeCountIndex index(TreeIndex::Build(parent, std::vector<double>(parent.size(), 1.0)), store, row_of_node);
	return {std::move(store), std::move(index)};
}

// Gives each of `tips` the lineage `lineage`.
void Add(Lineages &lineages, const std::vector<std::string> &lineage, std::initializer_list<uint32_t> tips) {
	for (uint32_t tip : tips) {
		lineages.push_back({tip, lineage});
	}
}

// Each of `tips` carries the lineage (D1; N), so N is a phylum.
Lineages WithN(std::initializer_list<uint32_t> tips) {
	Lineages out;
	Add(out, {"D1", "N"}, tips);
	return out;
}

std::vector<uint32_t> LowestOf(const HandCase &c, std::string_view phylum, uint32_t min_count) {
	const NameId name = c.Name(kPhylum, phylum);
	return LowestEligibleNodes(c.index, kPhylum, name, F1Score::Threshold(c.index.Total(kPhylum, name), min_count));
}
} // namespace

// Only a middle tip of a name, in preorder, is sure to lie below a lowest eligible node; every
// eligible ancestor of another tip can be above one. Here a walk up from the name's first tip,
// a, stops at the root, yet B holds 9 of the 10 and is eligible below it. A name found only at
// the root would be assigned to the wrong node. The mirror puts a last, against a walk up from
// the last tip.
TEST_CASE("LowestEligibleNodes finds a clade below the first tip's eligible ancestor", "[taxonomy_decorator]") {
	// root(0) +-- a(1)
	//         +-- B(2) --- tips 3..11
	std::vector<uint32_t> parent(12, 2);
	parent[0] = kNoParent;
	parent[1] = 0;
	parent[2] = 0;
	auto first = MakeCase(parent, WithN({1, 3, 4, 5, 6, 7, 8, 9, 10, 11}));
	REQUIRE(first.index.Total(kPhylum, first.Name(kPhylum, "N")) == 10);
	CHECK(LowestOf(first, "N", 2) == std::vector<uint32_t> {2});

	// root(0) +-- B(1) --- tips 2..10
	//         +-- a(11)
	std::vector<uint32_t> mirror(12, 1);
	mirror[0] = kNoParent;
	mirror[1] = 0;
	mirror[11] = 0;
	auto last = MakeCase(mirror, WithN({2, 3, 4, 5, 6, 7, 8, 9, 10, 11}));
	CHECK(LowestOf(last, "N", 2) == std::vector<uint32_t> {1});

	// An odd total has one middle tip and one walk, so a first walk from a fails here even if an
	// even total's second walk, from the upper middle tip, would have found B.
	// root(0) +-- a(1)
	//         +-- B(2) --- tips 3..12
	std::vector<uint32_t> odd(13, 2);
	odd[0] = kNoParent;
	odd[1] = 0;
	odd[2] = 0;
	auto odd_case = MakeCase(odd, WithN({1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12}));
	REQUIRE(odd_case.index.Total(kPhylum, odd_case.Name(kPhylum, "N")) == 11);
	CHECK(LowestOf(odd_case, "N", 2) == std::vector<uint32_t> {2});
}

// The search walks up from the middle tips only, which finds every lowest eligible node only
// when the threshold is at least 1 and at least half the name's total. Below that it would
// return wrong nodes, so it throws instead.
TEST_CASE("LowestEligibleNodes rejects a threshold below 1 or below half the total", "[taxonomy_decorator]") {
	// root(0) +-- x(1) +-- t3, t4  N
	//         +-- y(2) +-- t5, t6  N
	auto c = MakeCase({kNoParent, 0, 0, 1, 1, 2, 2}, WithN({3, 4, 5, 6}));
	const NameId n = c.Name(kPhylum, "N");
	REQUIRE(c.index.Total(kPhylum, n) == 4);
	CHECK_THROWS_AS(LowestEligibleNodes(c.index, kPhylum, n, 0), std::invalid_argument);
	CHECK_THROWS_AS(LowestEligibleNodes(c.index, kPhylum, n, 1), std::invalid_argument);
	CHECK(LowestEligibleNodes(c.index, kPhylum, n, 2) == std::vector<uint32_t> {1, 2});
	// With an odd total, half rounds up: 5 tips need 3.
	// root(0) +-- x(1) +-- t2, t3, t4  N
	//         +-- t5, t6  N
	auto odd = MakeCase({kNoParent, 0, 1, 1, 1, 0, 0}, WithN({2, 3, 4, 5, 6}));
	const NameId odd_n = odd.Name(kPhylum, "N");
	REQUIRE(odd.index.Total(kPhylum, odd_n) == 5);
	CHECK_THROWS_AS(LowestEligibleNodes(odd.index, kPhylum, odd_n, 2), std::invalid_argument);
	CHECK(LowestEligibleNodes(odd.index, kPhylum, odd_n, 3) == std::vector<uint32_t> {1});
	// A name on no tip still needs a threshold of at least 1.
	auto store = HandStore();
	CladeCountIndex index(HandTree(), store, HandRows());
	CHECK_THROWS_AS(LowestEligibleNodes(index, kPhylum, store.Name(4, kPhylum), 0), std::invalid_argument);
}

// A name split evenly between two disjoint clades has both as lowest eligible nodes: neither
// holds more of it. They come in preorder, which here is not index order, and the one-child p
// above x is eligible too but holds x.
TEST_CASE("LowestEligibleNodes returns both halves of a 50/50 split, in preorder", "[taxonomy_decorator]") {
	// root(0) +-- p(1) --- x(5) +-- t6(6)  N
	//         |                 +-- t7(7)  N
	//         +-- y(2) +-- t3(3)  N
	//                  +-- t4(4)  N
	const std::vector<uint32_t> parent {kNoParent, 0, 0, 2, 2, 1, 5, 5};
	auto c = MakeCase(parent, WithN({3, 4, 6, 7}));
	CHECK(LowestOf(c, "N", 2) == std::vector<uint32_t> {5, 2});
	CHECK(LowestOf(c, "N", 1) == std::vector<uint32_t> {5, 2});
}

// With an even total the middle of the name's tips is two tips. When the walks up from them end
// at nested nodes, only the deeper is lowest: the other holds it. Both orders are checked, so
// neither walk's result is kept just for being first or second.
TEST_CASE("LowestEligibleNodes keeps the deeper of two nested results", "[taxonomy_decorator]") {
	// root(0) +-- q(1) +-- r(2) +-- t4(4)  N
	//         |        |        +-- t5(5)  N
	//         |        +-- t3(3)  N
	//         +-- t6(6)  N
	// The middle tips are t5, whose walk ends at r, and t3, whose walk ends at q.
	auto deeper_first = MakeCase({kNoParent, 0, 1, 1, 2, 2, 0}, WithN({3, 4, 5, 6}));
	CHECK(LowestOf(deeper_first, "N", 2) == std::vector<uint32_t> {2});

	// root(0) +-- t1(1)  N
	//         +-- q(2) +-- t3(3)  N
	//                  +-- r(4) +-- t5(5)  N
	//                           +-- t6(6)  N
	// The middle tips are t3, whose walk ends at q, and t5, whose walk ends at r.
	auto deeper_second = MakeCase({kNoParent, 0, 0, 2, 2, 4, 4}, WithN({1, 3, 5, 6}));
	CHECK(LowestOf(deeper_second, "N", 2) == std::vector<uint32_t> {4});
}

// An odd total has one lowest node. A name on fewer tips than min_count, or on no tip, is
// eligible nowhere. With min_count 1 a name on one tip is eligible at that tip, and the tip is
// its lowest node, not its one-child parent h, which holds it too.
TEST_CASE("LowestEligibleNodes with an odd total, too few tips, or none", "[taxonomy_decorator]") {
	// root(0) +-- s(1) +-- t3(3)  N
	//         |        +-- t4(4)  N
	//         |        +-- t5(5)  (D1; O)
	//         +-- t2(2)  N
	//         +-- h(6) --- t7(7)  (D1; M)
	Lineages lineages = WithN({2, 3, 4});
	lineages.push_back({5, {"D1", "O"}});
	lineages.push_back({7, {"D1", "M"}});
	auto c = MakeCase({kNoParent, 0, 0, 1, 1, 1, 0, 6}, lineages);
	CHECK(LowestOf(c, "N", 2) == std::vector<uint32_t> {1});
	CHECK(LowestOf(c, "M", 2).empty());
	CHECK(LowestOf(c, "M", 1) == std::vector<uint32_t> {7});

	// P3 sits on a row no tip carries, so its total is 0.
	auto store = HandStore();
	const NameId p3 = store.Name(4, kPhylum);
	CladeCountIndex index(HandTree(), store, HandRows());
	REQUIRE(index.Total(kPhylum, p3) == 0);
	CHECK(LowestEligibleNodes(index, kPhylum, p3, F1Score::Threshold(0, 1)).empty());
}

// Against the brute-force set, over counts made by walking up from every tip, on random trees
// with chains, multifurcations and 50/50 splits, and min_count 1 to 3.
TEST_CASE("LowestEligibleNodes matches the brute-force lowest eligible nodes", "[taxonomy_decorator]") {
	std::mt19937 rng(20261120);
	bool saw_two = false, saw_tip = false, saw_none = false;
	for (int trial = 0; trial < 300; trial++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 40)(rng);
		const auto c = random_taxonomy_case(rng, n);
		TaxonomyStore store(c.rows);
		const auto naive = naive_counts(c, store);
		const auto index = build_index(c, store);
		const uint32_t root = root_of(c.tree);
		const auto internal = has_child(c.tree);
		auto by_preorder = [&](uint32_t a, uint32_t b) {
			return index.Tree().pre(a) < index.Tree().pre(b);
		};
		INFO("trial " << trial << ", " << n << " nodes");
		for (uint32_t min_count = 1; min_count <= 3; min_count++) {
			for (size_t r = 0; r < kRanks; r++) {
				for (NameId name = 0; name < store.NameCount(r); name++) {
					const uint32_t total = naive.Total(r, name, root);
					const uint32_t threshold = F1Score::Threshold(total, min_count);
					auto expected = naive_lowest_eligible(c, naive, r, name, threshold);
					std::sort(expected.begin(), expected.end(), by_preorder);
					INFO("min_count " << min_count << ", rank " << r << ", name " << name << ", total " << total);
					REQUIRE(LowestEligibleNodes(index, r, name, threshold) == expected);
					saw_two |= expected.size() == 2;
					saw_tip |= expected.size() == 1 && !internal[expected[0]];
					saw_none |= expected.empty();
				}
			}
		}
	}
	// Each kind of result must occur, or this test proves nothing about it.
	CHECK(saw_two);
	CHECK(saw_tip);
	CHECK(saw_none);
}

// tax2tree applies min_count at every rank. Here strain uses 1 (MinCountAt says why).
TEST_CASE("MinCountAt is min_count, except 1 at strain", "[taxonomy_decorator]") {
	const size_t strain = kStrainRank;
	for (size_t r = 0; r < strain; r++) {
		INFO("rank " << r);
		CHECK(MinCountAt(r, 1) == 1);
		CHECK(MinCountAt(r, 2) == 2);
		CHECK(MinCountAt(r, 5) == 5);
	}
	CHECK(MinCountAt(strain, 1) == 1);
	CHECK(MinCountAt(strain, 2) == 1);
	CHECK(MinCountAt(strain, 5) == 1);
}

namespace {
// Masks are compared as unsigned, which Catch prints as numbers; it prints uint8_t as characters.
std::vector<unsigned> Widen(const std::vector<uint8_t> &masks) {
	return std::vector<unsigned>(masks.begin(), masks.end());
}

std::vector<unsigned> SafeMasks(const CladeCountIndex &index, uint32_t min_count) {
	return Widen(RankSafeMasks(index, min_count));
}

// Per-node values, from (node, value) pairs; unlisted nodes get T's default.
template <class T>
std::vector<T> PerNode(size_t n, std::initializer_list<std::pair<uint32_t, T>> values) {
	std::vector<T> out(n);
	for (const auto &[node, value] : values) {
		out[node] = value;
	}
	return out;
}

// Per-node masks; unlisted nodes are 0.
std::vector<unsigned> MasksOf(size_t n, std::initializer_list<std::pair<uint32_t, unsigned>> masks) {
	return PerNode(n, masks);
}

constexpr unsigned kDomainBit = 1u << kDomain, kPhylumBit = 1u << kPhylum;
} // namespace

// Two names are eligible at v and at c1, so the phylum is unsafe there. Counting each name's
// lowest eligible nodes up the tree gives v 3 (X's two halves and Y), less 1 at X's LCA, so 2.
// A count capped at 2 on the way up would give 2 - 1 = 1 and call v safe.
TEST_CASE("RankSafeMasks counts a 50/50 name and another name exactly", "[taxonomy_decorator]") {
	// v(0) +-- c1(1) +-- xa(3) +-- t6, t7   X
	//      |         +-- ya(4) +-- t8, t9   Y
	//      |         +-- t5                 Y
	//      +-- c2(2) +-- t10, t11           X
	// Phylum: X's lowest nodes are xa and c2 (2 of 4 each), Y's is ya (2 of 3).
	// Domain: D1 is on all 7 tips, so it needs 4, which v and c1 hold.
	Lineages lineages;
	Add(lineages, {"D1", "X"}, {6, 7, 10, 11});
	Add(lineages, {"D1", "Y"}, {5, 8, 9});
	auto c = MakeCase({kNoParent, 0, 0, 1, 1, 1, 3, 3, 4, 4, 2, 2}, lineages);
	CHECK(SafeMasks(c.index, 2) ==
	      MasksOf(12, {{0, kDomainBit}, {1, kDomainBit}, {2, kPhylumBit}, {3, kPhylumBit}, {4, kPhylumBit}}));
}

// A name split 50/50 is still one name at, and above, the LCA of its halves: without the
// correction there, root and v would count X twice and call the phylum unsafe. D1 splits 4 of 5,
// so its lowest node is v, and Z, on one tip, is eligible nowhere under min_count 2.
TEST_CASE("RankSafeMasks counts a 50/50 name once at the LCA of its halves", "[taxonomy_decorator]") {
	// root(0) +-- v(1) +-- c1(3) +-- t5, t6   X
	//         |        +-- c2(4) +-- t7, t8   X
	//         +-- t2   Z
	Lineages lineages = {{2, {"D1", "Z"}}};
	Add(lineages, {"D1", "X"}, {5, 6, 7, 8});
	auto c = MakeCase({kNoParent, 0, 0, 1, 1, 3, 3, 4, 4}, lineages);
	const unsigned both = kDomainBit | kPhylumBit;
	CHECK(SafeMasks(c.index, 2) == MasksOf(9, {{0, both}, {1, both}, {3, kPhylumBit}, {4, kPhylumBit}}));
}

// Each strain is on one genome, under its own one-child holder. Strain uses a min_count of 1, so
// each holder is safe at strain, while the root holds both strains and is not. Every shallower
// rank needs 2, which only the root holds. A tip, eligible for its strain, is never safe.
TEST_CASE("RankSafeMasks makes a singleton strain safe at its holder", "[taxonomy_decorator]") {
	// root(0) +-- h1(1) --- t3   ... S1; T1
	//         +-- h2(2) --- t4   ... S1; T2
	const std::vector<std::string> shared {"D1", "P1", "C1", "O1", "F1", "G1", "S1"};
	auto lineage = [&](std::string strain) {
		auto out = shared;
		out.push_back(std::move(strain));
		return out;
	};
	auto c = MakeCase({kNoParent, 0, 0, 1, 2}, {{3, lineage("T1")}, {4, lineage("T2")}});
	const unsigned strain_bit = 1u << kStrainRank;
	const unsigned shallower = strain_bit - 1;
	CHECK(SafeMasks(c.index, 2) == MasksOf(5, {{0, shallower}, {1, strain_bit}, {2, strain_bit}}));
	// Under min_count 1 every shared name needs only ceil(2/2) = 1, so each holder is safe at
	// every rank: why only strain uses 1.
	CHECK(SafeMasks(c.index, 1) == MasksOf(5, {{0, shallower}, {1, 0xFF}, {2, 0xFF}}));
}

// F1Score::Threshold says why min_count 0 is rejected.
TEST_CASE("RankSafeMasks rejects a min_count of 0", "[taxonomy_decorator]") {
	auto c = MakeCase({kNoParent, 0, 0}, WithN({1, 2}));
	CHECK_THROWS_AS(RankSafeMasks(c.index, 0), std::invalid_argument);
}

// Against brute force (naive_eligible): at each internal node, count the names whose naive count
// reaches their threshold, with strain's min_count of 1 written out rather than taken from
// MinCountAt.
TEST_CASE("RankSafeMasks matches brute-force rank safety", "[taxonomy_decorator]") {
	std::mt19937 rng(20261121);
	bool saw_safe = false, saw_unsafe = false, saw_split_safe = false;
	for (int trial = 0; trial < 300; trial++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 40)(rng);
		const auto c = random_taxonomy_case(rng, n);
		TaxonomyStore store(c.rows);
		const auto naive = naive_counts(c, store);
		const auto index = build_index(c, store);
		const uint32_t root = root_of(c.tree);
		const auto internal = has_child(c.tree);
		INFO("trial " << trial << ", " << n << " nodes");
		for (uint32_t min_count = 1; min_count <= 3; min_count++) {
			const auto eligible = naive_eligible(c, store, naive, min_count);
			std::vector<unsigned> expected(n, 0);
			for (size_t r = 0; r < kRanks; r++) {
				const auto &eligible_names = eligible.count[r];
				std::vector<std::vector<uint32_t>> split_lowest;
				for (NameId name = 0; name < store.NameCount(r); name++) {
					const uint32_t threshold = naive_threshold(r, naive.Total(r, name, root), min_count);
					auto lowest = naive_lowest_eligible(c, naive, r, name, threshold);
					if (lowest.size() == 2) {
						split_lowest.push_back(std::move(lowest));
					}
				}
				for (uint32_t v = 0; v < n; v++) {
					if (internal[v] && eligible_names[v] == 1) {
						expected[v] |= 1u << r;
					}
					saw_safe |= internal[v] && eligible_names[v] == 1;
					saw_unsafe |= internal[v] && eligible_names[v] >= 2;
				}
				// The LCA correction must matter somewhere: a 50/50 name alone at its halves' LCA.
				for (const auto &lowest : split_lowest) {
					const uint32_t lca = naive_lca(c.tree, lowest[0], lowest[1]);
					saw_split_safe |= eligible_names[lca] == 1;
				}
			}
			INFO("min_count " << min_count);
			REQUIRE(SafeMasks(index, min_count) == expected);
		}
	}
	CHECK(saw_safe);
	CHECK(saw_unsafe);
	CHECK(saw_split_safe);
}

// tax2tree's pick_names walks the ranks from domain down, assigning at each safe rank and
// stopping at the first unsafe rank after an assignment; unsafe ranks before the first safe one
// are skipped.
TEST_CASE("PickedRanks takes the run of safe ranks from the shallowest", "[taxonomy_decorator]") {
	auto picked = [](unsigned mask) {
		return unsigned(PickedRanks(static_cast<uint8_t>(mask)));
	};
	CHECK(picked(0) == 0);
	CHECK(picked(0b0000'0110) == 0b0000'0110);
	CHECK(picked(0b0000'1011) == 0b0000'0011);
	CHECK(picked(0b1010'1010) == 0b0000'0010);
	CHECK(picked(0b1111'0000) == 0b1111'0000);
	CHECK(picked(0b1111'1111) == 0b1111'1111);
	CHECK(picked(0b1000'0000) == 0b1000'0000);
	CHECK(picked(0b0000'0001) == 0b0000'0001);

	// Every mask, against pick_names' loop written out (naive_picked).
	for (unsigned mask = 0; mask < 256; mask++) {
		INFO("mask " << mask);
		REQUIRE(picked(mask) == naive_picked(mask));
	}
}

namespace {
std::vector<NameScore> NamesAt(const NameAssignment &assignment, uint32_t node) {
	const auto names = assignment.NamesAt(node);
	return std::vector<NameScore>(names.begin(), names.end());
}

// Per-node names; unlisted nodes have none.
std::vector<std::vector<NameScore>> NamesOf(size_t n,
                                            std::initializer_list<std::pair<uint32_t, std::vector<NameScore>>> names) {
	return PerNode(n, names);
}

std::vector<std::vector<NameScore>> AllNames(const NameAssignment &assignment, size_t n) {
	std::vector<std::vector<NameScore>> out(n);
	for (uint32_t v = 0; v < n; v++) {
		out[v] = NamesAt(assignment, v);
	}
	return out;
}

// A lineage D1; P1; C1; O1; F1, then `deeper`.
std::vector<std::string> UnderF1(std::vector<std::string> deeper) {
	std::vector<std::string> out {"D1", "P1", "C1", "O1", "F1"};
	out.insert(out.end(), deeper.begin(), deeper.end());
	return out;
}

std::vector<NotPlacedName> ByRankAndName(std::vector<NotPlacedName> names) {
	std::sort(names.begin(), names.end(), [](const NotPlacedName &a, const NotPlacedName &b) {
		return std::tie(a.rank, a.name) < std::tie(b.rank, b.name);
	});
	return names;
}
} // namespace

// N is 2 of 2 tips at both u and its one child w, so they tie on every count: the shallower u,
// later in postorder, keeps it. The root also holds N but scores lower (2 of 3 tips), while for
// D1 the root scores higher than u or w (3 of 3 against 2 of 2 of a total of 3): a strict win
// each way. Z, on one tip, is eligible nowhere under min_count 2.
TEST_CASE("AssignNames breaks a unary-chain tie toward the shallower node", "[taxonomy_decorator]") {
	// root(0) +-- u(1) --- w(2) +-- t3  N
	//         |                 +-- t4  N
	//         +-- t5  Z
	Lineages lineages = WithN({3, 4});
	lineages.push_back({5, {"D1", "Z"}});
	auto c = MakeCase({kNoParent, 0, 1, 2, 2, 0}, lineages);
	const NameId d1 = c.Name(kDomain, "D1"), n = c.Name(kPhylum, "N"), z = c.Name(kPhylum, "Z");
	const auto assignment = AssignNames(c.index, 2);
	CHECK(AllNames(assignment, 6) == NamesOf(6, {{0, {{kDomain, d1, 0, 3, 3, 3}}}, {1, {{kPhylum, n, 1, 2, 2, 2}}}}));
	CHECK(assignment.NotPlaced() == std::vector<NotPlacedName> {{kPhylum, z, 1, NotPlacedReason::kNeverEligible}});
}

// X splits 2 and 2 between a and b, and Y makes v unsafe at the phylum, so X's candidates are a,
// its one-child parent p, and b, all at 2 of 2 tips: the latest in postorder, b, keeps it. b's
// index is below a's, so this is not index order.
TEST_CASE("AssignNames breaks a 50/50 tie toward the node later in postorder", "[taxonomy_decorator]") {
	// v(0) +-- p(1) --- a(9) +-- t10, t11   X
	//      +-- b(2) +-- t4, t5              X
	//      +-- c(3) +-- t6, t7, t8          Y
	Lineages lineages;
	Add(lineages, {"D1", "X"}, {4, 5, 10, 11});
	Add(lineages, {"D1", "Y"}, {6, 7, 8});
	auto c = MakeCase({kNoParent, 0, 0, 0, 2, 2, 3, 3, 3, 1, 9, 9}, lineages);
	const NameId d1 = c.Name(kDomain, "D1"), x = c.Name(kPhylum, "X"), y = c.Name(kPhylum, "Y");
	const auto assignment = AssignNames(c.index, 2);
	CHECK(AllNames(assignment, 12) == NamesOf(12, {{0, {{kDomain, d1, 0, 7, 7, 7}}},
	                                               {2, {{kPhylum, x, 2, 2, 2, 4}}},
	                                               {3, {{kPhylum, y, 3, 3, 3, 3}}}}));
	CHECK(assignment.NotPlaced().empty());
}

// The tie-breaks apply only to equal scores. X splits 2 and 2 between a and b, but b also holds
// an informative Z tip, so a's F1 (4/6) beats b's (4/7) though b is later in postorder.
TEST_CASE("AssignNames prefers a higher F1 to a later node", "[taxonomy_decorator]") {
	// v(0) +-- a(1) +-- t4, t5             X
	//      +-- b(2) +-- t6, t7  X;  t8  Z
	//      +-- c(3) +-- t9, t10, t11       Y
	Lineages lineages;
	Add(lineages, {"D1", "X"}, {4, 5, 6, 7});
	lineages.push_back({8, {"D1", "Z"}});
	Add(lineages, {"D1", "Y"}, {9, 10, 11});
	auto c = MakeCase({kNoParent, 0, 0, 0, 1, 1, 2, 2, 2, 3, 3, 3}, lineages);
	const NameId d1 = c.Name(kDomain, "D1"), x = c.Name(kPhylum, "X"), y = c.Name(kPhylum, "Y");
	const NameId z = c.Name(kPhylum, "Z");
	const auto assignment = AssignNames(c.index, 2);
	CHECK(AllNames(assignment, 12) == NamesOf(12, {{0, {{kDomain, d1, 0, 8, 8, 8}}},
	                                               {1, {{kPhylum, x, 1, 2, 2, 4}}},
	                                               {3, {{kPhylum, y, 3, 3, 3, 3}}}}));
	CHECK(assignment.NotPlaced() == std::vector<NotPlacedName> {{kPhylum, z, 1, NotPlacedReason::kNeverEligible}});
}

// With equal F1, the node with fewer tips keeps the name, counting every tip: b holds the same 2
// of 2 informative tips as a, plus a tip with no row, so a keeps X though b is later in postorder.
TEST_CASE("AssignNames breaks an F1 tie toward fewer tips", "[taxonomy_decorator]") {
	// v(0) +-- a(1) +-- t4, t5             X
	//      +-- b(2) +-- t6, t7  X;  t8  no row
	//      +-- c(3) +-- t9, t10, t11       Y
	Lineages lineages;
	Add(lineages, {"D1", "X"}, {4, 5, 6, 7});
	Add(lineages, {"D1", "Y"}, {9, 10, 11});
	auto c = MakeCase({kNoParent, 0, 0, 0, 1, 1, 2, 2, 2, 3, 3, 3}, lineages);
	const NameId d1 = c.Name(kDomain, "D1"), x = c.Name(kPhylum, "X"), y = c.Name(kPhylum, "Y");
	REQUIRE(c.index.TipCount(2) == 3);
	REQUIRE(c.index.InformativeTipCount(2) == 2);
	const auto assignment = AssignNames(c.index, 2);
	CHECK(AllNames(assignment, 12) == NamesOf(12, {{0, {{kDomain, d1, 0, 7, 7, 7}}},
	                                               {1, {{kPhylum, x, 1, 2, 2, 4}}},
	                                               {3, {{kPhylum, y, 3, 3, 3, 3}}}}));
}

// A node's preliminary name is its deepest surviving one, not its deepest picked one: the root
// picks domain, phylum and class, but C1 scores higher at q (2 of 2) than at the root (2 of 3),
// so the root's preliminary name is P1.
TEST_CASE("AssignNames gives the deepest surviving name as preliminary", "[taxonomy_decorator]") {
	// root(0) +-- q(1) +-- t3, t4  (D1; P1; C1)
	//         +-- t2   (D1; P1; C2)
	auto c =
	    MakeCase({kNoParent, 0, 0, 1, 1}, {{2, {"D1", "P1", "C2"}}, {3, {"D1", "P1", "C1"}}, {4, {"D1", "P1", "C1"}}});
	const NameId d1 = c.Name(kDomain, "D1"), p1 = c.Name(kPhylum, "P1");
	const NameId c1 = c.Name(kClass, "C1"), c2 = c.Name(kClass, "C2");
	const auto assignment = AssignNames(c.index, 2);
	const NameScore root_p1 {kPhylum, p1, 0, 3, 3, 3}, q_c1 {kClass, c1, 1, 2, 2, 2};
	CHECK(AllNames(assignment, 5) == NamesOf(5, {{0, {{kDomain, d1, 0, 3, 3, 3}, root_p1}}, {1, {q_c1}}}));
	REQUIRE(assignment.Preliminary(0) != nullptr);
	CHECK(*assignment.Preliminary(0) == root_p1);
	REQUIRE(assignment.Preliminary(1) != nullptr);
	CHECK(*assignment.Preliminary(1) == q_c1);
	CHECK(assignment.Preliminary(2) == nullptr);
	CHECK(assignment.NotPlaced() == std::vector<NotPlacedName> {{kClass, c2, 1, NotPlacedReason::kNeverEligible}});
}

// A name with tips that goes nowhere is reported with why. On this star, PA and PB are both
// eligible only at the root, so neither is ever the one eligible phylum; PC is on one tip; and C1
// is safe at the root, but the root's run of ranks stops at the unsafe phylum.
TEST_CASE("AssignNames reports why each unassigned name went nowhere", "[taxonomy_decorator]") {
	// root(0) --- t1, t2, t3 (D1; PA; C1);  t4, t5 (D1; PB);  t6 (D1; PC)
	Lineages lineages;
	Add(lineages, {"D1", "PA", "C1"}, {1, 2, 3});
	Add(lineages, {"D1", "PB"}, {4, 5});
	lineages.push_back({6, {"D1", "PC"}});
	auto c = MakeCase({kNoParent, 0, 0, 0, 0, 0, 0}, lineages);
	const NameId d1 = c.Name(kDomain, "D1"), c1 = c.Name(kClass, "C1");
	const auto assignment = AssignNames(c.index, 2);
	CHECK(AllNames(assignment, 7) == NamesOf(7, {{0, {{kDomain, d1, 0, 6, 6, 6}}}}));
	CHECK(assignment.NotPlaced() == ByRankAndName({{kPhylum, c.Name(kPhylum, "PA"), 3, NotPlacedReason::kNeverRankSafe},
	                                               {kPhylum, c.Name(kPhylum, "PB"), 2, NotPlacedReason::kNeverRankSafe},
	                                               {kPhylum, c.Name(kPhylum, "PC"), 1, NotPlacedReason::kNeverEligible},
	                                               {kClass, c1, 3, NotPlacedReason::kBlockedByContiguity}}));
}

// A node where a name's rank is safe but not picked is not the end of the name's walk. At v the
// class is safe (C1 alone is eligible) but v picks only the domain: no phylum is eligible there
// yet, since P1 has 2 of its 5 tips at v, and Pa and Pb one each. At u, P1 is eligible, so u
// picks domain, phylum and class, and C1 is assigned there.
TEST_CASE("AssignNames looks past a node that skips the name's rank", "[taxonomy_decorator]") {
	// u(0) +-- v(1) +-- t2, t3  (D1; P1; C1)
	//      |        +-- t4  (D1; Pa);  t5  (D1; Pb)
	//      +-- t6, t7, t8  (D1; P1)
	Lineages lineages;
	Add(lineages, {"D1", "P1", "C1"}, {2, 3});
	Add(lineages, {"D1", "Pa"}, {4});
	Add(lineages, {"D1", "Pb"}, {5});
	Add(lineages, {"D1", "P1"}, {6, 7, 8});
	auto c = MakeCase({kNoParent, 0, 1, 1, 1, 1, 0, 0, 0}, lineages);
	const NameId d1 = c.Name(kDomain, "D1"), p1 = c.Name(kPhylum, "P1"), c1 = c.Name(kClass, "C1");
	REQUIRE(SafeMasks(c.index, 2)[1] == (kDomainBit | 1u << kClass));
	const auto assignment = AssignNames(c.index, 2);
	CHECK(AllNames(assignment, 9) ==
	      NamesOf(9, {{0, {{kDomain, d1, 0, 7, 7, 7}, {kPhylum, p1, 0, 5, 7, 5}, {kClass, c1, 0, 2, 7, 2}}}}));
	CHECK(assignment.NotPlaced() ==
	      ByRankAndName({{kPhylum, c.Name(kPhylum, "Pa"), 1, NotPlacedReason::kNeverEligible},
	                     {kPhylum, c.Name(kPhylum, "Pb"), 1, NotPlacedReason::kNeverEligible}}));
}

// F1Score::Threshold says why min_count 0 is rejected.
TEST_CASE("AssignNames rejects a min_count of 0", "[taxonomy_decorator]") {
	auto c = MakeCase({kNoParent, 0, 0}, WithN({1, 2}));
	CHECK_THROWS_AS(AssignNames(c.index, 0), std::invalid_argument);
}

// Two genomes of species S1, each under a one-child holder, beside two of S2. Strain uses a
// min_count of 1, so each strain lands on its holder. Under min_count 2 the species needs both
// genomes, and the root holds both species, so S1 goes nowhere for either genome: both are
// treated the same. Under min_count 1 each holder is a candidate for S1 at an equal score, and
// the tie gives S1 to h2 alone, so h1's genome loses its species.
TEST_CASE("AssignNames puts singleton strains on their holders, and under min_count 2 treats both genomes alike",
          "[taxonomy_decorator]") {
	// root(0) +-- h1(1) --- t3  ...; G1; S1; T1
	//         +-- h2(2) --- t4  ...; G1; S1; T2
	//         +-- t5, t6        ...; G1; S2
	const std::vector<std::string> shared {"D1", "P1", "C1", "O1", "F1", "G1"};
	auto lineage = [&](std::vector<std::string> deeper) {
		auto out = shared;
		out.insert(out.end(), deeper.begin(), deeper.end());
		return out;
	};
	auto c =
	    MakeCase({kNoParent, 0, 0, 1, 2, 0, 0},
	             {{3, lineage({"S1", "T1"})}, {4, lineage({"S1", "T2"})}, {5, lineage({"S2"})}, {6, lineage({"S2"})}});
	const size_t species = kSpeciesRank, strain = kStrainRank;
	const NameId s1 = c.Name(species, "S1"), s2 = c.Name(species, "S2");
	const NameId t1 = c.Name(strain, "T1"), t2 = c.Name(strain, "T2");
	std::vector<NameScore> root_names;
	for (size_t r = 0; r < shared.size(); r++) {
		root_names.push_back({r, c.Name(r, shared[r]), 0, 4, 4, 4});
	}

	const auto at_two = AssignNames(c.index, 2);
	CHECK(AllNames(at_two, 7) ==
	      NamesOf(7, {{0, root_names}, {1, {{strain, t1, 1, 1, 1, 1}}}, {2, {{strain, t2, 2, 1, 1, 1}}}}));
	CHECK(at_two.NotPlaced() == ByRankAndName({{species, s1, 2, NotPlacedReason::kNeverRankSafe},
	                                           {species, s2, 2, NotPlacedReason::kNeverRankSafe}}));

	const auto at_one = AssignNames(c.index, 1);
	CHECK(AllNames(at_one, 7) == NamesOf(7, {{0, root_names},
	                                         {1, {{strain, t1, 1, 1, 1, 1}}},
	                                         {2, {{species, s1, 2, 1, 1, 2}, {strain, t2, 2, 1, 1, 1}}}}));
	CHECK(at_one.NotPlaced() == std::vector<NotPlacedName> {{species, s2, 2, NotPlacedReason::kNeverRankSafe}});
}

// An informative tip whose row names no strain lowers a node's F1 at the strain rank but does not
// stop the node taking it, and would then emit the strain (kStrainRank). So only a candidate whose
// informative tips all carry the strain (c == m) may take it, and the best such one does; with
// none, the strain is placed nowhere. A tip with no row is not informative, so it stops nothing.
TEST_CASE("AssignNames takes a strain only where every informative tip below carries it", "[taxonomy_decorator]") {
	const size_t strain = kStrainRank;
	SECTION("the best clean candidate, over an unclean one that scores higher") {
		// root(0) +-- b(1) +-- a(3) +-- t4, t5  ...; S1; T1
		//         |        +-- t6               ...; S1; T1
		//         |        +-- t7               ...; S1
		//         +-- t2                        ...; S1
		// T1 is on 3 genomes: a holds 2 of 2 (F1 4/5), b 3 of 4 (6/7), the root 3 of 5 (6/8), and
		// every one picks strain. b scores highest but holds t7.
		const auto with = UnderF1({"G1", "S1", "T1"}), without = UnderF1({"G1", "S1"});
		auto c =
		    MakeCase({kNoParent, 0, 0, 1, 3, 3, 1, 1}, {{4, with}, {5, with}, {6, with}, {7, without}, {2, without}});
		const auto assignment = AssignNames(c.index, 2);
		const NameId t1 = c.Name(strain, "T1");
		const auto scores = assignment.Scores();
		const auto it = std::find_if(scores.begin(), scores.end(),
		                             [&](const NameScore &s) { return s.rank == strain && s.name == t1; });
		REQUIRE(it != scores.end());
		CHECK(*it == NameScore {strain, t1, 3, 2, 2, 3});
	}
	// root(0) +-- a(1) +-- t3, t4
	//         +-- t2
	SECTION("none, when every candidate holds a genome without it") {
		auto c = MakeCase({kNoParent, 0, 0, 1, 1},
		                  {{3, UnderF1({"G1", "S1", "T1"})}, {4, UnderF1({"G1", "S1"})}, {2, UnderF1({"G1", "S1"})}});
		const auto assignment = AssignNames(c.index, 2);
		CHECK(AllNames(assignment, 5)[1].empty());
		CHECK(assignment.NotPlaced() ==
		      std::vector<NotPlacedName> {{strain, c.Name(strain, "T1"), 1, NotPlacedReason::kNoCladeOfItsOwn}});
	}
	SECTION("but a tip with no row stops nothing") {
		auto c = MakeCase({kNoParent, 0, 0, 1, 1}, {{3, UnderF1({"G1", "S1", "T1"})}, {2, UnderF1({"G1", "S1"})}});
		const auto assignment = AssignNames(c.index, 2);
		const NameId t1 = c.Name(strain, "T1");
		CHECK(AllNames(assignment, 5)[1] == std::vector<NameScore> {{strain, t1, 1, 1, 1, 1}});
		CHECK(assignment.NotPlaced().empty());
	}
}

// Against brute force (naive_assign): eligibility, safety, contiguity and the fold applied at
// every node directly, on random trees with chains, multifurcations, 50/50 splits and strains.
// The brute force runs first over every case, so the coverage it requires is checked even
// while AssignNames fails.
TEST_CASE("AssignNames matches the brute-force assignment", "[taxonomy_decorator]") {
	std::mt19937 rng(20261122);
	struct Trial {
		TaxonomyCase c;
		uint32_t min_count;
		NaiveAssignment expected;
	};
	std::vector<Trial> trials;
	NaiveCoverage coverage;
	for (int k = 0; k < 300; k++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 40)(rng);
		auto c = random_taxonomy_case(rng, n);
		TaxonomyStore store(c.rows);
		const auto naive = naive_counts(c, store);
		for (uint32_t min_count = 1; min_count <= 3; min_count++) {
			auto expected = naive_assign(c, store, naive, min_count);
			coverage.Add(expected);
			trials.push_back({c, min_count, std::move(expected)});
		}
	}
	CHECK(coverage.Missing().empty());

	for (size_t k = 0; k < trials.size(); k++) {
		const auto &[c, min_count, expected] = trials[k];
		TaxonomyStore store(c.rows);
		const auto index = build_index(c, store);
		const uint32_t n = static_cast<uint32_t>(c.tree.parent.size());
		INFO("trial " << k / 3 << ", " << n << " nodes, min_count " << min_count);
		const auto assignment = AssignNames(index, min_count);
		REQUIRE(assignment.Scores() == expected.scores);
		REQUIRE(assignment.NotPlaced() == expected.not_placed);
		std::vector<std::vector<NameScore>> by_node(n);
		for (const auto &score : expected.scores) {
			by_node[score.node].push_back(score);
		}
		for (uint32_t v = 0; v < n; v++) {
			INFO("node " << v);
			std::sort(by_node[v].begin(), by_node[v].end(),
			          [](const NameScore &a, const NameScore &b) { return a.rank < b.rank; });
			REQUIRE(NamesAt(assignment, v) == by_node[v]);
			const NameScore *preliminary = assignment.Preliminary(v);
			if (by_node[v].empty()) {
				REQUIRE(preliminary == nullptr);
			} else {
				REQUIRE(preliminary != nullptr);
				REQUIRE(*preliminary == by_node[v].back());
			}
		}
	}
}

namespace {
// A label as text, "p__P1; c__C1", in the order it lists its names. The stage tests read labels
// through this and LabelFrom rather than FormatLabel and ParseNodeLabel, so they don't depend on
// the code the label tests check.
std::string LabelText(const NodeLabel &label, const TaxonomyStore &store) {
	std::string out;
	for (const auto &[rank, name] : label) {
		if (!out.empty()) {
			out += "; ";
		}
		out += kLineageRanks[rank].letter;
		out += "__" + store.NameText(rank, name);
	}
	return out;
}

std::vector<std::string> LabelTexts(const std::vector<NodeLabel> &labels, const TaxonomyStore &store) {
	std::vector<std::string> out;
	for (const auto &label : labels) {
		out.push_back(LabelText(label, store));
	}
	return out;
}

std::vector<std::string> LabelTexts(const Backfill &backfill, const TaxonomyStore &store) {
	return LabelTexts(backfill.labels, store);
}

// Per-node label text; unlisted nodes have an empty label.
std::vector<std::string> TextsOf(size_t n, std::initializer_list<std::pair<uint32_t, std::string>> texts) {
	return PerNode(n, texts);
}

// The names the fold gave a node, as label text.
std::string FoldText(const NameAssignment &assignment, uint32_t node, const TaxonomyStore &store) {
	NodeLabel label;
	for (const auto &score : assignment.NamesAt(node)) {
		label.push_back({score.rank, score.name});
	}
	return LabelText(label, store);
}
} // namespace

// q's fold left it only O1: its phylum and class are unsafe there, since P1 and C1 have most of
// their tips under r. Its nearest named ancestor, the root, is named at the domain, so the
// phylum and class between them come from the hierarchy, O1's parent C1 and C1's parent P1. s
// is named one rank below the root, so there is no gap and it keeps P2 alone. Tips, and
// internal nodes without a name, get empty labels.
TEST_CASE("BackfillNames fills the ranks between a node and its named ancestor from the hierarchy",
          "[taxonomy_decorator]") {
	// root(0) +-- q(1) +-- t4, t5      D1; P1; C1; O1
	//         +-- r(2) +-- t6, t7, t8  D1; P1; C1; O2
	//         +-- s(3) +-- t9, t10     D1; P2
	Lineages lineages;
	Add(lineages, {"D1", "P1", "C1", "O1"}, {4, 5});
	Add(lineages, {"D1", "P1", "C1", "O2"}, {6, 7, 8});
	Add(lineages, {"D1", "P2"}, {9, 10});
	auto c = MakeCase({kNoParent, 0, 0, 0, 1, 1, 2, 2, 2, 3, 3}, lineages);
	const auto assignment = AssignNames(c.index, 2);
	REQUIRE(FoldText(assignment, 0, c.store) == "d__D1");
	REQUIRE(FoldText(assignment, 1, c.store) == "o__O1");
	REQUIRE(FoldText(assignment, 2, c.store) == "p__P1; c__C1; o__O2");
	REQUIRE(FoldText(assignment, 3, c.store) == "p__P2");
	const auto backfill = BackfillNames(assignment, c.store, c.index.Tree());
	CHECK(LabelTexts(backfill, c.store) ==
	      TextsOf(11, {{0, "d__D1"}, {1, "p__P1; c__C1; o__O1"}, {2, "p__P1; c__C1; o__O2"}, {3, "p__P2"}}));
	CHECK(backfill.inverted.empty());
}

// tax2tree keeps only a node's deepest name and rebuilds the shallower ones from the hierarchy,
// so a fold name that disagrees with the hierarchy is replaced. n holds Py, the one phylum
// eligible there, and Cx, whose parent is Pz: Pz is not eligible at n, having most of its tips
// under m. n's label is Cx's lineage, Pz then Cx.
TEST_CASE("BackfillNames replaces the fold's shallower names with the hierarchy's", "[taxonomy_decorator]") {
	// root(0) +-- n(1) +-- t3, t4            D1; Pz; Cx
	//         |        +-- t5, t6, t7        D1; Py
	//         +-- m(2) +-- t8, t9, t10, t11  D1; Pz; C2
	Lineages lineages;
	Add(lineages, {"D1", "Pz", "Cx"}, {3, 4});
	Add(lineages, {"D1", "Py"}, {5, 6, 7});
	Add(lineages, {"D1", "Pz", "C2"}, {8, 9, 10, 11});
	auto c = MakeCase({kNoParent, 0, 0, 1, 1, 1, 1, 1, 2, 2, 2, 2}, lineages);
	const auto assignment = AssignNames(c.index, 2);
	REQUIRE(FoldText(assignment, 0, c.store) == "d__D1");
	REQUIRE(FoldText(assignment, 1, c.store) == "p__Py; c__Cx");
	REQUIRE(FoldText(assignment, 2, c.store) == "p__Pz; c__C2");
	const auto backfill = BackfillNames(assignment, c.store, c.index.Tree());
	CHECK(LabelTexts(backfill, c.store) == TextsOf(12, {{0, "d__D1"}, {1, "p__Pz; c__Cx"}, {2, "p__Pz; c__C2"}}));
	CHECK(backfill.inverted.empty());
}

// The root has no named ancestor, so its fill reaches the domain. tax2tree's backfill skips the
// root, so the root keeps its deepest name alone: D1, which the fold also gave it, is dropped
// and not rebuilt, and no lineage on this tree would carry the domain. q is named one rank below
// the root's P1, so it has no gap to fill.
TEST_CASE("BackfillNames fills the root up to the domain", "[taxonomy_decorator]") {
	// root(0) +-- q(1) +-- t3, t4  (D1; P1; C1)
	//         +-- t2   (D1; P1; C2)
	auto c =
	    MakeCase({kNoParent, 0, 0, 1, 1}, {{2, {"D1", "P1", "C2"}}, {3, {"D1", "P1", "C1"}}, {4, {"D1", "P1", "C1"}}});
	const auto assignment = AssignNames(c.index, 2);
	REQUIRE(FoldText(assignment, 0, c.store) == "d__D1; p__P1");
	REQUIRE(FoldText(assignment, 1, c.store) == "c__C1");
	const auto backfill = BackfillNames(assignment, c.store, c.index.Tree());
	CHECK(LabelTexts(backfill, c.store) == TextsOf(5, {{0, "d__D1; p__P1"}, {1, "c__C1"}}));
	CHECK(backfill.inverted.empty());
}

// On a two-domain tree the root is unnamed, every rank having two eligible names there, so y,
// which the fold named at every rank from A to S3, has no named ancestor. tax2tree skips such a
// node and keeps only S3, losing the six names above it. Here the fill reaches the domain. x,
// named at the domain alone, has nothing to fill; ab and cd fill up to x's domain.
TEST_CASE("BackfillNames fills a node with no named ancestor up to the domain", "[taxonomy_decorator]") {
	// root(0) +-- x(1) +-- ab(3) +-- t5, t6  B; P1; C1; O1; F1; G1; S1
	//         |        +-- cd(4) +-- t7, t8  B; P2; C2; O2; F2; G2; S2
	//         +-- y(2) +-- t9, t10           A; P3; C3; O3; F3; G3; S3
	auto lineage = [](std::string domain, std::string k) {
		return std::vector<std::string> {domain, "P" + k, "C" + k, "O" + k, "F" + k, "G" + k, "S" + k};
	};
	Lineages lineages;
	Add(lineages, lineage("B", "1"), {5, 6});
	Add(lineages, lineage("B", "2"), {7, 8});
	Add(lineages, lineage("A", "3"), {9, 10});
	auto c = MakeCase({kNoParent, 0, 0, 1, 1, 3, 3, 4, 4, 2, 2}, lineages);
	const auto assignment = AssignNames(c.index, 2);
	REQUIRE(FoldText(assignment, 0, c.store).empty());
	REQUIRE(FoldText(assignment, 1, c.store) == "d__B");
	REQUIRE(FoldText(assignment, 2, c.store) == "d__A; p__P3; c__C3; o__O3; f__F3; g__G3; s__S3");
	const auto backfill = BackfillNames(assignment, c.store, c.index.Tree());
	CHECK(LabelTexts(backfill, c.store) == TextsOf(11, {{1, "d__B"},
	                                                    {2, "d__A; p__P3; c__C3; o__O3; f__F3; g__G3; s__S3"},
	                                                    {3, "p__P1; c__C1; o__O1; f__F1; g__G1; s__S1"},
	                                                    {4, "p__P2; c__C2; o__O2; f__F2; g__G2; s__S2"}}));
	CHECK(backfill.inverted.empty());
}

// n is named at the family, below a, named at the genus: n won F2 from a, which holds G's tips
// too, while a kept G, eligible nowhere else. With its ancestor's rank deeper than its own,
// tax2tree empties n's label, losing F2; here n keeps F2 and the inversion is recorded. a fills
// the family between it and the root's O1 from the hierarchy: G's parent F1, not the F2 below it.
TEST_CASE("BackfillNames keeps an inverted-rank node's name and records it", "[taxonomy_decorator]") {
	// root(0) +-- a(1) +-- n(2) +-- t4, t5  D1; P1; C1; O1; F2
	//         |        +-- t6, t7           D1; P1; C1; O1; F1; G
	//         +-- m(3) +-- t8 .. t12        D1; P1; C1; O1; F1
	Lineages lineages;
	Add(lineages, {"D1", "P1", "C1", "O1", "F2"}, {4, 5});
	Add(lineages, {"D1", "P1", "C1", "O1", "F1", "G"}, {6, 7});
	Add(lineages, {"D1", "P1", "C1", "O1", "F1"}, {8, 9, 10, 11, 12});
	auto c = MakeCase({kNoParent, 0, 1, 0, 2, 2, 1, 1, 3, 3, 3, 3, 3}, lineages);
	const auto assignment = AssignNames(c.index, 2);
	REQUIRE(FoldText(assignment, 0, c.store) == "d__D1; p__P1; c__C1; o__O1");
	REQUIRE(FoldText(assignment, 1, c.store) == "g__G");
	REQUIRE(FoldText(assignment, 2, c.store) == "f__F2");
	REQUIRE(FoldText(assignment, 3, c.store) == "f__F1");
	const auto backfill = BackfillNames(assignment, c.store, c.index.Tree());
	CHECK(LabelTexts(backfill, c.store) ==
	      TextsOf(13, {{0, "d__D1; p__P1; c__C1; o__O1"}, {1, "f__F1; g__G"}, {2, "f__F2"}, {3, "f__F1"}}));
	CHECK(backfill.inverted == std::vector<InvertedBackfill> {{2, kFamily, c.Name(kFamily, "F2"), 1, kGenus}});
}

// An inversion at the domain is recorded too. tax2tree never compares a domain's rank with its
// ancestor's, so it keeps the name without a word; the label is the same here, but a domain below
// a phylum is as inverted as a family below a genus. Two domains are eligible at the root, so it
// is named at the phylum, P; n holds D's two tips and wins D, and its phylum is unsafe, Pa and Pb
// being on one tip each.
TEST_CASE("BackfillNames records an inverted node named at the domain", "[taxonomy_decorator]") {
	// root(0) +-- n(1) +-- t2  D; Pa
	//         |        +-- t3  D; Pb
	//         +-- t4, t5       D2; P
	Lineages lineages {{2, {"D", "Pa"}}, {3, {"D", "Pb"}}};
	Add(lineages, {"D2", "P"}, {4, 5});
	auto c = MakeCase({kNoParent, 0, 1, 1, 0, 0}, lineages);
	const auto assignment = AssignNames(c.index, 2);
	REQUIRE(FoldText(assignment, 0, c.store) == "p__P");
	REQUIRE(FoldText(assignment, 1, c.store) == "d__D");
	const auto backfill = BackfillNames(assignment, c.store, c.index.Tree());
	CHECK(LabelTexts(backfill, c.store) == TextsOf(6, {{0, "d__D2; p__P"}, {1, "d__D"}}));
	CHECK(backfill.inverted == std::vector<InvertedBackfill> {{1, kDomain, c.Name(kDomain, "D"), 0, kPhylum}});
}

// Against brute force (naive_backfill): nearest named ancestors found by walking parents, fills
// by walking Parent(), on random trees through AssignNames at min_count 1 to 3. The brute force
// runs first over every case, so the coverage it requires is checked even while BackfillNames
// fails.
TEST_CASE("BackfillNames matches the brute-force backfill", "[taxonomy_decorator]") {
	std::mt19937 rng(20261120);
	struct Trial {
		TaxonomyCase c;
		uint32_t min_count;
		NaiveBackfill expected;
	};
	std::vector<Trial> trials;
	BackfillCoverage coverage;
	for (int k = 0; k < 300; k++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 40)(rng);
		auto c = random_taxonomy_case(rng, n);
		TaxonomyStore store(c.rows);
		const auto index = build_index(c, store);
		for (uint32_t min_count = 1; min_count <= 3; min_count++) {
			auto expected = naive_backfill(c, store, AssignNames(index, min_count));
			coverage.Add(expected);
			trials.push_back({c, min_count, std::move(expected)});
		}
	}
	CHECK(coverage.Missing().empty());

	for (size_t k = 0; k < trials.size(); k++) {
		const auto &[c, min_count, expected] = trials[k];
		TaxonomyStore store(c.rows);
		const auto index = build_index(c, store);
		INFO("trial " << k / 3 << ", " << c.tree.parent.size() << " nodes, min_count " << min_count);
		const auto backfill = BackfillNames(AssignNames(index, min_count), store, index.Tree());
		REQUIRE(backfill.labels == expected.labels);
		REQUIRE(backfill.inverted == expected.inverted);
	}
}

namespace {
// A store holding each lineage (domain first) as a row, so labels can name its names.
TaxonomyStore StoreOf(const std::vector<std::vector<std::string>> &lineages) {
	std::vector<TaxonomyRow> rows;
	for (const auto &lineage : lineages) {
		TaxonomyRow row {"R" + std::to_string(rows.size()), {}};
		std::copy(lineage.begin(), lineage.end(), row.ranks.begin());
		rows.push_back(std::move(row));
	}
	return TaxonomyStore(rows);
}

TreeIndex TreeOf(const std::vector<uint32_t> &parent) {
	return TreeIndex::Build(parent, std::vector<double>(parent.size(), 1.0));
}

// A text label from "g__G1; s__S1", each name at its letter's rank. It and LabelFrom read the test's
// text themselves, not through ParseNodeLabel.
std::vector<LabelPart> PartsFrom(std::string_view text) {
	std::vector<LabelPart> label;
	while (!text.empty()) {
		const size_t end = std::min(text.find("; "), text.size());
		const std::string_view part = text.substr(0, end);
		text.remove_prefix(std::min(end + 2, text.size()));
		const auto rank = std::find_if(kLineageRanks.begin(), kLineageRanks.end(),
		                               [&](const LineageRank &r) { return r.letter == part[0]; }) -
		                  kLineageRanks.begin();
		if (static_cast<size_t>(rank) == kLineageRanks.size() || part.substr(1, 2) != "__") {
			throw std::logic_error("PartsFrom: no rank in " + std::string(part));
		}
		label.push_back({static_cast<size_t>(rank), std::string(part.substr(3))});
	}
	return label;
}

// A label from text, "g__G1; s__S1", each name found at its rank in `store`.
NodeLabel LabelFrom(const TaxonomyStore &store, std::string_view text) {
	NodeLabel label;
	for (const auto &[rank, text_name] : PartsFrom(text)) {
		NameId name = 0;
		while (name < store.NameCount(rank) && store.NameText(rank, name) != text_name) {
			name++;
		}
		if (name == store.NameCount(rank)) {
			throw std::logic_error("LabelFrom: no name " + PartText({{rank, text_name}}));
		}
		label.push_back({rank, name});
	}
	return label;
}

// The labels of n nodes, from text; unlisted nodes have empty labels.
std::vector<NodeLabel> LabelsOf(const TaxonomyStore &store, size_t n,
                                std::initializer_list<std::pair<uint32_t, std::string>> labels) {
	std::vector<NodeLabel> out(n);
	for (const auto &[node, text] : labels) {
		out[node] = LabelFrom(store, text);
	}
	return out;
}

// u(0) +-- v(1) +-- a(3) +-- t5, t6
//      |        +-- b(4) +-- t7, t8
//      +-- c(2) +-- t9, t10
// v is unnamed, so its labeled descendants are a and b. c's label, unlike a's and b's, keeps u's
// own promotion from taking their names.
const std::vector<uint32_t> kUvTree {kNoParent, 0, 0, 1, 1, 3, 3, 4, 4, 2, 2};
constexpr uint32_t kU = 0, kV = 1, kC = 2, kA = 3, kB = 4;
} // namespace

// A name moves up to the topmost node whose only labeled descendant holds it, not only to the
// labeled node's parent: tax2tree's behavior, kept. At R, H1 and Z disagree; at Q, H1 is the only
// labeled descendant, P being unnamed and W's subtree holding no names, so S lands on Q, two
// levels above H1, and spans W's tips, which S does not cover.
TEST_CASE("PromoteCommonNames hoists a lone descendant's name to the topmost node", "[taxonomy_decorator]") {
	// R(0) +-- Q(1) +-- P(3) +-- H1(5) --- t7
	//      |        |        +-- H2(6) --- t8
	//      |        +-- W(4) +-- t9, t10
	//      +-- Z(2) +-- t11, t12
	const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F1", "G1", "S"}, {"D1", "P1", "C1", "O1", "F1", "Other"}});
	const auto tree = TreeOf({kNoParent, 0, 0, 1, 1, 3, 3, 5, 6, 4, 4, 2, 2});
	const auto labels = PromoteCommonNames(LabelsOf(store, 13, {{5, "s__S"}, {2, "g__Other"}}), store, tree);
	CHECK(LabelTexts(labels, store) == TextsOf(13, {{1, "s__S"}, {2, "g__Other"}}));
}

// A descendant's last name can be taken, as in tax2tree. a holds only F, which b also starts with, so F
// goes up to v, which spans them both, and a is left unnamed. Refusing to take a last name would
// leave F on a and on v, two nodes for one family.
TEST_CASE("PromoteCommonNames takes a descendant's last name", "[taxonomy_decorator]") {
	const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F", "G"}, {"D1", "P1", "C1", "O1", "F9"}});
	const auto tree = TreeOf(kUvTree);
	const auto labels = PromoteCommonNames(
	    LabelsOf(store, 11, {{kU, "d__D1; p__P1; c__C1; o__O1"}, {kA, "f__F"}, {kB, "f__F; g__G"}, {kC, "f__F9"}}),
	    store, tree);
	CHECK(LabelTexts(labels, store) ==
	      TextsOf(11, {{kU, "d__D1; p__P1; c__C1; o__O1"}, {kV, "f__F"}, {kB, "g__G"}, {kC, "f__F9"}}));
}

// Promotion goes round by round while the first names agree, and stops after a round leaves a
// descendant with one name: here after C1, though a and b would agree on O1 next.
TEST_CASE("PromoteCommonNames stops after a round leaves a descendant with one name", "[taxonomy_decorator]") {
	const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F2"}, {"D1", "P1", "C9"}});
	const auto tree = TreeOf(kUvTree);
	const auto labels = PromoteCommonNames(
	    LabelsOf(store, 11, {{kU, "d__D1; p__P1"}, {kA, "c__C1; o__O1"}, {kB, "c__C1; o__O1; f__F2"}, {kC, "c__C9"}}),
	    store, tree);
	CHECK(LabelTexts(labels, store) ==
	      TextsOf(11, {{kU, "d__D1; p__P1"}, {kV, "c__C1"}, {kA, "o__O1"}, {kB, "o__O1; f__F2"}, {kC, "c__C9"}}));
}

// Nodes are visited in preorder, so u, seeing a, b and c agree on D1 to O1, takes all four before
// v is visited. Visited bottom-up, v would take them first, and u would then take only D1 to C1
// from v and c, stopping when v is down to O1.
TEST_CASE("PromoteCommonNames visits ancestors before descendants", "[taxonomy_decorator]") {
	const auto store =
	    StoreOf({{"D1", "P1", "C1", "O1", "F1"}, {"D1", "P1", "C1", "O1", "F2"}, {"D1", "P1", "C1", "O1", "F3"}});
	const auto tree = TreeOf(kUvTree);
	const auto labels = PromoteCommonNames(LabelsOf(store, 11,
	                                                {{kA, "d__D1; p__P1; c__C1; o__O1; f__F1"},
	                                                 {kB, "d__D1; p__P1; c__C1; o__O1; f__F2"},
	                                                 {kC, "d__D1; p__P1; c__C1; o__O1; f__F3"}}),
	                                       store, tree);
	CHECK(LabelTexts(labels, store) ==
	      TextsOf(11, {{kU, "d__D1; p__P1; c__C1; o__O1"}, {kA, "f__F1"}, {kB, "f__F2"}, {kC, "f__F3"}}));
}

// Two names agree when one is the other's polyphyletic base, and the suffixed one goes up, as
// tax2tree merges them to keep GTDB's names. Nothing else agrees. tax2tree matches by substring, so there
// Baci and Bacillus_A agree, and so do Candidatus and Candidatus_Foo.
TEST_CASE("PromoteCommonNames merges a name with its polyphyletic variant, and nothing else", "[taxonomy_decorator]") {
	struct Pair {
		std::string a, b, promoted;
	};
	const Pair pairs[] = {{"Bacillus", "Bacillus_A", "Bacillus_A"},
	                      {"Bacillus_A", "Bacillus", "Bacillus_A"},
	                      {"Baci", "Bacillus_A", ""},
	                      {"Foo", "Foo_1", ""},
	                      {"Bacillus_A", "Bacillus_B", ""},
	                      {"Candidatus", "Candidatus_Foo", ""}};
	for (const auto &[a, b, promoted] : pairs) {
		INFO(a << " and " << b);
		const auto store = StoreOf({UnderF1({a, "S1"}), UnderF1({b, "S2"}), UnderF1({"Other"})});
		const auto tree = TreeOf(kUvTree);
		const std::string u = "d__D1; p__P1; c__C1; o__O1; f__F1";
		const auto labels = PromoteCommonNames(
		    LabelsOf(store, 11, {{kU, u}, {kA, "g__" + a + "; s__S1"}, {kB, "g__" + b + "; s__S2"}, {kC, "g__Other"}}),
		    store, tree);
		if (promoted.empty()) {
			CHECK(LabelTexts(labels, store) ==
			      TextsOf(11, {{kU, u}, {kA, "g__" + a + "; s__S1"}, {kB, "g__" + b + "; s__S2"}, {kC, "g__Other"}}));
		} else {
			CHECK(LabelTexts(labels, store) ==
			      TextsOf(11, {{kU, u}, {kV, "g__" + promoted}, {kA, "s__S1"}, {kB, "s__S2"}, {kC, "g__Other"}}));
		}
	}
}

// A name and its polyphyletic variant agree only at one rank: at two, they are two taxa. Here a
// holds the family Foo_A and b, inverted below u's order, the class Foo; merging them would put
// a family on v and take b's class away.
TEST_CASE("PromoteCommonNames never merges names at two ranks", "[taxonomy_decorator]") {
	const auto store =
	    StoreOf({{"D1", "P1", "C1", "O1", "Foo_A", "G1"}, {"D1", "P1", "Foo"}, {"D1", "P1", "C1", "O1", "Other"}});
	const auto tree = TreeOf(kUvTree);
	const std::string u = "d__D1; p__P1; c__C1; o__O1";
	const auto labels = PromoteCommonNames(
	    LabelsOf(store, 11, {{kU, u}, {kA, "f__Foo_A; g__G1"}, {kB, "c__Foo"}, {kC, "f__Other"}}), store, tree);
	CHECK(LabelTexts(labels, store) ==
	      TextsOf(11, {{kU, u}, {kA, "f__Foo_A; g__G1"}, {kB, "c__Foo"}, {kC, "f__Other"}}));
}

// Agreement counts distinct names: three never agree, while a name held twice is one name.
TEST_CASE("PromoteCommonNames never merges three distinct names", "[taxonomy_decorator]") {
	// u(0) +-- v(1) +-- a(3) +-- t6, t7
	//      |        +-- b(4) +-- t8, t9
	//      |        +-- e(5) +-- t10, t11
	//      +-- c(2) +-- t12, t13
	const auto store = StoreOf({UnderF1({"Bacillus", "S1"}), UnderF1({"Bacillus_A", "S2"}),
	                            UnderF1({"Bacillus_B", "S3"}), UnderF1({"Bacillus", "S4"}), UnderF1({"Other"})});
	const auto tree = TreeOf({kNoParent, 0, 0, 1, 1, 1, 3, 3, 4, 4, 5, 5, 2, 2});
	const std::string u = "d__D1; p__P1; c__C1; o__O1; f__F1";

	const auto three = PromoteCommonNames(LabelsOf(store, 14,
	                                               {{0, u},
	                                                {3, "g__Bacillus; s__S1"},
	                                                {4, "g__Bacillus_A; s__S2"},
	                                                {5, "g__Bacillus_B; s__S3"},
	                                                {2, "g__Other"}}),
	                                      store, tree);
	CHECK(LabelTexts(three, store) == TextsOf(14, {{0, u},
	                                               {3, "g__Bacillus; s__S1"},
	                                               {4, "g__Bacillus_A; s__S2"},
	                                               {5, "g__Bacillus_B; s__S3"},
	                                               {2, "g__Other"}}));

	const auto two = PromoteCommonNames(LabelsOf(store, 14,
	                                             {{0, u},
	                                              {3, "g__Bacillus; s__S1"},
	                                              {4, "g__Bacillus_A; s__S2"},
	                                              {5, "g__Bacillus; s__S4"},
	                                              {2, "g__Other"}}),
	                                    store, tree);
	CHECK(LabelTexts(two, store) ==
	      TextsOf(14, {{0, u}, {1, "g__Bacillus_A"}, {3, "s__S1"}, {4, "s__S2"}, {5, "s__S4"}, {2, "g__Other"}}));
}

// The suffix is an underscore and characters of the class at the end of the name, after a
// non-empty base: capital letters, as GTDB writes them, or capital letters and digits, which also
// takes uniquing's numbers. tax2tree's letters pattern is anchored only at the start, so it finds a
// suffix in Candidatus_Foo and Foo_A1; its letters-and-digits pattern ends the base at the first
// character outside [a-zA-Z0-9-], so it reads Candidatus_Foo as Candidatus, and raises on
// [Eubacterium]. Non-ASCII bytes are never suffix characters.
TEST_CASE("PolyphyleticBase strips one trailing suffix of the class it is given", "[taxonomy_decorator]") {
	struct Case {
		std::string_view name, letters, letters_and_digits;
	};
	const Case cases[] = {
	    {"Bacillus_A", "Bacillus", "Bacillus"},
	    {"Bacillus_AB", "Bacillus", "Bacillus"},
	    {"g__Bacillus_A", "g__Bacillus", "g__Bacillus"},
	    {"A_B_C", "A_B", "A_B"},
	    {"Bacillus_A subtilis_B", "Bacillus_A subtilis", "Bacillus_A subtilis"},
	    {"Bacillus_A subtilis_1", "Bacillus_A subtilis_1", "Bacillus_A subtilis"},
	    {"Bacillus", "Bacillus", "Bacillus"},
	    {"Foo_1", "Foo_1", "Foo"},
	    {"Foo_12", "Foo_12", "Foo"},
	    {"Foo_A1", "Foo_A1", "Foo"},
	    {"Foo_A_1", "Foo_A_1", "Foo_A"},
	    {"Foo-1_A", "Foo-1", "Foo-1"},
	    {"Foo_a", "Foo_a", "Foo_a"},
	    {"Foo_a1", "Foo_a1", "Foo_a1"},
	    {"Foo_", "Foo_", "Foo_"},
	    {"_A", "_A", "_A"},
	    {"_1", "_1", "_1"},
	    {"", "", ""},
	    {"Candidatus_Foo", "Candidatus_Foo", "Candidatus_Foo"},
	    {"[Eubacterium]", "[Eubacterium]", "[Eubacterium]"},
	    {"[Eubacterium]_A", "[Eubacterium]", "[Eubacterium]"},
	    {"[Eubacterium]_1", "[Eubacterium]_1", "[Eubacterium]"},
	    {"F\xc3\xb3o_A", "F\xc3\xb3o", "F\xc3\xb3o"},
	    {"Foo_\xc3\x84", "Foo_\xc3\x84", "Foo_\xc3\x84"},
	    {"Foo_A\xc3\x84", "Foo_A\xc3\x84", "Foo_A\xc3\x84"},
	};
	for (const auto &[name, letters, letters_and_digits] : cases) {
		INFO(name);
		CHECK(PolyphyleticBase(name, SuffixClass::kLetters) == letters);
		CHECK(PolyphyleticBase(name, SuffixClass::kLettersAndDigits) == letters_and_digits);
	}
}

// Correction asks whether the path's name at a rank is the taxonomy's, whatever polyphyly either
// side expresses: GTDB's letters, or a number an earlier decoration added. A species is its genus
// part and the rest of the name, each without its suffix, split at the first space so the rest may
// hold spaces. tax2tree reads Candidatus_Foo and Candidatus_Bar as one name (both have the base
// Candidatus), raises on [Eubacterium] and on a species with no space, and splits a species at its
// last space.
TEST_CASE("EqualIgnoringPolyphyly compares names without their suffixes", "[taxonomy_decorator]") {
	struct Case {
		size_t rank;
		std::string_view a, b;
		bool equal;
	};
	const Case cases[] = {
	    {kGenus, "Foo", "Foo", true},
	    {kGenus, "Foo_A", "Foo", true},
	    {kGenus, "Foo_A", "Foo_B", true},
	    {kGenus, "Foo_1", "Foo", true},
	    {kGenus, "Foo_A1", "Foo_B", true},
	    {kFamily, "Fam_2", "Fam_A", true},
	    {kStrain, "X_A", "X", true},
	    {kGenus, "Foo", "Bar", false},
	    {kGenus, "Baci", "Bacillus_A", false},
	    {kGenus, "Foo_a", "Foo", false},
	    {kGenus, "Candidatus_Foo", "Candidatus_Bar", false},
	    {kGenus, "[Eubacterium]_A", "[Eubacterium]", true},
	    {kGenus, "[Eubacterium]_A", "Eubacterium", false},
	    {kGenus, "Bacillus_A subtilis_B", "Bacillus subtilis", false},
	    {kSpecies, "Bacillus_A subtilis_B", "Bacillus subtilis", true},
	    {kSpecies, "Bacillus_A subtilis", "Bacillus_B subtilis_1", true},
	    {kSpecies, "Bacillus_A subtilis", "Bacillus_A cereus", false},
	    {kSpecies, "Bacillus subtilis", "Paenibacillus subtilis", false},
	    {kSpecies, "Bacillus_A sp. X_B", "Bacillus sp. X", true},
	    {kSpecies, "Bacillus_A", "Bacillus", true},
	    {kSpecies, "Bacillus", "Bacillus subtilis", false},
	    {kSpecies, "F\xc3\xb3o_A b\xc3\xa1r", "F\xc3\xb3o b\xc3\xa1r", true},
	};
	for (const auto &[rank, a, b, equal] : cases) {
		INFO(kLineageRanks[rank].column << ": " << a << " and " << b);
		CHECK(EqualIgnoringPolyphyly(rank, a, b) == equal);
		CHECK(EqualIgnoringPolyphyly(rank, b, a) == equal);
	}
}

// A promoted name says the node is that taxon, so it must fit below what the node already says.
// v is named at the species Z, and n, its one labeled descendant, at the genus Y, inverted below
// it: Y stays on n, the clade it was placed on. tax2tree moves it to v, writing "s__Z; g__Y", a
// genus over a species of another genus.
TEST_CASE("PromoteCommonNames never moves a name onto a node named deeper", "[taxonomy_decorator]") {
	// u(0) +-- v(1) +-- n(3) +-- t4, t5
	//      |        +-- t6
	//      +-- c(2) +-- t7, t8
	const auto store = StoreOf({UnderF1({"G1", "Z"}), UnderF1({"G1", "Other"}), UnderF1({"Y"})});
	const auto tree = TreeOf({kNoParent, 0, 0, 1, 3, 3, 1, 2, 2});
	const std::string u = "d__D1; p__P1; c__C1; o__O1; f__F1; g__G1";
	const auto labels =
	    PromoteCommonNames(LabelsOf(store, 9, {{0, u}, {1, "s__Z"}, {3, "g__Y"}, {2, "s__Other"}}), store, tree);
	CHECK(LabelTexts(labels, store) == TextsOf(9, {{0, u}, {1, "s__Z"}, {3, "g__Y"}, {2, "s__Other"}}));
}

// A label holds one name per rank. v holds F1 and G, and n, inverted below it, holds F2 alone:
// tax2tree moves F2 to v, writing "f__F1; g__G; f__F2", two families on one node. Here F2 stays on n.
TEST_CASE("PromoteCommonNames never gives a node a second name at one rank", "[taxonomy_decorator]") {
	// u(0) +-- v(1) +-- n(3) +-- t4, t5
	//      |        +-- t6
	//      +-- c(2) +-- t7, t8
	const auto store =
	    StoreOf({{"D1", "P1", "C1", "O1", "F1", "G"}, {"D1", "P1", "C1", "O1", "F2"}, {"D1", "P1", "C1", "O1", "F3"}});
	const auto tree = TreeOf({kNoParent, 0, 0, 1, 3, 3, 1, 2, 2});
	const std::string u = "d__D1; p__P1; c__C1; o__O1";
	const auto labels =
	    PromoteCommonNames(LabelsOf(store, 9, {{0, u}, {1, "f__F1; g__G"}, {3, "f__F2"}, {2, "f__F3"}}), store, tree);
	CHECK(LabelTexts(labels, store) == TextsOf(9, {{0, u}, {1, "f__F1; g__G"}, {3, "f__F2"}, {2, "f__F3"}}));
}

// A promoted name must be deeper than every rank the node's path already holds, not only its own
// label's: an empty-labeled node already says what its ancestors say. So an inverted name stays
// on the node it was placed on, where the inversion record finds it, and an inverted node takes
// no name at a rank its path holds above it.
TEST_CASE("PromoteCommonNames leaves an inverted name where it was placed", "[taxonomy_decorator]") {
	SECTION("an empty-labeled node takes no inverted name") {
		// u [d..o] +-- v [] +-- a [c__C2] +-- t5, t6
		//          |        +-- b []      +-- t7, t8
		//          +-- c [f__F9]          +-- t9, t10
		const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F9"}, {"D1", "P1", "C2"}});
		const auto tree = TreeOf(kUvTree);
		const std::string u = "d__D1; p__P1; c__C1; o__O1";
		const auto labels =
		    PromoteCommonNames(LabelsOf(store, 11, {{kU, u}, {kA, "c__C2"}, {kC, "f__F9"}}), store, tree);
		CHECK(LabelTexts(labels, store) == TextsOf(11, {{kU, u}, {kA, "c__C2"}, {kC, "f__F9"}}));
	}
	SECTION("an inverted node takes no name at a rank its path holds") {
		// u(0) [d..o] +-- d(1) [c__C2] +-- e(2) [o__Ox; f__Fx] +-- t3, t4
		//             +-- c(5) [f__F9] +-- t6, t7
		const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F9"}, {"D1", "P1", "C2", "Ox", "Fx"}});
		const auto tree = TreeOf({kNoParent, 0, 1, 2, 2, 0, 5, 5});
		const std::string u = "d__D1; p__P1; c__C1; o__O1";
		const auto labels = PromoteCommonNames(
		    LabelsOf(store, 8, {{0, u}, {1, "c__C2"}, {2, "o__Ox; f__Fx"}, {5, "f__F9"}}), store, tree);
		CHECK(LabelTexts(labels, store) == TextsOf(8, {{0, u}, {1, "c__C2"}, {2, "o__Ox; f__Fx"}, {5, "f__F9"}}));
	}
}

// A strain is on a clade whose informative tips all carry it, its name-holder for a strain of one,
// so moving it up would give it to the other tips there, which do not. Promotion never moves a
// strain, whatever is above it; a species still moves as tax2tree moves it. Without this
// a strain on a holder, the lone labeled descendant of its species' node, would go up to that node
// and to every genome of the species.
TEST_CASE("PromoteCommonNames never moves a strain", "[taxonomy_decorator]") {
	// r(0) +-- s(1) +-- h(2) --- t3
	//      |        +-- t4
	//      +-- q(5) +-- t6, t7
	// q's species, unlike s's, keeps r's own promotion from taking what is below s.
	const auto store = StoreOf({UnderF1({"G1", "S1", "T1"}), UnderF1({"G1", "S2"})});
	const auto tree = TreeOf({kNoParent, 0, 1, 2, 1, 0, 5, 5});
	const std::string to_g1 = "d__D1; p__P1; c__C1; o__O1; f__F1; g__G1";
	SECTION("into a node named above it") {
		const auto labels =
		    PromoteCommonNames(LabelsOf(store, 8, {{0, to_g1}, {1, "s__S1"}, {2, "t__T1"}, {5, "s__S2"}}), store, tree);
		CHECK(LabelTexts(labels, store) == TextsOf(8, {{0, to_g1}, {1, "s__S1"}, {2, "t__T1"}, {5, "s__S2"}}));
	}
	SECTION("through nodes with empty labels") {
		const auto labels = PromoteCommonNames(LabelsOf(store, 8, {{2, "t__T1"}}), store, tree);
		CHECK(LabelTexts(labels, store) == TextsOf(8, {{2, "t__T1"}}));
	}
	SECTION("while a species moves") {
		const auto labels =
		    PromoteCommonNames(LabelsOf(store, 8, {{0, to_g1}, {2, "s__S1"}, {5, "s__S2"}}), store, tree);
		CHECK(LabelTexts(labels, store) == TextsOf(8, {{0, to_g1}, {1, "s__S1"}, {5, "s__S2"}}));
	}
}

namespace {
// A recovery as text, "3 g Bacillus -> Bacillus_A": the node, the rank's letter, the name and what
// it became.
std::vector<std::string> RecoveryTexts(const std::vector<NameRecovery> &recovered, const TaxonomyStore &store) {
	std::vector<std::string> out;
	for (const auto &r : recovered) {
		out.push_back(std::to_string(r.node) + " " + kLineageRanks[r.rank].letter + " " +
		              store.NameText(r.rank, r.from) + " -> " + store.NameText(r.rank, r.to));
	}
	return out;
}

// Per-node branch lengths; unlisted nodes have none (NULL).
std::vector<std::optional<double>> LengthsOf(size_t n, std::initializer_list<std::pair<uint32_t, double>> lengths) {
	std::vector<std::optional<double>> out(n);
	for (const auto &[node, length] : lengths) {
		out[node] = length;
	}
	return out;
}

// The message RecoverPolyphyleticNames throws, or "" when it returns.
std::string RecoveryError(const std::vector<NodeLabel> &labels, const TaxonomyStore &store, const TreeIndex &tree,
                          const std::vector<std::optional<double>> &lengths,
                          const std::vector<int64_t> *node_ids = nullptr) {
	try {
		RecoverPolyphyleticNames(labels, store, tree, lengths, node_ids);
	} catch (const std::invalid_argument &e) {
		return e.what();
	}
	return "";
}

// u(0) [d..f__F1] +-- n(1) [g__Foo] +-- t5, t6
//                 +-- x(2) []       +-- b(3) [g__Foo_B] +-- t7, t8
//                                   +-- a(4) [g__Foo_A] +-- t9, t10
// n's candidates are b and a, found below the unlabeled x. The path from n to b is the edges above
// n, x and b; to a, above n, x and a.
const std::vector<uint32_t> kNxTree {kNoParent, 0, 0, 2, 2, 1, 1, 3, 3, 4, 4};
} // namespace

// The case tax2tree's recovery is for: a clade named Bacillus beside one named Bacillus_A,
// both under the order Bacillales, takes Bacillus_A, the polyphyletic genus the taxonomy uses
// there. Its species is left to binomial correction.
TEST_CASE("RecoverPolyphyleticNames takes the one polyphyletic form a nearby label holds", "[taxonomy_decorator]") {
	SECTION("a node's candidates are found below its nearest labeled ancestor") {
		// R(0) [d..c] +-- O(1) [o__Bacillales] +-- N1(3) [g__Bacillus; s__Bacillus subtilis]
		//             |                         +-- N2(4) [f__Bacillaceae_G; g__Bacillus_A]
		//             +-- O2(2) [o__Other]
		const auto store = StoreOf(
		    {{"Bacteria", "Firmicutes", "Bacilli", "Bacillales", "Bacillaceae", "Bacillus", "Bacillus subtilis"},
		     {"Bacteria", "Firmicutes", "Bacilli", "Bacillales", "Bacillaceae_G", "Bacillus_A"},
		     {"Bacteria", "Firmicutes", "Bacilli", "Other"}});
		const auto labels = LabelsOf(store, 11,
		                             {{kU, "d__Bacteria; p__Firmicutes; c__Bacilli"},
		                              {kV, "o__Bacillales"},
		                              {kA, "g__Bacillus; s__Bacillus subtilis"},
		                              {kB, "f__Bacillaceae_G; g__Bacillus_A"},
		                              {kC, "o__Other"}});
		const auto recovered =
		    RecoverPolyphyleticNames(labels, store, TreeOf(kUvTree), std::vector<std::optional<double>>(11, 1.0));
		auto expected = LabelTexts(labels, store);
		expected[kA] = "g__Bacillus_A; s__Bacillus subtilis";
		CHECK(LabelTexts(recovered.labels, store) == expected);
		CHECK(RecoveryTexts(recovered.recovered, store) == std::vector<std::string> {"3 g Bacillus -> Bacillus_A"});
	}
	SECTION("with no labeled ancestor, below the root") {
		const auto store = StoreOf({UnderF1({"Foo"}), UnderF1({"Foo_A"}), UnderF1({"Other"})});
		const auto recovered =
		    RecoverPolyphyleticNames(LabelsOf(store, 11, {{kA, "g__Foo"}, {kB, "g__Foo_A"}, {kC, "g__Other"}}), store,
		                             TreeOf(kUvTree), std::vector<std::optional<double>>(11, 1.0));
		CHECK(LabelTexts(recovered.labels, store) ==
		      TextsOf(11, {{kA, "g__Foo_A"}, {kB, "g__Foo_A"}, {kC, "g__Other"}}));
		CHECK(RecoveryTexts(recovered.recovered, store) == std::vector<std::string> {"3 g Foo -> Foo_A"});
	}
}

// A node's candidates are the rest of its group: the nearest labeled descendants of its nearest
// labeled ancestor. A form held anywhere else is no candidate, however near: below another labeled
// node, or in the node's own subtree.
TEST_CASE("RecoverPolyphyleticNames looks for forms only in the node's group", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"Foo"}), UnderF1({"Foo_A"}), UnderF1({"Other"})});
	const auto tree = TreeOf(kUvTree);
	const std::vector<std::optional<double>> lengths(11, 1.0);
	SECTION("not below another labeled node") {
		// a and b are v's group; c, holding Foo_A, is u's.
		const auto labels = LabelsOf(
		    store, 11,
		    {{kU, "d__D1; p__P1; c__C1; o__O1"}, {kV, "f__F1"}, {kA, "g__Foo"}, {kB, "g__Other"}, {kC, "g__Foo_A"}});
		const auto recovered = RecoverPolyphyleticNames(labels, store, tree, lengths);
		CHECK(LabelTexts(recovered.labels, store) == LabelTexts(labels, store));
		CHECK(recovered.recovered.empty());
	}
	SECTION("not in its own subtree") {
		// v and c are u's group; a, holding Foo_A below v, is v's.
		const auto labels = LabelsOf(
		    store, 11, {{kU, "d__D1; p__P1; c__C1; o__O1; f__F1"}, {kV, "g__Foo"}, {kA, "g__Foo_A"}, {kC, "g__Other"}});
		const auto recovered = RecoverPolyphyleticNames(labels, store, tree, lengths);
		CHECK(LabelTexts(recovered.labels, store) == LabelTexts(labels, store));
		CHECK(recovered.recovered.empty());
	}
}

// Between two polyphyletic forms, the one on the nearer candidate, by the lengths summed along
// the path, then the smaller name, as tax2tree sorts (distance, name).
TEST_CASE("RecoverPolyphyleticNames chooses the nearest candidate, then the smallest name", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"Foo"}), UnderF1({"Foo_A"}), UnderF1({"Foo_B"})});
	const auto labels = LabelsOf(
	    store, 11, {{0, "d__D1; p__P1; c__C1; o__O1; f__F1"}, {1, "g__Foo"}, {3, "g__Foo_B"}, {4, "g__Foo_A"}});
	const auto with_n = [&](const std::string &n) {
		auto texts = LabelTexts(labels, store);
		texts[1] = n;
		return texts;
	};
	SECTION("the nearer candidate's, though its name is larger") {
		const auto recovered =
		    RecoverPolyphyleticNames(labels, store, TreeOf(kNxTree), LengthsOf(11, {{1, 1}, {2, 1}, {3, 1}, {4, 2}}));
		CHECK(LabelTexts(recovered.labels, store) == with_n("g__Foo_B"));
		CHECK(RecoveryTexts(recovered.recovered, store) == std::vector<std::string> {"1 g Foo -> Foo_B"});
	}
	SECTION("at equal distances, the smaller name") {
		const auto recovered =
		    RecoverPolyphyleticNames(labels, store, TreeOf(kNxTree), LengthsOf(11, {{1, 1}, {2, 1}, {3, 1}, {4, 1}}));
		CHECK(LabelTexts(recovered.labels, store) == with_n("g__Foo_A"));
		CHECK(RecoveryTexts(recovered.recovered, store) == std::vector<std::string> {"1 g Foo -> Foo_A"});
	}
	SECTION("at equal distances, the smaller name, whatever order the taxonomy lists the names in") {
		const auto b_first = StoreOf({UnderF1({"Foo"}), UnderF1({"Foo_B"}), UnderF1({"Foo_A"})});
		const auto recovered = RecoverPolyphyleticNames(
		    LabelsOf(b_first, 11,
		             {{0, "d__D1; p__P1; c__C1; o__O1; f__F1"}, {1, "g__Foo"}, {3, "g__Foo_B"}, {4, "g__Foo_A"}}),
		    b_first, TreeOf(kNxTree), LengthsOf(11, {{1, 1}, {2, 1}, {3, 1}, {4, 1}}));
		CHECK(RecoveryTexts(recovered.recovered, b_first) == std::vector<std::string> {"1 g Foo -> Foo_A"});
	}
	SECTION("negative lengths summed as given") {
		// u(0) +-- n(1), y(2) +-- b(3), a(4); y is unlabeled.
		// To b: 1 - 2 + 3 = 2; to a: 1 + 2 = 3. With the negative length taken as 0 or as 2, b is
		// at 4 or 6 and a is nearer.
		const auto recovered =
		    RecoverPolyphyleticNames(labels, store, TreeOf({kNoParent, 0, 0, 2, 0, 1, 1, 3, 3, 4, 4}),
		                             LengthsOf(11, {{1, 1}, {2, -2}, {3, 3}, {4, 2}}));
		CHECK(LabelTexts(recovered.labels, store) == with_n("g__Foo_B"));
		CHECK(RecoveryTexts(recovered.recovered, store) == std::vector<std::string> {"1 g Foo -> Foo_B"});
	}
}

// tax2tree measures with scikit-bio's TreeNode.distance: Python's sum over the edges from the node
// up, then from the candidate up, which since Python 3.12 is compensated (Neumaier), so a tie on
// paper is a tie in floating point more often than a plain running sum makes it. In both sections
// each candidate is at 0.31 or 0.17 to the oracle (Python 3.12.13, the fixture's provenance), and
// the name decides; summed plainly, or as two partial sums added, rounding puts one nearer.
TEST_CASE("RecoverPolyphyleticNames sums a path as scikit-bio does", "[taxonomy_decorator]") {
	// u(0) +-- n(1) [g__Foo], y(2) [] +-- b(3); a(4) is u's child. To b: n's edge, then b's and y's.
	const auto store = StoreOf({UnderF1({"Foo"}), UnderF1({"Foo_A"}), UnderF1({"Foo_B"})});
	const auto tree = TreeOf({kNoParent, 0, 0, 2, 0, 1, 1, 3, 3, 4, 4});
	const std::string u = "d__D1; p__P1; c__C1; o__O1; f__F1";
	SECTION("0.1 + 0.2 + 0.01 against 0.1 + 0.21") {
		const auto recovered =
		    RecoverPolyphyleticNames(LabelsOf(store, 11, {{0, u}, {1, "g__Foo"}, {3, "g__Foo_A"}, {4, "g__Foo_B"}}),
		                             store, tree, LengthsOf(11, {{1, 0.1}, {2, 0.01}, {3, 0.2}, {4, 0.21}}));
		CHECK(RecoveryTexts(recovered.recovered, store) == std::vector<std::string> {"1 g Foo -> Foo_A"});
	}
	SECTION("0.1 + 0.01 + 0.06 against 0.1 + 0.07") {
		const auto recovered =
		    RecoverPolyphyleticNames(LabelsOf(store, 11, {{0, u}, {1, "g__Foo"}, {3, "g__Foo_B"}, {4, "g__Foo_A"}}),
		                             store, tree, LengthsOf(11, {{1, 0.1}, {2, 0.06}, {3, 0.01}, {4, 0.07}}));
		CHECK(RecoveryTexts(recovered.recovered, store) == std::vector<std::string> {"1 g Foo -> Foo_A"});
	}
}

// A tree's lengths may be missing (a table with no branch_length, a NULL, a NaN), and recovery
// needs them only to choose between two or more forms: then a missing length on a path it measures
// is an error, as a choice made without it would be arbitrary. tax2tree measures every candidate
// holding a form, even when they all hold the same one; its t2t command reads a missing length as
// 0, and scikit-bio raises on one only when given a tree without it.
TEST_CASE("RecoverPolyphyleticNames reads lengths only to choose between forms", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"Foo"}), UnderF1({"Foo_A"}), UnderF1({"Foo_B"})});
	const auto tree = TreeOf(kNxTree);
	const auto labels = LabelsOf(
	    store, 11, {{0, "d__D1; p__P1; c__C1; o__O1; f__F1"}, {1, "g__Foo"}, {3, "g__Foo_B"}, {4, "g__Foo_A"}});
	SECTION("one form on every candidate needs no length") {
		const auto one = LabelsOf(
		    store, 11, {{0, "d__D1; p__P1; c__C1; o__O1; f__F1"}, {1, "g__Foo"}, {3, "g__Foo_A"}, {4, "g__Foo_A"}});
		const auto recovered = RecoverPolyphyleticNames(one, store, tree, LengthsOf(11, {}));
		CHECK(RecoveryTexts(recovered.recovered, store) == std::vector<std::string> {"1 g Foo -> Foo_A"});
	}
	SECTION("a missing length off the measured paths is not read") {
		const auto recovered =
		    RecoverPolyphyleticNames(labels, store, tree, LengthsOf(11, {{1, 1}, {2, 1}, {3, 1}, {4, 2}}));
		CHECK(RecoveryTexts(recovered.recovered, store) == std::vector<std::string> {"1 g Foo -> Foo_B"});
	}
	SECTION("a NULL length on a measured path, nodes named by their ids") {
		const std::vector<int64_t> ids {10, 13, 16, 19, 22, 25, 28, 31, 34, 37, 40};
		CHECK(RecoveryError(labels, store, tree, LengthsOf(11, {{1, 1}, {3, 1}, {4, 2}}), &ids) ==
		      "RecoverPolyphyleticNames: choosing a name for g__Foo at node 13 (g__Foo_A or g__Foo_B) needs the "
		      "branch_length of node 16, which is NULL");
	}
	SECTION("a NaN length on a measured path") {
		CHECK(RecoveryError(labels, store, tree, LengthsOf(11, {{1, 1}, {2, 1}, {3, 1}, {4, std::nan("")}})) ==
		      "RecoverPolyphyleticNames: choosing a name for g__Foo at node 1 (g__Foo_A or g__Foo_B) needs the "
		      "branch_length of node 4, which is NaN");
	}
	SECTION("an infinite length on a measured path") {
		CHECK(RecoveryError(labels, store, tree,
		                    LengthsOf(11, {{1, 1}, {2, 1}, {3, std::numeric_limits<double>::infinity()}, {4, 2}})) ==
		      "RecoverPolyphyleticNames: choosing a name for g__Foo at node 1 (g__Foo_A or g__Foo_B) needs the "
		      "branch_length of node 3, which is infinite");
	}
}

// The root has no ancestor to look from: tax2tree fails on a root holding a name with a
// polyphyletic form elsewhere. Here the root keeps its name.
TEST_CASE("RecoverPolyphyleticNames never changes the root's names", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"Foo"}), UnderF1({"Foo_A"})});
	const auto labels = LabelsOf(store, 11, {{kU, "d__D1; p__P1; c__C1; o__O1; f__F1; g__Foo"}, {kA, "g__Foo_A"}});
	const auto recovered =
	    RecoverPolyphyleticNames(labels, store, TreeOf(kUvTree), std::vector<std::optional<double>>(11, 1.0));
	CHECK(LabelTexts(recovered.labels, store) == LabelTexts(labels, store));
	CHECK(recovered.recovered.empty());
}

// u and w both hold Foo; u is nearer v1's Foo_B and w nearer v2's Foo_C. Read as the stage found
// them, u becomes Foo_B and w Foo_C, as tax2tree has it. Were u's new name read when w is visited,
// u, at 1.2 from w, would be w's nearest candidate and w would become Foo_B.
TEST_CASE("RecoverPolyphyleticNames reads the labels as they were before the stage", "[taxonomy_decorator]") {
	// A(0) [d..f__F1] +-- X(1) [] +-- u(3) [g__Foo], v1(4) [g__Foo_B]
	//                 +-- Y(2) [] +-- w(5) [g__Foo], v2(6) [g__Foo_C]
	const auto store = StoreOf({UnderF1({"Foo"}), UnderF1({"Foo_B"}), UnderF1({"Foo_C"})});
	const auto labels = LabelsOf(
	    store, 15,
	    {{0, "d__D1; p__P1; c__C1; o__O1; f__F1"}, {3, "g__Foo"}, {4, "g__Foo_B"}, {5, "g__Foo"}, {6, "g__Foo_C"}});
	// u to v1: 0.1 + 1 = 1.1, to v2: 0.1 + 0.05 + 0.05 + 1 = 1.2; w to v2: 2, to v1: 2.1.
	const auto recovered =
	    RecoverPolyphyleticNames(labels, store, TreeOf({kNoParent, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6}),
	                             LengthsOf(15, {{1, 0.05}, {2, 0.05}, {3, 0.1}, {4, 1}, {5, 1}, {6, 1}}));
	auto expected = LabelTexts(labels, store);
	expected[3] = "g__Foo_B";
	expected[5] = "g__Foo_C";
	CHECK(LabelTexts(recovered.labels, store) == expected);
	CHECK(RecoveryTexts(recovered.recovered, store) ==
	      std::vector<std::string> {"3 g Foo -> Foo_B", "5 g Foo -> Foo_C"});
}

// A form is a name with a letters suffix (PolyphyleticBase in kLetters), at the same rank, whose base
// is the name itself. tax2tree's letters pattern is anchored only at the start, so there
// Candidatus takes Candidatus_Foo.
TEST_CASE("RecoverPolyphyleticNames takes only a polyphyletic form of the name, at its rank", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"Baci"}),
	                            UnderF1({"Bacillus_A"}),
	                            UnderF1({"Foo"}),
	                            UnderF1({"Foo_1"}),
	                            UnderF1({"Foo_A"}),
	                            UnderF1({"Candidatus"}),
	                            UnderF1({"Candidatus_Foo"}),
	                            {"D1", "P1", "C1", "O1", "Foo_B"},
	                            UnderF1({"Other"})});
	struct Case {
		std::string a, b, a_after;
	};
	const Case cases[] = {{"g__Foo", "g__Foo_A", "g__Foo_A"},
	                      {"g__Baci", "g__Bacillus_A", "g__Baci"},
	                      {"g__Foo", "g__Foo_1", "g__Foo"},
	                      {"g__Candidatus", "g__Candidatus_Foo", "g__Candidatus"},
	                      {"g__Foo", "f__Foo_B", "g__Foo"}};
	for (const auto &[a, b, a_after] : cases) {
		INFO(a << " beside " << b);
		const auto recovered = RecoverPolyphyleticNames(
		    LabelsOf(store, 11, {{kU, "d__D1; p__P1; c__C1; o__O1; f__F1"}, {kA, a}, {kB, b}, {kC, "g__Other"}}), store,
		    TreeOf(kUvTree), std::vector<std::optional<double>>(11, 1.0));
		CHECK(LabelText(recovered.labels[kA], store) == a_after);
	}
}

// Were T1 renamed T1_A, the genomes below A, whose rows name T1, would emit a strain they do not
// carry. The species on the same label still takes its form.
TEST_CASE("RecoverPolyphyleticNames never renames a strain", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"G1", "G1 s1", "T1"}), UnderF1({"G1", "G1 s1_A", "T1_A"})});
	const auto recovered = RecoverPolyphyleticNames(
	    LabelsOf(
	        store, 11,
	        {{kU, "d__D1; p__P1; c__C1; o__O1; f__F1; g__G1"}, {kA, "s__G1 s1; t__T1"}, {kB, "s__G1 s1_A; t__T1_A"}}),
	    store, TreeOf(kUvTree), std::vector<std::optional<double>>(11, 1.0));
	CHECK(LabelText(recovered.labels[kA], store) == "s__G1 s1_A; t__T1");
	CHECK(RecoveryTexts(recovered.recovered, store) == std::vector<std::string> {"3 s G1 s1 -> G1 s1_A"});
}

TEST_CASE("RecoverPolyphyleticNames rejects inputs of the wrong size", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"Foo"})});
	const auto tree = TreeOf(kUvTree);
	const auto labels = LabelsOf(store, 11, {});
	const std::vector<int64_t> ids(10, 1);
	CHECK_THROWS_AS(RecoverPolyphyleticNames(LabelsOf(store, 10, {}), store, tree, LengthsOf(11, {})),
	                std::invalid_argument);
	CHECK_THROWS_AS(RecoverPolyphyleticNames(labels, store, tree, LengthsOf(10, {})), std::invalid_argument);
	CHECK_THROWS_AS(RecoverPolyphyleticNames(labels, store, tree, LengthsOf(11, {}), &ids), std::invalid_argument);
	const std::vector<int64_t> more_ids(12, 1);
	CHECK_THROWS_AS(RecoverPolyphyleticNames(LabelsOf(store, 12, {}), store, tree, LengthsOf(11, {})),
	                std::invalid_argument);
	CHECK_THROWS_AS(RecoverPolyphyleticNames(labels, store, tree, LengthsOf(12, {})), std::invalid_argument);
	CHECK_THROWS_AS(RecoverPolyphyleticNames(labels, store, tree, LengthsOf(11, {}), &more_ids), std::invalid_argument);
	CHECK_THROWS_WITH(RecoverPolyphyleticNames(LabelsOf(store, 12, {}), store, tree, LengthsOf(10, {})),
	                  "RecoverPolyphyleticNames: 12 labels, 10 lengths and no node ids for a tree of 11 nodes");
}

namespace {
// A removal as text, "1 [g__G2] f different: expected F2, held F1 at 0": the node, the label it
// lost, the first conflicting rank's letter, the conflict, the taxonomy's name there, and the
// shallowest holder of that rank on the path with its name.
std::string RemovalText(const LabelRemoval &removal, const TaxonomyStore &store) {
	static const char *const kConflicts[] = {"different", "none", "twice"};
	std::string out = std::to_string(removal.node) + " [" + LabelText(removal.label, store) + "] " +
	                  kLineageRanks[removal.rank].letter + " " + kConflicts[static_cast<int>(removal.conflict)] +
	                  ": expected " + store.NameText(removal.rank, removal.expected);
	if (removal.holder != LabelRemoval::kNone) {
		out += ", held " + store.NameText(removal.rank, removal.held) + " at " + std::to_string(removal.holder);
	}
	return out;
}

std::vector<std::string> RemovalTexts(const std::vector<LabelRemoval> &removals, const TaxonomyStore &store) {
	std::vector<std::string> out;
	for (const auto &removal : removals) {
		out.push_back(RemovalText(removal, store));
	}
	return out;
}
} // namespace

// tax2tree leaves the root's label out of every path and compares lineages by position, so under a
// root named d__D1 every label is compared one rank off and removed, leaving each tip only its
// domain. Compared rank by rank with the root's label in the path, nothing conflicts.
TEST_CASE("CorrectLabels keeps a single-domain tree's labels below the domain", "[taxonomy_decorator]") {
	const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F1"}, {"D1", "P1", "C1", "O1", "F2"}, {"D1", "P1", "C2"}});
	const auto tree = TreeOf(kUvTree);
	const auto labels = LabelsOf(
	    store, 11, {{kU, "d__D1"}, {kV, "p__P1; c__C1; o__O1"}, {kA, "f__F1"}, {kB, "f__F2"}, {kC, "p__P1; c__C2"}});
	const auto corrected = CorrectLabels(labels, store, tree);
	CHECK(LabelTexts(corrected.labels, store) == LabelTexts(labels, store));
	CHECK(corrected.removals.empty());
}

// Promotion put G2 on v, whose backfilled family is F1, but G2 is a genus of F2: the conflict is at
// the family, held by v's own label, and the whole label goes, its order and family too. a and b
// held their species below G2; without v's label their paths hold nothing from the order down, so
// they go as well. Refilling the hole instead would put G2 back on a and on b, one genus on two
// nodes.
TEST_CASE("CorrectLabels removes a promoted name's whole label, and every label left below a hole",
          "[taxonomy_decorator]") {
	const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F1", "G1"},
	                            {"D1", "P1", "C1", "O1", "F2", "G2", "S2"},
	                            {"D1", "P1", "C1", "O1", "F2", "G2", "S3"}});
	const auto tree = TreeOf(kUvTree);
	const auto corrected = CorrectLabels(LabelsOf(store, 11,
	                                              {{kU, "d__D1; p__P1; c__C1"},
	                                               {kV, "o__O1; f__F1; g__G2"},
	                                               {kA, "s__S2"},
	                                               {kB, "s__S3"},
	                                               {kC, "o__O1; f__F1; g__G1"}}),
	                                     store, tree);
	CHECK(LabelTexts(corrected.labels, store) ==
	      TextsOf(11, {{kU, "d__D1; p__P1; c__C1"}, {kC, "o__O1; f__F1; g__G1"}}));
	CHECK(RemovalTexts(corrected.removals, store) ==
	      std::vector<std::string> {"1 [o__O1; f__F1; g__G2] f different: expected F2, held F1 at 1",
	                                "3 [s__S2] o none: expected O1", "4 [s__S3] o none: expected O1"});
}

// An inversion: C2 was placed on x, inside u's clade, named down to the order O1. C2 is a class of
// P2, and x's path holds P1 at the phylum (from u), so x's label goes, the phylum being the first
// rank that conflicts; the class held twice comes after it. u, y and z agree with the taxonomy.
TEST_CASE("CorrectLabels removes an inverted label at its first conflicting rank", "[taxonomy_decorator]") {
	// Nodes: b1 0, b2 1, x 2, a1-a3 3-5, u 6, y1-y6 7-12, y 13, z1-z3 14-16, z 17, root 18.
	const std::vector<uint32_t> parent {2, 2, 6, 6, 6, 6, 18, 13, 13, 13, 13, 13, 13, 18, 17, 17, 17, 18, kNoParent};
	const auto store = StoreOf({{"D1", "P2", "C2", "O2a"},
	                            {"D1", "P2", "C2", "O2b"},
	                            {"D1", "P1", "C1", "O1"},
	                            {"D1", "P1", "C9", "O9"},
	                            {"D1", "P2", "C3", "O3"}});
	const auto labels = LabelsOf(store, 19,
	                             {{2, "c__C2"},
	                              {6, "p__P1; c__C1; o__O1"},
	                              {13, "p__P1; c__C9; o__O9"},
	                              {17, "p__P2; c__C3; o__O3"},
	                              {18, "d__D1"}});
	const auto corrected = CorrectLabels(labels, store, TreeOf(parent));
	auto expected = LabelTexts(labels, store);
	expected[2] = "";
	CHECK(LabelTexts(corrected.labels, store) == expected);
	CHECK(RemovalTexts(corrected.removals, store) ==
	      std::vector<std::string> {"2 [c__C2] p different: expected P2, held P1 at 6"});
}

// Each node is judged against its path as the removals above it left it. tax2tree caches every
// path first, so a label below a removed one is still compared with it, and can survive or fall by
// a name that is no longer there.
TEST_CASE("CorrectLabels judges each node against its path after the removals above it", "[taxonomy_decorator]") {
	SECTION("a label relying on a removed one is removed, though a suffix-blind match held it") {
		// u(0) +-- v(2) +-- n(1) +-- t4, t5
		//      |        +-- t6
		//      +-- c(3) +-- t7, t8
		// n is numbered before v, so removals listed by node come in another order than preorder's.
		// Bacillus_A is a genus of F2, not of the path's F1, so v's label goes. With it there, n's
		// path held Bacillus_A at the genus, which is n's Bacillus, suffix aside; without it, n's path
		// has no genus and n's label goes too, rather than leave its tips a species with no genus.
		const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F1", "Bacillus", "Bacillus subtilis"},
		                            {"D1", "P1", "C1", "O1", "F2", "Bacillus_A"},
		                            {"D1", "P1", "C1", "O1", "F1", "Other"}});
		const auto tree = TreeOf({kNoParent, 2, 0, 0, 1, 1, 2, 3, 3});
		const auto corrected = CorrectLabels(LabelsOf(store, 9,
		                                              {{0, "d__D1; p__P1; c__C1; o__O1; f__F1"},
		                                               {2, "g__Bacillus_A"},
		                                               {1, "s__Bacillus subtilis"},
		                                               {3, "g__Other"}}),
		                                     store, tree);
		CHECK(LabelTexts(corrected.labels, store) ==
		      TextsOf(9, {{0, "d__D1; p__P1; c__C1; o__O1; f__F1"}, {3, "g__Other"}}));
		CHECK(RemovalTexts(corrected.removals, store) ==
		      std::vector<std::string> {"1 [s__Bacillus subtilis] g none: expected Bacillus",
		                                "2 [g__Bacillus_A] f different: expected F2, held F1 at 0"});
	}
	SECTION("a removal can leave a label below it in agreement") {
		// u(0) +-- v(1) +-- n(3) +-- t4, t5
		//      |        +-- t6
		//      +-- c(2) +-- t7, t8
		// F2 is a family of O2, not of the path's O1, so v's label goes. n, holding the family F1
		// below it, held the family twice on its path with v's label there, and agrees without it.
		const auto store =
		    StoreOf({{"D1", "P1", "C1", "O1", "F1"}, {"D1", "P1", "C1", "O2", "F2"}, {"D1", "P1", "C1", "O1", "F9"}});
		const auto tree = TreeOf({kNoParent, 0, 0, 1, 3, 3, 1, 2, 2});
		const auto corrected = CorrectLabels(
		    LabelsOf(store, 9, {{0, "d__D1; p__P1; c__C1; o__O1"}, {1, "f__F2"}, {3, "f__F1"}, {2, "f__F9"}}), store,
		    tree);
		CHECK(LabelTexts(corrected.labels, store) ==
		      TextsOf(9, {{0, "d__D1; p__P1; c__C1; o__O1"}, {3, "f__F1"}, {2, "f__F9"}}));
		CHECK(RemovalTexts(corrected.removals, store) ==
		      std::vector<std::string> {"1 [f__F2] o different: expected O2, held O1 at 0"});
	}
}

// tax2tree never judges the root (preorder(include_self=False)), so a name promoted onto the root
// that conflicts with the root's backfilled names stays there and reaches every tip.
TEST_CASE("CorrectLabels judges the root's own label", "[taxonomy_decorator]") {
	const auto store = StoreOf({{"D1", "P1", "C1"}, {"D2", "P2"}});
	const auto corrected = CorrectLabels(LabelsOf(store, 11, {{kU, "d__D1; p__P2"}}), store, TreeOf(kUvTree));
	CHECK(LabelTexts(corrected.labels, store) == TextsOf(11, {}));
	CHECK(RemovalTexts(corrected.removals, store) ==
	      std::vector<std::string> {"0 [d__D1; p__P2] d different: expected D2, held D1 at 0"});
}

// Suffixes are set aside on both sides, letters or digits, as tax2tree does: a genus Foo_A on the
// path is the taxonomy's Foo or Foo_B, and a family Fam_1 is its Fam. Only the suffix is: tax2tree
// reads Candidatus_Foo and Candidatus_Bar as one genus, Candidatus, and would keep n.
TEST_CASE("CorrectLabels matches names whatever their suffixes, and nothing else", "[taxonomy_decorator]") {
	SECTION("a suffix of letters or digits, on either side") {
		const auto store = StoreOf({{"D1", "P1", "C1", "O1", "Fam", "Foo", "Foo bar"},
		                            {"D1", "P1", "C1", "O1", "Fam_1", "Foo_A"},
		                            {"D1", "P1", "C1", "O1", "Fam_1", "Foo_B", "Foo_B baz"}});
		const auto labels = LabelsOf(
		    store, 11,
		    {{kU, "d__D1; p__P1; c__C1; o__O1; f__Fam_1"}, {kV, "g__Foo_A"}, {kA, "s__Foo bar"}, {kB, "s__Foo_B baz"}});
		const auto corrected = CorrectLabels(labels, store, TreeOf(kUvTree));
		CHECK(LabelTexts(corrected.labels, store) == LabelTexts(labels, store));
		CHECK(corrected.removals.empty());
	}
	SECTION("Candidatus_Foo is not Candidatus_Bar") {
		const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F1", "Candidatus_Foo"},
		                            {"D1", "P1", "C1", "O1", "F1", "Candidatus_Bar", "Candidatus_Bar x"}});
		const auto corrected = CorrectLabels(
		    LabelsOf(
		        store, 11,
		        {{kU, "d__D1; p__P1; c__C1; o__O1; f__F1"}, {kV, "g__Candidatus_Foo"}, {kA, "s__Candidatus_Bar x"}}),
		    store, TreeOf(kUvTree));
		CHECK(LabelTexts(corrected.labels, store) ==
		      TextsOf(11, {{kU, "d__D1; p__P1; c__C1; o__O1; f__F1"}, {kV, "g__Candidatus_Foo"}}));
		CHECK(RemovalTexts(corrected.removals, store) ==
		      std::vector<std::string> {
		          "3 [s__Candidatus_Bar x] g different: expected Candidatus_Bar, held Candidatus_Foo at 1"});
	}
}

// A rank held by two labels on a path is a conflict, even when both hold the same name: the tips
// below would get two names there. It is reported as held twice, before any difference at that
// rank: b's C2 differs from u's C1 too.
TEST_CASE("CorrectLabels removes a label holding a rank its path already holds", "[taxonomy_decorator]") {
	const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F9"}, {"D1", "P1", "C2"}});
	const auto corrected = CorrectLabels(
	    LabelsOf(store, 11, {{kU, "d__D1; p__P1; c__C1; o__O1"}, {kA, "c__C1"}, {kB, "c__C2"}, {kC, "f__F9"}}), store,
	    TreeOf(kUvTree));
	CHECK(LabelTexts(corrected.labels, store) == TextsOf(11, {{kU, "d__D1; p__P1; c__C1; o__O1"}, {kC, "f__F9"}}));
	CHECK(RemovalTexts(corrected.removals, store) ==
	      std::vector<std::string> {"3 [c__C1] c twice: expected C1, held C1 at 0",
	                                "4 [c__C2] c twice: expected C2, held C1 at 0"});
}

namespace {
// Text labels of n nodes; unlisted nodes have empty labels.
std::vector<std::vector<LabelPart>> PartLabelsOf(size_t n,
                                                 std::initializer_list<std::pair<uint32_t, std::string>> labels) {
	std::vector<std::vector<LabelPart>> out(n);
	for (const auto &[node, text] : labels) {
		out[node] = PartsFrom(text);
	}
	return out;
}

std::vector<std::string> PartTexts(const std::vector<std::vector<LabelPart>> &labels) {
	std::vector<std::string> out;
	for (const auto &label : labels) {
		out.push_back(PartText(label));
	}
	return out;
}

// "3 Bacillus subtilis -> Bacillus_A subtilis"
std::vector<std::string> BinomialTexts(const std::vector<BinomialCorrection> &corrected) {
	std::vector<std::string> out;
	for (const auto &c : corrected) {
		out.push_back(std::to_string(c.node) + " " + c.from + " -> " + c.to);
	}
	return out;
}

// "2 f F 3": the node, the rank's letter, the name and its number.
std::vector<std::string> NumberingTexts(const std::vector<NameNumbering> &numbered) {
	std::vector<std::string> out;
	for (const auto &n : numbered) {
		out.push_back(std::to_string(n.node) + " " + kLineageRanks[n.rank].letter + " " + n.name + " " +
		              std::to_string(n.number));
	}
	return out;
}

// u(0) [d..f] +-- n1(1) +-- t5, t6
//             +-- n2(2) +-- t7, t8
//             +-- n3(3) +-- t9, t10
//             +-- n4(4) +-- t11, t12
const std::vector<uint32_t> kStarTree {kNoParent, 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4};
} // namespace

// The species on the label that holds the genus: tax2tree looks for the genus on the ancestors only,
// so it leaves "g__Bacillus_A; s__Bacillus subtilis" as it is, a species of Bacillus under
// Bacillus_A.
TEST_CASE("CorrectSpeciesBinomials reads the genus on the node's own label", "[taxonomy_decorator]") {
	const auto labels = PartLabelsOf(11, {{kU, "d__Bacteria; p__Firmicutes; c__Bacilli"},
	                                      {kV, "o__Bacillales"},
	                                      {kA, "g__Bacillus_A; s__Bacillus subtilis"},
	                                      {kC, "o__Other"}});
	const auto corrected = CorrectSpeciesBinomials(labels, TreeOf(kUvTree));
	auto expected = PartTexts(labels);
	expected[kA] = "g__Bacillus_A; s__Bacillus_A subtilis";
	CHECK(PartTexts(corrected.labels) == expected);
	CHECK(BinomialTexts(corrected.corrected) ==
	      std::vector<std::string> {"3 Bacillus subtilis -> Bacillus_A subtilis"});
}

// The species s below the genus Bacillus_A, as tax2tree has it. A species takes the genus only when
// its genus part is another form of it: the same base in kLetters, compared exactly. tax2tree
// compares by substring and splits at the first underscore, so there "Baci_A" rewrites "Bacillus
// subtilis" and "Bacillus_A" rewrites "Bacillus_1 subtilis"; and it raises on a species with no
// space.
TEST_CASE("CorrectSpeciesBinomials gives a species the polyphyletic form of its genus", "[taxonomy_decorator]") {
	// u(0) [d..f] +-- g(1) [g__<genus>] +-- s(3) [s__<species>] +-- t4, t5
	//             |                     +-- t6
	//             +-- c(2) [g__Other]   +-- t7, t8
	struct Case {
		std::string genus, species, after;
	};
	const Case cases[] = {
	    {"Bacillus_A", "Bacillus subtilis", "Bacillus_A subtilis"},
	    {"Bacillus_A", "Bacillus_B subtilis", "Bacillus_A subtilis"},
	    {"Bacillus_A", "Bacillus subtilis_C", "Bacillus_A subtilis_C"},
	    {"Bacillus_AB", "Bacillus subtilis", "Bacillus_AB subtilis"},
	    {"Bacillus_A", "Bacillus_A subtilis", "Bacillus_A subtilis"},
	    {"Bacillus_A", "Paenibacillus subtilis", "Paenibacillus subtilis"},
	    {"Bacillus_A", "Bacillus_1 subtilis", "Bacillus_1 subtilis"},
	    {"Bacillus_A", "Bacillus", "Bacillus"},
	    {"Baci_A", "Bacillus subtilis", "Bacillus subtilis"},
	    {"Bacillus", "Bacillus_A subtilis", "Bacillus_A subtilis"},
	    {"Bacillus_1", "Bacillus subtilis", "Bacillus subtilis"},
	};
	const std::string u = "d__D1; p__P1; c__C1; o__O1; f__F1";
	for (const auto &[genus, species, after] : cases) {
		INFO(species << " under " << genus);
		const auto corrected = CorrectSpeciesBinomials(
		    PartLabelsOf(9, {{0, u}, {1, "g__" + genus}, {3, "s__" + species}, {2, "g__Other"}}),
		    TreeOf({kNoParent, 0, 0, 1, 3, 3, 1, 2, 2}));
		CHECK(PartTexts(corrected.labels) ==
		      TextsOf(9, {{0, u}, {1, "g__" + genus}, {3, "s__" + after}, {2, "g__Other"}}));
		if (after == species) {
			CHECK(corrected.corrected.empty());
		} else {
			CHECK(BinomialTexts(corrected.corrected) == std::vector<std::string> {"3 " + species + " -> " + after});
		}
	}
}

// tax2tree skips the root (postorder(include_self=False)).
TEST_CASE("CorrectSpeciesBinomials corrects the root's species too", "[taxonomy_decorator]") {
	const auto corrected = CorrectSpeciesBinomials(
	    PartLabelsOf(11, {{kU, "d__D1; p__P1; c__C1; o__O1; f__F1; g__Bacillus_A; s__Bacillus subtilis"}}),
	    TreeOf(kUvTree));
	CHECK(PartTexts(corrected.labels) ==
	      TextsOf(11, {{kU, "d__D1; p__P1; c__C1; o__O1; f__F1; g__Bacillus_A; s__Bacillus_A subtilis"}}));
	CHECK(BinomialTexts(corrected.corrected) ==
	      std::vector<std::string> {"0 Bacillus subtilis -> Bacillus_A subtilis"});
}

// With two genera on the path, the species reads the nearer.
TEST_CASE("CorrectSpeciesBinomials reads the nearest genus on the path", "[taxonomy_decorator]") {
	// u(0) +-- g1(1) [g__Bacillus_B] +-- g2(3) [g__Bacillus_A] +-- s(4) [s__Bacillus subtilis] +-- t5, t6
	//      |                         |                         +-- t10
	//      |                         +-- t7
	//      +-- c(2) +-- t8, t9
	const std::string u = "d__D1; p__P1; c__C1; o__O1; f__F1";
	const auto corrected = CorrectSpeciesBinomials(
	    PartLabelsOf(11, {{0, u}, {1, "g__Bacillus_B"}, {3, "g__Bacillus_A"}, {4, "s__Bacillus subtilis"}}),
	    TreeOf({kNoParent, 0, 0, 1, 3, 4, 4, 1, 2, 2, 3}));
	CHECK(BinomialTexts(corrected.corrected) ==
	      std::vector<std::string> {"4 Bacillus subtilis -> Bacillus_A subtilis"});
}

// A tip's label is its id, not a name the stage reads: a genus there is no genus of the tip's, and a
// species there is not rewritten.
TEST_CASE("CorrectSpeciesBinomials ignores a tip's label", "[taxonomy_decorator]") {
	// u(0) +-- g(1) [g__Bacillus_A] +-- s(3) +-- t4 [s__Bacillus subtilis], t5
	//      |                        +-- t6
	//      +-- c(2) +-- t7 [g__Bacillus_A; s__Bacillus cereus], t8
	const auto labels = PartLabelsOf(9, {{0, "d__D1; p__P1; c__C1; o__O1; f__F1"},
	                                     {1, "g__Bacillus_A"},
	                                     {4, "s__Bacillus subtilis"},
	                                     {7, "g__Bacillus_A; s__Bacillus cereus"}});
	const auto corrected = CorrectSpeciesBinomials(labels, TreeOf({kNoParent, 0, 0, 1, 3, 3, 1, 2, 2}));
	CHECK(PartTexts(corrected.labels) == PartTexts(labels));
	CHECK(corrected.corrected.empty());
}

// The numbers follow preorder, children by ascending node, which is how the tree reads, not how its
// nodes happen to be numbered: in kUvTree, c (2) comes after a (3) and b (4). A name held once, as
// G and the root's names, is left alone. tax2tree appends assign_ids' node ids instead.
TEST_CASE("MakeNamesUnique numbers a name held on several nodes, in preorder", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"G"})});
	const std::string u = "d__D1; p__P1; c__C1; o__O1";
	const auto unique = MakeNamesUnique(PartLabelsOf(11, {{kU, u}, {kA, "f__F; g__G"}, {kB, "f__F"}, {kC, "f__F"}}),
	                                    store, TreeOf(kUvTree));
	CHECK(PartTexts(unique.labels) == TextsOf(11, {{kU, u}, {kA, "f__F_1; g__G"}, {kB, "f__F_2"}, {kC, "f__F_3"}}));
	CHECK(NumberingTexts(unique.numbered) == std::vector<std::string> {"2 f F 3", "3 f F 1", "4 f F 2"});
}

// A number is skipped when its name is already a name at that rank, in the taxonomy (F_1) or on a
// label (F_2), so numbering never makes two taxa one.
TEST_CASE("MakeNamesUnique skips a number whose name is taken", "[taxonomy_decorator]") {
	const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F_1"}});
	const std::string u = "d__D1; p__P1; c__C1; o__O1";
	const auto unique = MakeNamesUnique(
	    PartLabelsOf(13, {{0, u}, {1, "f__F"}, {2, "f__F_2"}, {3, "f__F"}, {4, "f__F"}}), store, TreeOf(kStarTree));
	CHECK(PartTexts(unique.labels) ==
	      TextsOf(13, {{0, u}, {1, "f__F_3"}, {2, "f__F_2"}, {3, "f__F_4"}, {4, "f__F_5"}}));
	CHECK(NumberingTexts(unique.numbered) == std::vector<std::string> {"1 f F 3", "3 f F 4", "4 f F 5"});
}

// A family X and a genus X are two names: each is numbered on its own, and the taxonomy's genus X_1
// takes no number from the family.
TEST_CASE("MakeNamesUnique numbers each rank apart", "[taxonomy_decorator]") {
	const auto store = StoreOf({{"D1", "P1", "C1", "O1", "F9", "X_1"}});
	const std::string u = "d__D1; p__P1; c__C1; o__O1";
	const auto unique = MakeNamesUnique(PartLabelsOf(13, {{0, u}, {1, "f__X"}, {2, "f__X"}, {3, "g__X"}, {4, "g__X"}}),
	                                    store, TreeOf(kStarTree));
	CHECK(PartTexts(unique.labels) ==
	      TextsOf(13, {{0, u}, {1, "f__X_1"}, {2, "f__X_2"}, {3, "g__X_2"}, {4, "g__X_3"}}));
	CHECK(NumberingTexts(unique.numbered) == std::vector<std::string> {"1 f X 1", "2 f X 2", "3 g X 2", "4 g X 3"});
}

// A tip's label is its id: a name there is neither counted nor numbered.
TEST_CASE("MakeNamesUnique ignores a tip's label", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"G"})});
	SECTION("not counted: G on one internal node and two tips is held once") {
		const auto labels = PartLabelsOf(13, {{1, "g__G"}, {5, "g__G"}, {7, "g__G"}});
		const auto unique = MakeNamesUnique(labels, store, TreeOf(kStarTree));
		CHECK(PartTexts(unique.labels) == PartTexts(labels));
		CHECK(unique.numbered.empty());
	}
	SECTION("not numbered: G on two internal nodes is numbered there, and the tip between them keeps G") {
		const auto unique =
		    MakeNamesUnique(PartLabelsOf(13, {{1, "g__G"}, {5, "g__G"}, {2, "g__G"}}), store, TreeOf(kStarTree));
		CHECK(PartTexts(unique.labels) == TextsOf(13, {{1, "g__G_1"}, {5, "g__G"}, {2, "g__G_2"}}));
		CHECK(NumberingTexts(unique.numbered) == std::vector<std::string> {"1 g G 1", "2 g G 2"});
	}
}

// The root is one of the nodes, first in preorder; and a name the taxonomy lacks, as binomial
// correction makes, is numbered like any other.
TEST_CASE("MakeNamesUnique counts the root and names the taxonomy lacks", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"G"})});
	const auto unique = MakeNamesUnique(PartLabelsOf(13, {{0, "d__D1; p__P1; c__C1; o__O1; f__F"},
	                                                      {1, "f__F"},
	                                                      {2, "s__Bacillus_A subtilis"},
	                                                      {3, "s__Bacillus_A subtilis"}}),
	                                    store, TreeOf(kStarTree));
	CHECK(PartTexts(unique.labels) == TextsOf(13, {{0, "d__D1; p__P1; c__C1; o__O1; f__F_1"},
	                                               {1, "f__F_2"},
	                                               {2, "s__Bacillus_A subtilis_1"},
	                                               {3, "s__Bacillus_A subtilis_2"}}));
	CHECK(NumberingTexts(unique.numbered) ==
	      std::vector<std::string> {"0 f F 1", "1 f F 2", "2 s Bacillus_A subtilis 1", "3 s Bacillus_A subtilis 2"});
}

// Each stage reads a node's label by its index, so labels made for another tree are an error, not
// a read past their end. CorrectDecoration runs CorrectLabels whatever its options, so it rejects
// them with recovery off too.
TEST_CASE("The correction stages reject labels for another tree", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"Foo"})});
	const auto tree = TreeOf(kUvTree);
	const auto check = [&](size_t n) {
		const std::string count = std::to_string(n) + " labels for a tree of 11 nodes";
		CHECK_THROWS_WITH(CorrectLabels(LabelsOf(store, n, {}), store, tree), "CorrectLabels: " + count);
		CHECK_THROWS_WITH(CorrectSpeciesBinomials(std::vector<std::vector<LabelPart>>(n), tree),
		                  "CorrectSpeciesBinomials: " + count);
		CHECK_THROWS_WITH(MakeNamesUnique(std::vector<std::vector<LabelPart>>(n), store, tree),
		                  "MakeNamesUnique: " + count);
		CHECK_THROWS_WITH(CorrectDecoration(LabelsOf(store, n, {}), store, tree, {}), "CorrectLabels: " + count);
	};
	SECTION("more labels than nodes") {
		check(12);
	}
	SECTION("fewer labels than nodes") {
		check(10);
	}
}

// Correction judges the names recovery gave: a's Foo becomes b's Foo_A, a genus of F2, which a's
// path, holding F1, contradicts. Corrected first, a's Foo would agree and stay, and b, removed,
// would leave recovery no form to take.
TEST_CASE("CorrectDecoration corrects the names recovery gave", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"Foo"}), {"D1", "P1", "C1", "O1", "F2", "Foo_A"}, UnderF1({"Other"})});
	const std::string u = "d__D1; p__P1; c__C1; o__O1; f__F1";
	const auto labels = LabelsOf(store, 11, {{kU, u}, {kA, "g__Foo"}, {kB, "g__Foo_A"}, {kC, "g__Other"}});
	const auto tree = TreeOf(kUvTree);
	const std::vector<std::optional<double>> lengths(11, 1.0);
	SECTION("with recovery") {
		const auto corrected = CorrectDecoration(labels, store, tree, {true, true, true}, lengths);
		CHECK(PartTexts(corrected.labels) == TextsOf(11, {{kU, u}, {kC, "g__Other"}}));
		CHECK(RecoveryTexts(corrected.recovered, store) == std::vector<std::string> {"3 g Foo -> Foo_A"});
		CHECK(RemovalTexts(corrected.removals, store) ==
		      std::vector<std::string> {"3 [g__Foo_A] f different: expected F2, held F1 at 0",
		                                "4 [g__Foo_A] f different: expected F2, held F1 at 0"});
	}
	SECTION("without recovery, the default") {
		const auto corrected = CorrectDecoration(labels, store, tree, CorrectionOptions {});
		CHECK(PartTexts(corrected.labels) == TextsOf(11, {{kU, u}, {kA, "g__Foo"}, {kC, "g__Other"}}));
		CHECK(corrected.recovered.empty());
		CHECK(RemovalTexts(corrected.removals, store) ==
		      std::vector<std::string> {"4 [g__Foo_A] f different: expected F2, held F1 at 0"});
	}
}

// Binomial correction comes before uniquing: a's species becomes Bacillus_A subtilis, b's name,
// and the two are then numbered. tax2tree numbers first, when the two names still differ, and
// leaves two nodes named Bacillus_A subtilis. Each option turned off skips its stage alone.
TEST_CASE("CorrectDecoration numbers the species binomial correction gave", "[taxonomy_decorator]") {
	const auto store = StoreOf({UnderF1({"Bacillus", "Bacillus subtilis"}),
	                            UnderF1({"Bacillus_A", "Bacillus_A subtilis"}), UnderF1({"Other"})});
	const std::string u = "d__D1; p__P1; c__C1; o__O1; f__F1";
	const auto labels = LabelsOf(store, 11,
	                             {{kU, u},
	                              {kV, "g__Bacillus_A"},
	                              {kA, "s__Bacillus subtilis"},
	                              {kB, "s__Bacillus_A subtilis"},
	                              {kC, "g__Other"}});
	const auto tree = TreeOf(kUvTree);
	const auto with = [&](const std::string &a, const std::string &b) {
		return TextsOf(11, {{kU, u}, {kV, "g__Bacillus_A"}, {kA, a}, {kB, b}, {kC, "g__Other"}});
	};
	SECTION("both stages, the default") {
		const auto corrected = CorrectDecoration(labels, store, tree, CorrectionOptions {});
		CHECK(PartTexts(corrected.labels) == with("s__Bacillus_A subtilis_1", "s__Bacillus_A subtilis_2"));
		CHECK(corrected.removals.empty());
		CHECK(BinomialTexts(corrected.binomials) ==
		      std::vector<std::string> {"3 Bacillus subtilis -> Bacillus_A subtilis"});
		CHECK(NumberingTexts(corrected.numbered) ==
		      std::vector<std::string> {"3 s Bacillus_A subtilis 1", "4 s Bacillus_A subtilis 2"});
	}
	SECTION("without binomial correction") {
		const auto corrected = CorrectDecoration(labels, store, tree, {false, false, true});
		CHECK(PartTexts(corrected.labels) == with("s__Bacillus subtilis", "s__Bacillus_A subtilis"));
		CHECK(corrected.binomials.empty());
		CHECK(corrected.numbered.empty());
	}
	SECTION("without uniquing") {
		const auto corrected = CorrectDecoration(labels, store, tree, {false, true, false});
		CHECK(PartTexts(corrected.labels) == with("s__Bacillus_A subtilis", "s__Bacillus_A subtilis"));
		CHECK(BinomialTexts(corrected.binomials) ==
		      std::vector<std::string> {"3 Bacillus subtilis -> Bacillus_A subtilis"});
		CHECK(corrected.numbered.empty());
	}
}

namespace {
std::vector<LabelPart> Parts(std::initializer_list<std::pair<size_t, std::string>> parts) {
	std::vector<LabelPart> out;
	for (const auto &[rank, name] : parts) {
		out.push_back({rank, name});
	}
	return out;
}

// Each tip's lineage as "tip: name|name|...", eight fields, empty where no label gives the rank.
std::vector<std::string> LineageTexts(const EmittedLineages &emitted,
                                      const std::vector<std::vector<LabelPart>> &labels) {
	std::vector<std::string> out;
	for (size_t i = 0; i < emitted.tips.size() && i < emitted.holders.size(); i++) {
		std::string line = std::to_string(emitted.tips[i]) + ": ";
		for (size_t r = 0; r < kLineageRanks.size(); r++) {
			if (r > 0) {
				line += "|";
			}
			line += HolderName(labels, emitted.holders[i][r], r);
		}
		out.push_back(line);
	}
	return out;
}

std::string ParseError(std::string_view label) {
	try {
		ParseNodeLabel(label);
	} catch (const std::invalid_argument &e) {
		return e.what();
	}
	return "";
}
} // namespace

// Labels come from FormatLabel, from other tools, and from hand editing, so spacing after ';'
// varies and ranks need not come in order: each component is placed by its letter. k is the
// domain's letter in trees labeled with kingdoms.
TEST_CASE("ParseNodeLabel reads components by their rank letter", "[taxonomy_decorator]") {
	CHECK(ParseNodeLabel("f__A; g__B") == Parts({{kFamily, "A"}, {kGenus, "B"}}));
	CHECK(ParseNodeLabel("f__A;g__B") == Parts({{kFamily, "A"}, {kGenus, "B"}}));
	CHECK(ParseNodeLabel(" f__A ;\tg__B ") == Parts({{kFamily, "A"}, {kGenus, "B"}}));
	CHECK(ParseNodeLabel("f__A\f;\vg__B") == Parts({{kFamily, "A"}, {kGenus, "B"}}));
	CHECK(ParseNodeLabel("g__B; f__A") == Parts({{kFamily, "A"}, {kGenus, "B"}}));
	CHECK(ParseNodeLabel("k__Bacteria") == Parts({{kDomain, "Bacteria"}}));
	CHECK(ParseNodeLabel("g__Escherichia; s__Escherichia coli; t__K-12") ==
	      Parts({{kGenus, "Escherichia"}, {kSpecies, "Escherichia coli"}, {kStrain, "K-12"}}));
	CHECK(ParseNodeLabel("g__[Eubacterium]") == Parts({{kGenus, "[Eubacterium]"}}));
	CHECK(ParseNodeLabel("").empty());
}

// An empty name says the label has no name at that rank, as in Greengenes' "g__; s__", so long as
// the label names no deeper rank; above a named rank it is a gap, and the label is malformed. The
// error names the shallowest empty component, the one the deeper names leave a gap below.
TEST_CASE("ParseNodeLabel reads an empty name below every named rank as no name", "[taxonomy_decorator]") {
	CHECK(ParseNodeLabel("f__").empty());
	CHECK(ParseNodeLabel("g__; s__").empty());
	CHECK(ParseNodeLabel("p__B; c__") == Parts({{kPhylum, "B"}}));
	CHECK(ParseNodeLabel("s__; g__G") == Parts({{kGenus, "G"}}));
	for (const std::string_view gap : {"p__B; c__; o__D", "o__D; c__", "c__; f__; g__G", "s__; c__; o__D"}) {
		INFO(gap);
		const std::string error = ParseError(gap);
		CHECK_THAT(error, ContainsSubstring(std::string(gap)));
		CHECK_THAT(error, ContainsSubstring("\"c__\"") && ContainsSubstring("gap"));
	}
}

// The ranks a label names are contiguous: decoration fills every rank between a node's name and its
// named ancestor's from the taxonomy, so a label that leaves one out is malformed, like an empty
// name above a named rank. The error names the component below the rank left out.
TEST_CASE("ParseNodeLabel rejects a label that leaves out a rank between two it names", "[taxonomy_decorator]") {
	const std::pair<std::string_view, std::string_view> cases[] = {
	    {"p__B; o__D", "o__D"},
	    {"o__D; p__B", "o__D"},
	    {"d__Bacteria; s__Escherichia coli; t__K-12", "s__Escherichia coli"},
	};
	for (const auto &[label, component] : cases) {
		INFO(label);
		const std::string error = ParseError(label);
		CHECK_THAT(error, ContainsSubstring(std::string(label)));
		CHECK_THAT(error, ContainsSubstring("\"" + std::string(component) + "\"") && ContainsSubstring("gap"));
	}
}

// A label that cannot be read is an error naming it and the component, never a guess: tax2tree
// indexes a rank table with the first character and fails with a KeyError, or reads "x__" as a
// name. A name may not start with whitespace, as no taxonomy name does, or with a rank prefix of
// its own; whitespace at either end of a component is trimmed.
TEST_CASE("ParseNodeLabel rejects a malformed label, naming it", "[taxonomy_decorator]") {
	const std::pair<std::string_view, std::string_view> cases[] = {
	    {"x__A", "x__A"},       {"D__A", "D__A"},     {"fA", "fA"},           {"f_A", "f_A"},
	    {"f__ A", "f__ A"},     {"f__A;", ""},        {"f__A; f__B", "f__B"}, {"c__; c__C", "c__C"},
	    {"d__A; k__B", "k__B"}, {"f__\vA", "f__\vA"}, {"c__c__A", "c__c__A"},
	};
	for (const auto &[label, component] : cases) {
		INFO(label);
		const std::string error = ParseError(label);
		CHECK_THAT(error, ContainsSubstring(std::string(label)));
		CHECK_THAT(error, ContainsSubstring("\"" + std::string(component) + "\""));
	}
}

// The text form of a label is the one tax2tree writes: names in rank order, each after its
// letter, joined by "; ".
TEST_CASE("FormatLabel writes names in rank order with their letters", "[taxonomy_decorator]") {
	const auto store = StoreOf({{"Bacteria", "Pseudomonadota", "Gammaproteobacteria", "Enterobacterales",
	                             "Enterobacteriaceae", "Escherichia", "Escherichia coli"}});
	CHECK(FormatLabel(LabelFrom(store, "d__Bacteria; p__Pseudomonadota"), store) == "d__Bacteria; p__Pseudomonadota");
	CHECK(FormatLabel(LabelFrom(store, "g__Escherichia; s__Escherichia coli"), store) ==
	      "g__Escherichia; s__Escherichia coli");
	CHECK(FormatLabel(LabelFrom(store, "d__Bacteria"), store) == "d__Bacteria");
	CHECK(FormatLabel({}, store).empty());
}

// The stages after promotion make names the taxonomy lacks ("Bacillaceae_G_1"), so their labels are
// text; tree_decorate writes them as it writes a label of the taxonomy's names, and tree_lineages
// reads them back with ParseNodeLabel.
TEST_CASE("FormatLabel writes a text label as it writes a label of names", "[taxonomy_decorator]") {
	const auto store = StoreOf({{"Bacteria", "Pseudomonadota", "Gammaproteobacteria", "Enterobacterales",
	                             "Enterobacteriaceae", "Escherichia", "Escherichia coli"}});
	CHECK(FormatLabel(Parts({{kGenus, "Escherichia"}, {kSpecies, "Escherichia coli"}})) ==
	      FormatLabel(LabelFrom(store, "g__Escherichia; s__Escherichia coli"), store));
	CHECK(FormatLabel(std::vector<LabelPart> {}).empty());
	for (const auto &parts : {Parts({{kFamily, "Bacillaceae_G_1"}, {kGenus, "Bacillus"}}), Parts({{kDomain, "D"}}),
	                          Parts({{kSpecies, "Bacillus_A cereus"}, {kStrain, "K-12"}})}) {
		const std::string text = FormatLabel(parts);
		INFO(text);
		CHECK(ParseNodeLabel(text) == parts);
	}
	CHECK(FormatLabel(Parts({{kFamily, "Bacillaceae_G_1"}, {kGenus, "Bacillus"}})) ==
	      "f__Bacillaceae_G_1; g__Bacillus");
}

TEST_CASE("PartAt finds the part of a label at a rank", "[taxonomy_decorator]") {
	auto label = Parts({{kFamily, "F"}, {kGenus, "G"}});
	REQUIRE(PartAt(std::as_const(label), kGenus) != nullptr);
	CHECK(PartAt(std::as_const(label), kGenus)->name == "G");
	CHECK(PartAt(std::as_const(label), kSpecies) == nullptr);
	CHECK(PartAt(std::vector<LabelPart> {}, kDomain) == nullptr);
	// The mutable form points into the label, so a stage can rewrite the name in place.
	PartAt(label, kGenus)->name = "G2";
	CHECK(label == Parts({{kFamily, "F"}, {kGenus, "G2"}}));
	CHECK(PartAt(label, kSpecies) == nullptr);
}

// A tip's lineage has every rank, NULL where no label on its path gives one. The root's label
// counts, a node with no label adds nothing, and a tip's own label is ignored: a tip's name is
// its id.
TEST_CASE("EmitLineages gives each tip eight ranks from the labels on its path", "[taxonomy_decorator]") {
	// root(0) [d__D1; p__P1] +-- v(1) [c__C1] +-- t3, t4
	//                        +-- w(2)         +-- t5
	//                        +-- t6 [g__X]
	const auto tree = TreeOf({kNoParent, 0, 0, 1, 1, 2, 0});
	std::vector<std::vector<LabelPart>> labels(7);
	labels[0] = Parts({{kDomain, "D1"}, {kPhylum, "P1"}});
	labels[1] = Parts({{kClass, "C1"}});
	labels[6] = Parts({{kGenus, "X"}});
	const auto emitted = EmitLineages(tree, labels);
	CHECK(emitted.tips == std::vector<uint32_t> {3, 4, 5, 6});
	CHECK(LineageTexts(emitted, labels) ==
	      std::vector<std::string> {"3: D1|P1|C1|||||", "4: D1|P1|C1|||||", "5: D1|P1||||||", "6: D1|P1||||||"});
	CHECK(emitted.repeats.empty());
}

// A rank held twice on a path is recorded, even with the same name both times, and the shallower
// name is the one emitted, as tax2tree does. The caller decides whether a repeat is an error.
TEST_CASE("EmitLineages records a rank held twice on a path", "[taxonomy_decorator]") {
	// root(0) [d__D1; p__P1] +-- v(1) [p__P2; c__C1] +-- x(2) [c__C1] +-- t3, t4
	//                        |                       +-- t5
	//                        +-- t6
	const auto tree = TreeOf({kNoParent, 0, 1, 2, 2, 1, 0});
	std::vector<std::vector<LabelPart>> labels(7);
	labels[0] = Parts({{kDomain, "D1"}, {kPhylum, "P1"}});
	labels[1] = Parts({{kPhylum, "P2"}, {kClass, "C1"}});
	labels[2] = Parts({{kClass, "C1"}});
	const auto emitted = EmitLineages(tree, labels);
	CHECK(LineageTexts(emitted, labels) ==
	      std::vector<std::string> {"3: D1|P1|C1|||||", "4: D1|P1|C1|||||", "5: D1|P1|C1|||||", "6: D1|P1||||||"});
	CHECK(emitted.repeats == std::vector<RankRepeat> {{1, kPhylum, 0}, {2, kClass, 1}});
}

// Repeats come by node, then rank, whatever order the walk meets them in. Here node 2 is above
// node 1, so the walk meets 2's repeat first.
TEST_CASE("EmitLineages lists repeats by node, then rank", "[taxonomy_decorator]") {
	// root(0) [d__D1; p__P1] +-- w(2) [p__P2; c__C2] +-- v(1) [p__P3; c__C3] +-- t3, t4
	//                                                +-- t5
	const auto tree = TreeOf({kNoParent, 2, 0, 1, 1, 2});
	std::vector<std::vector<LabelPart>> labels(6);
	labels[0] = Parts({{kDomain, "D1"}, {kPhylum, "P1"}});
	labels[2] = Parts({{kPhylum, "P2"}, {kClass, "C2"}});
	labels[1] = Parts({{kPhylum, "P3"}, {kClass, "C3"}});
	const auto emitted = EmitLineages(tree, labels);
	CHECK(LineageTexts(emitted, labels) ==
	      std::vector<std::string> {"3: D1|P1|C2|||||", "4: D1|P1|C2|||||", "5: D1|P1|C2|||||"});
	CHECK(emitted.repeats == std::vector<RankRepeat> {{1, kPhylum, 0}, {1, kClass, 2}, {2, kPhylum, 0}});
}

TEST_CASE("EmitLineages on a one-node tree, and with labels of the wrong size", "[taxonomy_decorator]") {
	const auto tree = TreeOf({kNoParent});
	const std::vector<std::vector<LabelPart>> labels(1);
	const auto emitted = EmitLineages(tree, labels);
	CHECK(LineageTexts(emitted, labels) == std::vector<std::string> {"0: |||||||"});
	CHECK_THROWS_AS(EmitLineages(TreeOf({kNoParent, 0, 0}), labels), std::invalid_argument);
}

// ParseNodeLabel never gives a label that holds a rank twice, so one breaks EmitLineages'
// precondition: an error naming the node and the rank, never a repeat whose ancestor is the node.
TEST_CASE("EmitLineages rejects a label that holds a rank twice", "[taxonomy_decorator]") {
	const auto tree = TreeOf({kNoParent, 0, 1, 1});
	std::vector<std::vector<LabelPart>> labels(4);
	labels[1] = Parts({{kFamily, "A"}, {kFamily, "B"}});
	CHECK_THROWS_AS(EmitLineages(tree, labels), std::invalid_argument);
	CHECK_THROWS_WITH(EmitLineages(tree, labels), ContainsSubstring("node 1") && ContainsSubstring("family"));
	// With the rank already held above, as a repeat would be.
	labels[0] = Parts({{kFamily, "R"}});
	CHECK_THROWS_WITH(EmitLineages(tree, labels), ContainsSubstring("node 1") && ContainsSubstring("family"));
	// A rank past the last is no rank at all.
	labels[1] = Parts({{kLineageRanks.size(), "A"}});
	CHECK_THROWS_WITH(EmitLineages(tree, labels), ContainsSubstring("node 1") && ContainsSubstring("rank 8"));
}

// The stages in order. F's tips are split between v's two clades and w, so F is eligible at w
// alone, and a and b are named at the genus. Backfill gives a and b their family from the
// hierarchy, and promotion then moves F up to v, which spans them both.
TEST_CASE("Decorate places, backfills and promotes", "[taxonomy_decorator]") {
	// root(0) +-- v(1) +-- a(4) +-- t6, t7  D1; P1; C1; O1; F; G1
	//         |        +-- b(5) +-- t8, t9  D1; P1; C1; O1; F; G2
	//         +-- w(2) +-- t10 .. t14       D1; P1; C1; O1; F
	//         +-- c(3) +-- t15, t16         D1; P1; C1; O1; F9
	Lineages lineages;
	Add(lineages, {"D1", "P1", "C1", "O1", "F", "G1"}, {6, 7});
	Add(lineages, {"D1", "P1", "C1", "O1", "F", "G2"}, {8, 9});
	Add(lineages, {"D1", "P1", "C1", "O1", "F"}, {10, 11, 12, 13, 14});
	Add(lineages, {"D1", "P1", "C1", "O1", "F9"}, {15, 16});
	auto c = MakeCase({kNoParent, 0, 0, 0, 1, 1, 4, 4, 5, 5, 2, 2, 2, 2, 2, 3, 3}, lineages);
	const auto result = Decorate(c.index, c.store, 2);
	CHECK(result.assignment.Scores() == AssignNames(c.index, 2).Scores());
	CHECK(LabelTexts(result.labels, c.store) ==
	      TextsOf(
	          17,
	          {{0, "d__D1; p__P1; c__C1; o__O1"}, {1, "f__F"}, {2, "f__F"}, {3, "f__F9"}, {4, "g__G1"}, {5, "g__G2"}}));
	CHECK(result.inverted.empty());
}

// Strain-level decoration on a tree with a name-holder above every genome, the way the docs ask
// for it: each strain stays on its genome's holder, and a genome of the same species without a
// strain emits none.
TEST_CASE("Decorate keeps each strain on the genomes that carry it", "[taxonomy_decorator]") {
	// root(0) +-- x(1) +-- h3 --- t7   ...; S1; T1
	//         |        +-- h4 --- t8   ...; S1
	//         +-- y(2) +-- h5 --- t9   ...; S2
	//                  +-- h6 --- t10  ...; S2
	Lineages lineages;
	Add(lineages, {"D1", "P1", "C1", "O1", "F1", "G1", "S1", "T1"}, {7});
	Add(lineages, {"D1", "P1", "C1", "O1", "F1", "G1", "S1"}, {8});
	Add(lineages, {"D1", "P1", "C1", "O1", "F1", "G1", "S2"}, {9, 10});
	auto c = MakeCase({kNoParent, 0, 0, 1, 1, 2, 2, 3, 4, 5, 6}, lineages);
	const auto result = Decorate(c.index, c.store, 2);
	CHECK(LabelTexts(result.labels, c.store) ==
	      TextsOf(11, {{0, "d__D1; p__P1; c__C1; o__O1; f__F1; g__G1"}, {1, "s__S1"}, {2, "s__S2"}, {3, "t__T1"}}));
}

// tax2tree's validate_all_paths, on our own output: on random trees, every label survives
// FormatLabel and ParseNodeLabel, and wherever no inverted-rank backfill was recorded, each tip's
// path holds every rank at most once, in order from the root, so EmitLineages records no repeat.
// An inversion is the one source of a repeat: an inverted node keeps its name, every repeat is at
// an inverted node or below one, and the paths to the other tips stay in rank order. Rank safety
// keeps two names at one rank off a path: a node holds a name only where at least half of that
// name's tips are, so every ancestor has as many, and an ancestor holding another name at that rank
// would have two eligible names there. The trials must include both kinds, and some promotion.
TEST_CASE("Decorate's labels keep every path in rank order unless a backfill was inverted", "[taxonomy_decorator]") {
	std::mt19937 rng(20261121);
	size_t with_inversion = 0, without_inversion = 0, promoted = 0;
	for (int k = 0; k < 300; k++) {
		const uint32_t n = std::uniform_int_distribution<uint32_t>(1, 40)(rng);
		const auto c = random_taxonomy_case(rng, n);
		TaxonomyStore store(c.rows);
		const auto index = build_index(c, store);
		for (uint32_t min_count = 1; min_count <= 3; min_count++) {
			INFO("trial " << k << ", " << n << " nodes, min_count " << min_count);
			const auto result = Decorate(index, store, min_count);
			REQUIRE(result.labels.size() == n);
			const auto backfill = BackfillNames(result.assignment, store, index.Tree());
			std::vector<std::vector<LabelPart>> parsed(n);
			for (uint32_t v = 0; v < n; v++) {
				INFO("node " << v);
				promoted += result.labels[v].size() > backfill.labels[v].size();
				parsed[v] = ParseNodeLabel(FormatLabel(result.labels[v], store));
				REQUIRE(parsed[v].size() == result.labels[v].size());
				for (size_t i = 0; i < parsed[v].size(); i++) {
					REQUIRE(parsed[v][i].rank == result.labels[v][i].rank);
					REQUIRE(parsed[v][i].name == store.NameText(result.labels[v][i].rank, result.labels[v][i].name));
				}
			}
			const auto emitted = EmitLineages(index.Tree(), parsed);
			REQUIRE(emitted.tips.size() == emitted.holders.size());
			// Whether v is an inverted node or below one.
			const auto below_inversion = [&](uint32_t v) {
				for (; v != kNoParent; v = c.tree.parent[v]) {
					for (const auto &inverted : result.inverted) {
						if (inverted.node == v) {
							return true;
						}
					}
				}
				return false;
			};
			for (const auto &inverted : result.inverted) {
				INFO("inverted node " << inverted.node);
				const auto &label = result.labels[inverted.node];
				CHECK(std::find(label.begin(), label.end(), RankName {inverted.rank, inverted.name}) != label.end());
			}
			for (const auto &repeat : emitted.repeats) {
				INFO("repeat at node " << repeat.node);
				CHECK(below_inversion(repeat.node));
			}
			if (result.inverted.empty()) {
				without_inversion++;
				CHECK(emitted.repeats.empty());
			} else {
				with_inversion++;
			}
			for (const uint32_t tip : emitted.tips) {
				if (below_inversion(tip)) {
					continue;
				}
				// The ranks of the labels on the tip's path, from the root down.
				std::vector<size_t> ranks;
				for (uint32_t v = c.tree.parent[tip]; v != kNoParent; v = c.tree.parent[v]) {
					for (auto it = result.labels[v].rbegin(); it != result.labels[v].rend(); ++it) {
						ranks.push_back(it->rank);
					}
				}
				std::reverse(ranks.begin(), ranks.end());
				INFO("tip " << tip);
				CHECK(std::adjacent_find(ranks.begin(), ranks.end(), std::greater_equal<size_t>()) == ranks.end());
			}
		}
	}
	CHECK(with_inversion > 0);
	CHECK(without_inversion > 0);
	CHECK(promoted > 0);
}

// =============================================================================
// PromoteToMultifurcation: tax2tree's promote_to_multifurcation (t2t/nlevel.py:1332-1385 at
// b737947). After placements are resolved into a decorated backbone, the fragments placed on the
// edge above a labeled node sit beside it, below its label; moving the label up past them gives
// them its name.
// It moves only past fragments, so a backbone tip never gains a name it was not decorated with.
// =============================================================================

namespace {
using TextLabels = std::vector<std::optional<std::string>>;

// `n` labels, none but those given.
TextLabels TextLabelsOf(size_t n, std::initializer_list<std::pair<uint32_t, std::string>> given) {
	TextLabels labels(n);
	for (const auto &[node, text] : given) {
		labels[node] = text;
	}
	return labels;
}

// `n` flags, set at `nodes`.
std::vector<bool> FragmentsAt(size_t n, std::initializer_list<uint32_t> nodes) {
	std::vector<bool> out(n, false);
	for (const uint32_t v : nodes) {
		out[v] = true;
	}
	return out;
}
} // namespace

TEST_CASE("PromoteToMultifurcation moves a label up past a fragment", "[taxonomy_decorator][promote]") {
	// root(0) +-- p(1) +-- a(2) [f__F;g__A] +-- t4, t5
	//         |        +-- f6 (fragment, placed on a's edge)
	//         +-- t3
	const auto tree = TreeOf({kNoParent, 0, 1, 0, 2, 2, 1});
	auto labels = TextLabelsOf(7, {{2, "f__F;g__A"}});
	PromoteToMultifurcation(tree, labels, FragmentsAt(7, {6}));
	// The label moves as it was written. p's sibling t3 is a backbone tip, so it stops at p.
	CHECK(labels == TextLabelsOf(7, {{1, "f__F;g__A"}}));
}

// tree_resolve_placement puts several placements on one edge in a chain of new nodes, each with a
// fragment beside it, so the postorder lifts the label one node at a time, to the top of the
// chain: every fragment on the edge takes the name.
TEST_CASE("PromoteToMultifurcation lifts a label to the top of a placement chain", "[taxonomy_decorator][promote]") {
	// root(0) +-- t1
	//         +-- i2 +-- f3
	//                +-- i4 +-- f5
	//                       +-- i6 +-- f7
	//                              +-- a8 [g__A] +-- t9, t10
	const auto tree = TreeOf({kNoParent, 0, 0, 2, 2, 4, 4, 6, 6, 8, 8});
	auto labels = TextLabelsOf(11, {{8, "g__A"}});
	PromoteToMultifurcation(tree, labels, FragmentsAt(11, {3, 5, 7}));
	CHECK(labels == TextLabelsOf(11, {{2, "g__A"}}));
}

TEST_CASE("PromoteToMultifurcation stops at a labeled parent", "[taxonomy_decorator][promote]") {
	// root(0) +-- p(1) [o__O] +-- a(2) [f__F] +-- t4, t5
	//         |               +-- f6
	//         +-- t3
	const auto tree = TreeOf({kNoParent, 0, 1, 0, 2, 2, 1});
	const auto given = TextLabelsOf(7, {{1, "o__O"}, {2, "f__F"}});
	auto labels = given;
	PromoteToMultifurcation(tree, labels, FragmentsAt(7, {6}));
	CHECK(labels == given);
}

// tax2tree requires exactly one sibling, even when every sibling is a fragment.
TEST_CASE("PromoteToMultifurcation stops at a parent with three children", "[taxonomy_decorator][promote]") {
	// root(0) +-- p(1) +-- a(2) [f__F] +-- t5, t6
	//         |        +-- f3
	//         |        +-- f4
	//         +-- t7
	const auto tree = TreeOf({kNoParent, 0, 1, 1, 1, 2, 2, 0});
	const auto given = TextLabelsOf(8, {{2, "f__F"}});
	auto labels = given;
	PromoteToMultifurcation(tree, labels, FragmentsAt(8, {3, 4}));
	CHECK(labels == given);
}

// The sibling must hold fragments only: one backbone tip below it would take a name it was not
// decorated with.
TEST_CASE("PromoteToMultifurcation stops at a sibling holding a backbone tip", "[taxonomy_decorator][promote]") {
	// root(0) +-- a(1) [g__A] +-- t3, t4
	//         +-- s(2)        +-- f5
	//                         +-- t6
	const auto tree = TreeOf({kNoParent, 0, 0, 1, 1, 2, 2});
	const auto given = TextLabelsOf(7, {{1, "g__A"}});
	auto labels = given;
	PromoteToMultifurcation(tree, labels, FragmentsAt(7, {5}));
	CHECK(labels == given);
	// With t6 a fragment too, s holds only fragments, and the label moves onto the root.
	PromoteToMultifurcation(tree, labels, FragmentsAt(7, {5, 6}));
	CHECK(labels == TextLabelsOf(7, {{0, "g__A"}}));
}

// The pass moves labels as it goes, so a label moved into a parent blocks its other child's:
// order-dependent by construction, and reproduced as tax2tree has it rather than made a fixpoint.
// Siblings are visited by ascending index.
TEST_CASE("PromoteToMultifurcation moves the first of two labeled siblings", "[taxonomy_decorator][promote]") {
	// root(0) +-- p(1) +-- a(2) [g__A] +-- f4, f5
	//         |        +-- b(3) [g__B] +-- f6, f7
	//         +-- t8
	const auto tree = TreeOf({kNoParent, 0, 1, 1, 2, 2, 3, 3, 0});
	auto labels = TextLabelsOf(9, {{2, "g__A"}, {3, "g__B"}});
	PromoteToMultifurcation(tree, labels, FragmentsAt(9, {4, 5, 6, 7}));
	CHECK(labels == TextLabelsOf(9, {{1, "g__A"}, {3, "g__B"}}));
}

TEST_CASE("PromoteToMultifurcation leaves the root's label", "[taxonomy_decorator][promote]") {
	// root(0) [d__D] +-- a(1) [p__P] +-- t3, t4
	//                +-- f2
	const auto tree = TreeOf({kNoParent, 0, 0, 1, 1});
	const auto given = TextLabelsOf(5, {{0, "d__D"}, {1, "p__P"}});
	auto labels = given;
	PromoteToMultifurcation(tree, labels, FragmentsAt(5, {2}));
	CHECK(labels == given);
	// A one-node tree: its root is a tip, a fragment.
	TextLabels one {std::string("d__D")};
	PromoteToMultifurcation(TreeOf({kNoParent}), one, FragmentsAt(1, {0}));
	CHECK(one == TextLabels {std::string("d__D")});
}

// A tip's name is its id, so in a tree whose labels are its internal names, a tip's "label" is an
// id: never moved, and never read as a label.
TEST_CASE("PromoteToMultifurcation ignores a tip's label", "[taxonomy_decorator][promote]") {
	// root(0) +-- p(1) +-- t2 [g__X]
	//         |        +-- f3
	//         +-- t4 [not a label]
	const auto tree = TreeOf({kNoParent, 0, 1, 1, 0});
	const auto given = TextLabelsOf(5, {{2, "g__X"}, {4, "not a label"}});
	auto labels = given;
	PromoteToMultifurcation(tree, labels, FragmentsAt(5, {3}));
	CHECK(labels == given);
}

// read_newick names an unlabeled internal node '', so an empty label is no label.
TEST_CASE("PromoteToMultifurcation reads an empty label as none", "[taxonomy_decorator][promote]") {
	// root(0) +-- p(1) [""] +-- a(2) [g__A] +-- t4, t5
	//         |             +-- f6
	//         +-- q(3) [""] +-- b(7) [""] +-- t9, t10
	//                       +-- f8
	const auto tree = TreeOf({kNoParent, 0, 1, 0, 2, 2, 1, 3, 3, 7, 7});
	auto labels = TextLabelsOf(11, {{1, ""}, {2, "g__A"}, {3, ""}, {7, ""}});
	PromoteToMultifurcation(tree, labels, FragmentsAt(11, {6, 8}));
	CHECK(labels == TextLabelsOf(11, {{1, "g__A"}, {3, ""}, {7, ""}}));
}

// tax2tree skips a label whose first letter is no rank letter (a support value, say) and moves
// "gamma" as if it were a genus. Every internal label is read strictly instead, as tree_lineages
// reads it, whether or not it would move, and before any label moves.
TEST_CASE("PromoteToMultifurcation rejects a label it cannot read, naming the node", "[taxonomy_decorator][promote]") {
	// root(0) +-- p(1) [95] +-- a(2) [g__A] +-- t4, t5
	//         |             +-- f6
	//         +-- t3
	const auto tree = TreeOf({kNoParent, 0, 1, 0, 2, 2, 1});
	const auto given = TextLabelsOf(7, {{1, "95"}, {2, "g__A"}});
	auto labels = given;
	CHECK_THROWS_AS(PromoteToMultifurcation(tree, labels, FragmentsAt(7, {6})), std::invalid_argument);
	CHECK_THROWS_WITH(PromoteToMultifurcation(tree, labels, FragmentsAt(7, {6})),
	                  ContainsSubstring("the label of node 1 cannot be read") && ContainsSubstring("\"95\""));
	// Named by the caller's ids when given.
	const std::vector<int64_t> ids {100, 101, 102, 103, 104, 105, 106};
	CHECK_THROWS_WITH(PromoteToMultifurcation(tree, labels, FragmentsAt(7, {6}), &ids),
	                  ContainsSubstring("the label of node 101 cannot be read"));
	// A label that would never move is read too, the root's, and before a's moves to p: the
	// labels are left as they were.
	const auto root_bad = TextLabelsOf(7, {{0, "gamma"}, {2, "g__A"}});
	labels = root_bad;
	CHECK_THROWS_WITH(PromoteToMultifurcation(tree, labels, FragmentsAt(7, {6})),
	                  ContainsSubstring("the label of node 0 cannot be read") && ContainsSubstring("\"gamma\""));
	CHECK(labels == root_bad);
}

TEST_CASE("PromoteToMultifurcation rejects inputs of the wrong size", "[taxonomy_decorator][promote]") {
	const auto tree = TreeOf({kNoParent, 0, 0});
	auto labels = TextLabelsOf(3, {});
	auto short_labels = TextLabelsOf(2, {});
	const std::vector<int64_t> ids {1, 2};
	CHECK_THROWS_AS(PromoteToMultifurcation(tree, short_labels, FragmentsAt(3, {})), std::invalid_argument);
	CHECK_THROWS_AS(PromoteToMultifurcation(tree, labels, FragmentsAt(2, {})), std::invalid_argument);
	CHECK_THROWS_AS(PromoteToMultifurcation(tree, labels, FragmentsAt(3, {}), &ids), std::invalid_argument);
}

// --- Pins ------------------------------------------------------------------------------------
//
// Pins are known lineages for listed tips. InjectPins puts a pin's names on its tip's parent after
// gap backfill; CheckPins holds each pinned tip's output to its pin after correction.

namespace {
using Texts = std::vector<std::string>;

// A tree given by parent pointers, with taxonomy rows and pins on its tips. The row and the pin on
// tip v have the id "T<v>"; at most one pin, listed at kNoParent, is on no tip.
struct PinCase {
	TaxonomyStore store;
	TreeIndex tree;
	std::vector<std::optional<size_t>> row_of_node;
	std::vector<std::optional<size_t>> pin_of_node;
};

// The rows `lineages` give, each recorded in `of_node` at its tip.
std::vector<TaxonomyRow> RowsOn(size_t nodes, const Lineages &lineages, std::vector<std::optional<size_t>> &of_node) {
	std::vector<TaxonomyRow> rows;
	of_node.assign(nodes, std::nullopt);
	for (const auto &[tip, lineage] : lineages) {
		TaxonomyRow row {tip == kNoParent ? "unplaced" : "T" + std::to_string(tip), {}};
		std::copy(lineage.begin(), lineage.end(), row.ranks.begin());
		if (tip != kNoParent) {
			of_node[tip] = rows.size();
		}
		rows.push_back(std::move(row));
	}
	return rows;
}

PinCase MakePinCase(const std::vector<uint32_t> &parent, const Lineages &rows, const Lineages &pins) {
	std::vector<std::optional<size_t>> row_of_node;
	std::vector<std::optional<size_t>> pin_of_node;
	const auto taxonomy = RowsOn(parent.size(), rows, row_of_node);
	const auto pinned = RowsOn(parent.size(), pins, pin_of_node);
	return {TaxonomyStore(taxonomy, DefaultBadNameTokens(), pinned), TreeOf(parent), std::move(row_of_node),
	        std::move(pin_of_node)};
}

// InjectPins on labels from text; unlisted nodes have empty labels.
Injection InjectInto(const PinCase &c, std::initializer_list<std::pair<uint32_t, std::string>> labels) {
	return InjectPins(LabelsOf(c.store, c.tree.size(), labels), c.store, c.tree, c.row_of_node, c.pin_of_node);
}

const std::string kToF1 = "d__D1; p__P1; c__C1; o__O1; f__F1";

// For PinInjection's and PinCheck's nodes alike.
static_assert(PinInjection::kNone == PinCheck::kNone, "one no-node value for both records");
std::string NodeOrNone(uint32_t v) {
	return v == PinInjection::kNone ? "-" : std::to_string(v);
}

std::string RankLetter(size_t rank) {
	return rank < kLineageRanks.size() ? std::string(1, kLineageRanks[rank].letter) : "?";
}

// "5: injected 3 g": the tip, then the outcome with the node and rank it names, then any other tip.
Texts InjectionTexts(const std::vector<PinInjection> &pins) {
	Texts out;
	for (const auto &p : pins) {
		std::string text = NodeOrNone(p.tip) + ": ";
		switch (p.outcome) {
		case PinInjectionOutcome::kInjected:
			text += "injected " + NodeOrNone(p.node) + " " + RankLetter(p.rank);
			break;
		case PinInjectionOutcome::kAlreadyHeld:
			text += "held";
			break;
		case PinInjectionOutcome::kDisagrees:
			text += "disagrees " + NodeOrNone(p.node) + " " + RankLetter(p.rank);
			break;
		case PinInjectionOutcome::kParentHoldsOtherNames:
			text += "others " + NodeOrNone(p.node) + " " + RankLetter(p.rank) + " " + NodeOrNone(p.other_tip);
			break;
		case PinInjectionOutcome::kBelowHoldsOtherNames:
			text += "below " + NodeOrNone(p.node) + " " + RankLetter(p.rank);
			break;
		case PinInjectionOutcome::kNoParent:
			text += "no parent";
			break;
		case PinInjectionOutcome::kNoTip:
			text += "no tip";
			break;
		case PinInjectionOutcome::kEmpty:
			text += "empty";
			break;
		}
		out.push_back(std::move(text));
	}
	return out;
}

// The name an injection records, at its rank; "-" for none.
std::string InjectionName(const TaxonomyStore &store, const PinInjection &p) {
	return p.name == kMissingName ? "-" : store.NameText(p.rank, p.name);
}

// The ranks a check holds as a form, by letter: "gs".
std::string FormLetters(const PinCheck &check) {
	std::string out;
	for (size_t r = 0; r < kLineageRanks.size(); r++) {
		if (check.forms[r]) {
			out += RankLetter(r);
		}
	}
	return out;
}

// "held", "form g 3", "not held s 3, recovered 0": the outcome, the rank and node it names, and why
// a pin is not held, with the index of the record that says so.
Texts CheckTexts(const std::vector<PinCheck> &checks) {
	Texts out;
	for (const auto &check : checks) {
		const std::string at = RankLetter(check.rank) + " " + NodeOrNone(check.node);
		switch (check.outcome) {
		case PinCheckOutcome::kHeld:
			out.push_back("held");
			break;
		case PinCheckOutcome::kHeldAsForm:
			out.push_back("form " + at);
			break;
		case PinCheckOutcome::kNotHeld: {
			std::string why;
			switch (check.loss) {
			case PinLoss::kNotInjected:
				why = "not injected";
				break;
			case PinLoss::kLabelRemoved:
				why = "removed " + std::to_string(check.record);
				break;
			case PinLoss::kNameRecovered:
				why = "recovered " + std::to_string(check.record);
				break;
			case PinLoss::kDiffers:
				why = "differs";
				break;
			}
			out.push_back("not held " + at + ", " + why);
			break;
		}
		case PinCheckOutcome::kNoTip:
			out.push_back("no tip");
			break;
		case PinCheckOutcome::kEmpty:
			out.push_back("empty");
			break;
		}
	}
	return out;
}

struct PinRun {
	Injection injection;
	CorrectedDecoration corrected;
	std::vector<PinCheck> checks;
};

// InjectPins on labels from text, CorrectDecoration with `options` (every length 1), then
// CheckPins.
PinRun RunPins(const PinCase &c, std::initializer_list<std::pair<uint32_t, std::string>> labels,
               const CorrectionOptions &options = {}) {
	auto injection = InjectInto(c, labels);
	auto corrected = CorrectDecoration(injection.labels, c.store, c.tree, options,
	                                   std::vector<std::optional<double>>(c.tree.size(), 1.0));
	const auto emitted = EmitLineages(c.tree, corrected.labels);
	auto checks = CheckPins(injection.pins, corrected, emitted, c.store, c.tree);
	return {std::move(injection), std::move(corrected), std::move(checks)};
}
} // namespace

// A name can only be placed on an internal node, so a pin's names go on its tip's parent, below the
// deepest name its path holds; the names above are the path's, which agree with the pin.
TEST_CASE("InjectPins appends a pin's names below the anchor to the tip's parent", "[taxonomy_decorator]") {
	const auto c =
	    MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {6, UnderF1({"Foo"})}}, {{5, UnderF1({"Foo", "Foo bar"})}});
	SECTION("below a family an ancestor holds") {
		const auto injection = InjectInto(c, {{kU, kToF1}});
		CHECK(InjectionTexts(injection.pins) == Texts {"5: injected 3 g"});
		CHECK(InjectionName(c.store, injection.pins[0]) == "-");
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(11, {{kU, kToF1}, {kA, "g__Foo; s__Foo bar"}}));
	}
	SECTION("below a genus the parent holds") {
		const auto injection = InjectInto(c, {{kU, kToF1}, {kA, "g__Foo"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"5: injected 3 s"});
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(11, {{kU, kToF1}, {kA, "g__Foo; s__Foo bar"}}));
	}
}

// With no name on the path there is nothing for the pin to disagree with, so the parent takes the
// whole pin: a lone long branch pinned to a known genome is the main use. tax2tree injects nothing
// there.
TEST_CASE("InjectPins gives a tip with no name above it its whole pin", "[taxonomy_decorator]") {
	const auto c = MakePinCase(kUvTree, {}, {{5, UnderF1({"Foo", "Foo bar"})}});
	const auto injection = InjectInto(c, {});
	CHECK(InjectionTexts(injection.pins) == Texts {"5: injected 3 d"});
	CHECK(LabelTexts(injection.labels, c.store) == TextsOf(11, {{kA, kToF1 + "; g__Foo; s__Foo bar"}}));
}

// Injection fills the ranks below the anchor whatever its rank, so a strain pin under a species
// adds the strain, here where tip 6's row carries it too. tax2tree starts at the species, and skips
// a path that already ends in one.
TEST_CASE("InjectPins injects below a species anchor", "[taxonomy_decorator]") {
	const auto c =
	    MakePinCase(kUvTree, {{5, UnderF1({"Foo", "Foo bar"})}, {6, UnderF1({"Foo", "Foo bar", "Foo bar s1"})}},
	                {{5, UnderF1({"Foo", "Foo bar", "Foo bar s1"})}});
	const auto injection = InjectInto(c, {{kU, kToF1}, {kA, "g__Foo; s__Foo bar"}});
	CHECK(InjectionTexts(injection.pins) == Texts {"5: injected 3 t"});
	CHECK(LabelTexts(injection.labels, c.store) ==
	      TextsOf(11, {{kU, kToF1}, {kA, "g__Foo; s__Foo bar; t__Foo bar s1"}}));
}

// Another informative tip below the parent whose row names no strain would emit the pinned one,
// so it stops the pin, unlike a tip whose row stops above a species, which stops no species pin. A
// tip with no row, or with a row cleaning emptied, names nothing, so it stops nothing.
TEST_CASE("InjectPins does not inject a strain onto a parent holding a genome without it", "[taxonomy_decorator]") {
	const Lineages pins {{5, UnderF1({"Foo", "Foo bar", "Foo bar s1"})}};
	const std::initializer_list<std::pair<uint32_t, std::string>> labels {{kU, kToF1}, {kA, "g__Foo; s__Foo bar"}};
	SECTION("a genome whose row names no strain") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo", "Foo bar"})}, {6, UnderF1({"Foo", "Foo bar"})}}, pins);
		const auto injection = InjectInto(c, labels);
		CHECK(InjectionTexts(injection.pins) == Texts {"5: others 3 t 6"});
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(11, {{kU, kToF1}, {kA, "g__Foo; s__Foo bar"}}));
	}
	SECTION("but not a tip with no row") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo", "Foo bar"})}}, pins);
		const auto injection = InjectInto(c, labels);
		CHECK(InjectionTexts(injection.pins) == Texts {"5: injected 3 t"});
	}
	SECTION("nor a tip whose row cleaning emptied") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo", "Foo bar"})}, {6, {"uncultured"}}}, pins);
		REQUIRE(c.row_of_node[6]);
		REQUIRE_FALSE(c.store.IsInformative(*c.row_of_node[6]));
		const auto injection = InjectInto(c, labels);
		CHECK(InjectionTexts(injection.pins) == Texts {"5: injected 3 t"});
	}
}

// r(0) +-- p(1) +-- t2, t3, t4
//      +-- t5
// Of a tip naming no strain and one naming another, the reason names the first in preorder.
TEST_CASE("InjectPins names the first tip that stops a strain pin", "[taxonomy_decorator]") {
	const std::vector<uint32_t> tree {kNoParent, 0, 1, 1, 1, 0};
	const Lineages pins {{2, UnderF1({"Foo", "Foo bar", "Foo bar s1"})}};
	const auto strainless = UnderF1({"Foo", "Foo bar"});
	const auto other = UnderF1({"Foo", "Foo bar", "Foo bar s2"});
	const std::initializer_list<std::pair<uint32_t, std::string>> labels {{0, kToF1}, {1, "g__Foo; s__Foo bar"}};
	SECTION("the tip naming no strain first") {
		const auto c = MakePinCase(tree, {{2, strainless}, {3, strainless}, {4, other}}, pins);
		CHECK(InjectionTexts(InjectInto(c, labels).pins) == Texts {"2: others 1 t 3"});
	}
	SECTION("the tip naming another strain first") {
		const auto c = MakePinCase(tree, {{2, strainless}, {3, other}, {4, strainless}}, pins);
		CHECK(InjectionTexts(InjectInto(c, labels).pins) == Texts {"2: others 1 t 3"});
	}
}

// A path that holds the pin needs nothing. Pins are injected one at a time, by ascending tip, each
// reading the labels the ones before it left, so a second tip pinned to the names the first put on
// their parent finds them there, whatever order the pins were given in.
TEST_CASE("InjectPins injects nothing where the path holds the pin", "[taxonomy_decorator]") {
	SECTION("to the pin's deepest rank, or past it") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {7, UnderF1({"Foo"})}},
		                           {{5, UnderF1({"Foo", "Foo bar"})}, {7, UnderF1({"Foo"})}});
		const auto injection = InjectInto(c, {{kU, kToF1}, {kA, "g__Foo; s__Foo bar"}, {kB, "g__Foo; s__Foo bar"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"5: held", "7: held"});
		CHECK(LabelTexts(injection.labels, c.store) ==
		      TextsOf(11, {{kU, kToF1}, {kA, "g__Foo; s__Foo bar"}, {kB, "g__Foo; s__Foo bar"}}));
	}
	SECTION("two tips pinned to one species under one parent") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {6, UnderF1({"Foo"})}},
		                           {{6, UnderF1({"Foo", "Foo bar"})}, {5, UnderF1({"Foo", "Foo bar"})}});
		const auto injection = InjectInto(c, {{kU, kToF1}});
		CHECK(InjectionTexts(injection.pins) == Texts {"6: held", "5: injected 3 g"});
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(11, {{kU, kToF1}, {kA, "g__Foo; s__Foo bar"}}));
	}
}

// Every rank from the domain to the pin's deepest binds, so a path naming another genus, or no
// family, above the tip is no place for the pin's species: the tip would be held to a lineage the
// tree contradicts. tax2tree injects below the anchor without comparing the ranks above it. The
// record keeps the path's name, which promotion may move or replace before anyone reports it.
TEST_CASE("InjectPins does not inject a pin its path disagrees with", "[taxonomy_decorator]") {
	const auto c = MakePinCase(kUvTree, {{5, UnderF1({})}, {7, UnderF1({"Bar"})}}, {{5, UnderF1({"Foo", "Foo bar"})}});
	SECTION("another name at the anchor") {
		const auto injection = InjectInto(c, {{kU, kToF1}, {kV, "g__Bar"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"5: disagrees 1 g"});
		CHECK(InjectionName(c.store, injection.pins[0]) == "Bar");
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(11, {{kU, kToF1}, {kV, "g__Bar"}}));
	}
	SECTION("no name at a rank above the anchor") {
		const auto injection = InjectInto(c, {{kU, "d__D1; p__P1; c__C1; o__O1"}, {kV, "g__Foo"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"5: disagrees - f"});
		CHECK(InjectionName(c.store, injection.pins[0]) == "-");
		CHECK(LabelTexts(injection.labels, c.store) ==
		      TextsOf(11, {{kU, "d__D1; p__P1; c__C1; o__O1"}, {kV, "g__Foo"}}));
	}
}

// A name on the parent covers every tip below it, so a pin goes on only when each of them agrees
// with the names: another pinned tip's pin must name each of them, and an unpinned tip's row must
// name nothing at their ranks or a name that holds them (a polyphyletic form). Otherwise the parent
// holds tips of other names, and name-holders would give the tip a parent of its own. tax2tree
// compares only the pinned tips' deepest names.
TEST_CASE("InjectPins does not inject onto a parent holding tips of other names", "[taxonomy_decorator]") {
	SECTION("a pinned tip of another species") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {6, UnderF1({"Foo"})}},
		                           {{5, UnderF1({"Foo", "Foo bar"})}, {6, UnderF1({"Foo", "Foo qux"})}});
		const auto injection = InjectInto(c, {{kU, kToF1}, {kA, "g__Foo"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"5: others 3 s 6", "6: others 3 s 5"});
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(11, {{kU, kToF1}, {kA, "g__Foo"}}));
	}
	SECTION("a pinned tip whose pin stops above the names") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {6, UnderF1({"Foo"})}},
		                           {{5, UnderF1({"Foo", "Foo bar"})}, {6, UnderF1({"Foo"})}});
		const auto injection = InjectInto(c, {{kU, kToF1}, {kA, "g__Foo"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"5: others 3 s 6", "6: held"});
	}
	SECTION("an unpinned tip whose row names another species") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {6, UnderF1({"Foo", "Foo qux"})}},
		                           {{5, UnderF1({"Foo", "Foo bar"})}});
		const auto injection = InjectInto(c, {{kU, kToF1}, {kA, "g__Foo"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"5: others 3 s 6"});
	}
	// An emptied pin holds its tip to nothing, so it does not block a sibling: the tip is read by
	// its row, as an unpinned one is.
	SECTION("a tip whose pin cleaning emptied, read by its row") {
		const Lineages pins {{5, UnderF1({"Foo", "Foo bar"})}, {6, {"D1", "unclassified P1"}}};
		const auto no_row = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}}, pins);
		CHECK(InjectionTexts(InjectInto(no_row, {{kU, kToF1}, {kA, "g__Foo"}}).pins) ==
		      Texts {"5: injected 3 s", "6: empty"});
		const auto other_species =
		    MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {6, UnderF1({"Foo", "Foo qux"})}}, pins);
		CHECK(InjectionTexts(InjectInto(other_species, {{kU, kToF1}, {kA, "g__Foo"}}).pins) ==
		      Texts {"5: others 3 s 6", "6: empty"});
	}
	// u(0) --- p(1) +-- t2
	//               +-- q(3) +-- t4, t5
	const std::vector<uint32_t> nested {kNoParent, 0, 1, 1, 3, 3};
	SECTION("a tip further below the parent") {
		const auto c = MakePinCase(nested, {{5, UnderF1({"Foo", "Foo qux"})}}, {{2, UnderF1({"Foo", "Foo bar"})}});
		const auto injection = InjectInto(c, {{0, kToF1 + "; g__Foo"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"2: others 1 s 5"});
	}
	SECTION("unpinned tips whose rows name a form of the names, or nothing there") {
		const auto c = MakePinCase(nested, {{4, UnderF1({"Foo_A", "Foo_A bar"})}, {5, UnderF1({})}},
		                           {{2, UnderF1({"Foo", "Foo bar"})}});
		const auto injection = InjectInto(c, {{0, kToF1}});
		CHECK(InjectionTexts(injection.pins) == Texts {"2: injected 1 g"});
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(6, {{0, kToF1}, {1, "g__Foo; s__Foo bar"}}));
	}
}

// A pin the parent's other tips block names one of them, so that its record points at a tip: the
// first in preorder, whatever its node or how many others block, at the shallowest rank it does not
// agree. Unpinned tips may name different forms of the names, each holding them; only a tip whose
// name holds none blocks.
TEST_CASE("InjectPins names the first tip in preorder below the parent that does not agree", "[taxonomy_decorator]") {
	// u(0) --- p(1) +-- q(2) --- t5
	//               +-- t3
	//               +-- t4  (pinned)
	const std::vector<uint32_t> late {kNoParent, 0, 1, 1, 1, 2};
	SECTION("the first in preorder, not the lowest node or the shallowest rank") {
		const auto c = MakePinCase(late, {{5, UnderF1({"Foo", "Foo qux"})}, {3, UnderF1({"Bar", "Bar baz"})}},
		                           {{4, UnderF1({"Foo", "Foo bar"})}});
		CHECK(InjectionTexts(InjectInto(c, {{0, kToF1}}).pins) == Texts {"4: others 1 s 5"});
	}
	SECTION("at the shallowest rank it does not agree") {
		const auto c =
		    MakePinCase(late, {{5, UnderF1({})}, {3, UnderF1({"Bar", "Bar baz"})}}, {{4, UnderF1({"Foo", "Foo bar"})}});
		CHECK(InjectionTexts(InjectInto(c, {{0, kToF1}}).pins) == Texts {"4: others 1 g 3"});
	}
	SECTION("an unpinned tip before a pinned one") {
		const auto c = MakePinCase(late, {{5, UnderF1({"Foo", "Foo qux"})}},
		                           {{3, UnderF1({"Foo", "Foo baz"})}, {4, UnderF1({"Foo", "Foo bar"})}});
		CHECK(InjectionTexts(InjectInto(c, {{0, kToF1}}).pins) == Texts {"3: others 1 s 5", "4: others 1 s 5"});
	}
	// u(0) --- p(1) +-- t2, t3, t4, t5, t6  (t5 and t6 pinned)
	const std::vector<uint32_t> flat {kNoParent, 0, 1, 1, 1, 1, 1};
	const Lineages pins {{5, UnderF1({"Foo", "Foo bar"})}, {6, UnderF1({"Foo", "Foo bar"})}};
	SECTION("after tips naming two forms of the names") {
		const auto c = MakePinCase(flat,
		                           {{2, UnderF1({"Foo_A", "Foo_A bar"})},
		                            {3, UnderF1({"Foo_B", "Foo_B bar"})},
		                            {4, UnderF1({"Foo", "Foo qux"})}},
		                           pins);
		const auto injection = InjectInto(c, {{0, kToF1}});
		CHECK(InjectionTexts(injection.pins) == Texts {"5: others 1 s 4", "6: others 1 s 4"});
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(7, {{0, kToF1}}));
	}
	SECTION("none, every tip naming the names or a form of them") {
		const auto c = MakePinCase(flat,
		                           {{2, UnderF1({"Foo_A", "Foo_A bar"})},
		                            {3, UnderF1({"Foo_B", "Foo_B bar"})},
		                            {4, UnderF1({"Foo", "Foo bar"})}},
		                           pins);
		const auto injection = InjectInto(c, {{0, kToF1}});
		CHECK(InjectionTexts(injection.pins) == Texts {"5: injected 1 g", "6: held"});
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(7, {{0, kToF1}, {1, "g__Foo; s__Foo bar"}}));
	}
}

// Names put on the parent are the shallowest on every path below it, so they would override a
// label below that names otherwise, a form of the pin's names included: GTDB's g__Foo_A, one of
// the clades g__Foo was split into, would become g__Foo for its tips, which their rows do not say.
// Such a pin is not injected. Correction removes a label below holding a rank put above as the
// rank's second holder, whole, so one holding the very names may lose nothing else: a deeper name
// it holds, a species under a genus pin, would go with it, and its tips would lose that name too.
// The record keeps the name the label would lose.
TEST_CASE("InjectPins does not inject over a label below the parent that names otherwise", "[taxonomy_decorator]") {
	// u(0) --- p(1) +-- t2  (pinned)
	//               +-- q(3) +-- t4, t5
	const std::vector<uint32_t> nested {kNoParent, 0, 1, 1, 3, 3};
	const Lineages pin {{2, UnderF1({"Foo", "Foo bar"})}};
	SECTION("a form of the names") {
		const auto c =
		    MakePinCase(nested, {{4, UnderF1({"Foo_A", "Foo_A bar"})}, {5, UnderF1({"Foo_A", "Foo_A bar"})}}, pin);
		const auto injection = InjectInto(c, {{0, kToF1}, {3, "g__Foo_A; s__Foo_A bar"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"2: below 3 g"});
		CHECK(InjectionName(c.store, injection.pins[0]) == "Foo_A");
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(6, {{0, kToF1}, {3, "g__Foo_A; s__Foo_A bar"}}));
	}
	SECTION("another name at a deeper rank to inject") {
		const auto c = MakePinCase(nested, {{4, UnderF1({"Foo", "Foo qux"})}}, pin);
		CHECK(InjectionTexts(InjectInto(c, {{0, kToF1}, {3, "g__Foo; s__Foo qux"}}).pins) == Texts {"2: others 1 s 4"});
		// With no rows below, only the label stands in the way; an unplaced row gives the store its
		// names.
		const auto rowless = MakePinCase(nested, {{kNoParent, UnderF1({"Foo", "Foo qux"})}}, pin);
		const auto injection = InjectInto(rowless, {{0, kToF1}, {3, "g__Foo; s__Foo qux"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"2: below 3 s"});
		CHECK(InjectionName(rowless.store, injection.pins[0]) == "Foo qux");
	}
	SECTION("the first labeled node in preorder") {
		// u(0) --- p(1) +-- t2  (pinned)
		//               +-- q(3) +-- t5
		//               |        +-- x(8) +-- t9, t10
		//               +-- r(4) +-- t6, t7
		// x is first in preorder, r first by number.
		const auto c = MakePinCase({kNoParent, 0, 1, 1, 1, 3, 4, 4, 3, 8, 8},
		                           {{9, UnderF1({"Foo_A"})}, {6, UnderF1({"Foo_B"})}}, pin);
		const auto injection = InjectInto(c, {{0, kToF1}, {8, "g__Foo_A"}, {4, "g__Foo_B"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"2: below 8 g"});
		CHECK(InjectionName(c.store, injection.pins[0]) == "Foo_A");
	}
	SECTION("the very names") {
		const auto c = MakePinCase(nested, {{4, UnderF1({"Foo", "Foo bar"})}, {5, UnderF1({"Foo", "Foo bar"})}}, pin);
		const auto run = RunPins(c, {{0, kToF1}, {3, "g__Foo; s__Foo bar"}});
		CHECK(InjectionTexts(run.injection.pins) == Texts {"2: injected 1 g"});
		CHECK(RemovalTexts(run.corrected.removals, c.store) ==
		      Texts {"3 [g__Foo; s__Foo bar] g twice: expected Foo, held Foo at 1"});
		CHECK(CheckTexts(run.checks) == Texts {"held"});
	}
	SECTION("the very names, and a deeper one") {
		const auto c = MakePinCase(nested, {{4, UnderF1({"Foo", "Foo qux"})}, {5, UnderF1({"Foo", "Foo qux"})}},
		                           {{2, UnderF1({"Foo"})}});
		const auto injection = InjectInto(c, {{0, kToF1}, {3, "g__Foo; s__Foo qux"}});
		CHECK(InjectionTexts(injection.pins) == Texts {"2: below 3 s"});
		CHECK(InjectionName(c.store, injection.pins[0]) == "Foo qux");
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(6, {{0, kToF1}, {3, "g__Foo; s__Foo qux"}}));
	}
	// A label a pin put below the parent stands in the way of the parent's later pins like any
	// other, in its place in preorder, though the parent's first pin was checked before it was
	// there.
	SECTION("a label an earlier pin put below the parent") {
		// u(0) --- p(1) +-- t2  (pinned: Foo, Foo x)
		//               +-- q(3) +-- t4  (pinned: Foo, Foo bar)
		//               |        +-- t5
		//               +-- t6  (pinned: Foo)
		//               +-- r(7) +-- t8, t9
		const auto c =
		    MakePinCase({kNoParent, 0, 1, 1, 3, 3, 1, 1, 7, 7}, {{8, UnderF1({"Foo", "Foo qux"})}},
		                {{2, UnderF1({"Foo", "Foo x"})}, {4, UnderF1({"Foo", "Foo bar"})}, {6, UnderF1({"Foo"})}});
		const auto run = RunPins(c, {{0, kToF1}, {7, "g__Foo; s__Foo qux"}});
		CHECK(InjectionTexts(run.injection.pins) == Texts {"2: others 1 s 4", "4: injected 3 g", "6: below 3 s"});
		CHECK(LabelTexts(run.injection.labels, c.store) ==
		      TextsOf(10, {{0, kToF1}, {3, "g__Foo; s__Foo bar"}, {7, "g__Foo; s__Foo qux"}}));
		CHECK(CheckTexts(run.checks) == Texts {"not held g -, not injected", "held", "not held g -, not injected"});
	}
	// So it does for every parent above it with pins still to come, however far up, past a node
	// with none.
	SECTION("a label an earlier pin put further below") {
		// u(0) --- p(1) +-- t2  (pinned: Foo, Foo x)
		//               +-- m(3) +-- t4  (pinned: Foo, Foo y)
		//               |        +-- n(5) +-- q(6) +-- t7  (pinned: Foo, Foo bar)
		//               |        |        |        +-- t8
		//               |        |        +-- t9
		//               |        +-- t10  (pinned: Foo)
		//               +-- t11  (pinned: Foo)
		const auto c = MakePinCase({kNoParent, 0, 1, 1, 3, 3, 5, 6, 6, 5, 3, 1}, {},
		                           {{2, UnderF1({"Foo", "Foo x"})},
		                            {4, UnderF1({"Foo", "Foo y"})},
		                            {7, UnderF1({"Foo", "Foo bar"})},
		                            {10, UnderF1({"Foo"})},
		                            {11, UnderF1({"Foo"})}});
		const auto run = RunPins(c, {{0, kToF1}});
		CHECK(InjectionTexts(run.injection.pins) ==
		      Texts {"2: others 1 s 4", "4: others 3 s 7", "7: injected 6 g", "10: below 6 s", "11: below 6 s"});
		CHECK(LabelTexts(run.injection.labels, c.store) == TextsOf(12, {{0, kToF1}, {6, "g__Foo; s__Foo bar"}}));
		CHECK(CheckTexts(run.checks)[2] == "held");
	}
	// Only the ranks to inject are compared: the names above the anchor stay the path's, and the
	// ranks below the pin's deepest are free.
	SECTION("a rank above the anchor or below the pin's deepest") {
		const auto c =
		    MakePinCase(nested, {{kNoParent, UnderF1({"Foo", "Foo qux"})}, {4, {"D1", "P1", "C1", "O1", "F2"}}},
		                {{2, UnderF1({"Foo"})}});
		CHECK(InjectionTexts(InjectInto(c, {{0, kToF1}, {3, "f__F2"}}).pins) == Texts {"2: injected 1 g"});
		CHECK(InjectionTexts(InjectInto(c, {{0, kToF1}, {3, "s__Foo qux"}}).pins) == Texts {"2: injected 1 g"});
	}
}

// A pin InjectPins cannot place is recorded, so that the final check, and the caller, can say why.
TEST_CASE("InjectPins records a pin on no tip, an emptied pin and a pinned root", "[taxonomy_decorator]") {
	SECTION("on no tip, or emptied by cleaning") {
		const auto c = MakePinCase(kUvTree, {}, {{kNoParent, UnderF1({"Foo"})}, {5, {"D1", "unclassified P1"}}});
		const auto injection = InjectInto(c, {});
		CHECK(InjectionTexts(injection.pins) == Texts {"-: no tip", "5: empty"});
		CHECK(LabelTexts(injection.labels, c.store) == TextsOf(11, {}));
	}
	SECTION("the tip is the root") {
		const auto c = MakePinCase({kNoParent}, {}, {{0, UnderF1({"Foo"})}});
		CHECK(InjectionTexts(InjectInto(c, {}).pins) == Texts {"0: no parent"});
	}
}

// InjectPins reads its inputs by node, so inputs made for another tree are an error, not a read
// past an end; and a pin on two tips, or on an internal node, would hold more than one tip, or a
// clade, to one tip's lineage.
TEST_CASE("InjectPins rejects inputs for another tree and misplaced pins", "[taxonomy_decorator]") {
	const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}}, {{5, UnderF1({"Foo"})}});
	const auto labels = LabelsOf(c.store, 11, {});
	auto rows = c.row_of_node;
	auto pins = c.pin_of_node;
	SECTION("sizes") {
		CHECK_THROWS_WITH(InjectPins(LabelsOf(c.store, 10, {}), c.store, c.tree, rows, pins),
		                  "InjectPins: 10 labels, 11 rows and 11 pins for a tree of 11 nodes");
		rows.resize(12);
		CHECK_THROWS_WITH(InjectPins(labels, c.store, c.tree, rows, pins),
		                  "InjectPins: 11 labels, 12 rows and 11 pins for a tree of 11 nodes");
		CHECK_THROWS_WITH(InjectPins(labels, c.store, c.tree, c.row_of_node, std::vector<std::optional<size_t>>(10)),
		                  "InjectPins: 11 labels, 11 rows and 10 pins for a tree of 11 nodes");
	}
	SECTION("a pin on two tips") {
		pins[6] = 0;
		CHECK_THROWS_WITH(InjectPins(labels, c.store, c.tree, rows, pins), "InjectPins: pin 'T5' is on nodes 5 and 6");
	}
	SECTION("a pin on an internal node") {
		pins[5] = std::nullopt;
		pins[kA] = 0;
		CHECK_THROWS_WITH(InjectPins(labels, c.store, c.tree, rows, pins),
		                  "InjectPins: pin 'T5' is on internal node 3");
	}
	SECTION("a row or pin out of range") {
		pins[6] = 1;
		CHECK_THROWS_WITH(InjectPins(labels, c.store, c.tree, rows, pins),
		                  "InjectPins: node 6 carries pin 1, but the store has 1");
		rows[7] = 4;
		CHECK_THROWS_WITH(InjectPins(labels, c.store, c.tree, rows, c.pin_of_node),
		                  "InjectPins: node 7 carries row 4, but the store has 1");
	}
}

// Pins go in after gap backfill and before promotion, as tax2tree's driver runs them, so promotion
// sees the injected names. Here the root's only labeled descendant is x, so promotion moves x's
// injected names up to the root down to the family, leaving x the genus. Injected after promotion,
// they would all stay on x, and the root would stop at the phylum.
TEST_CASE("Decorate injects pins between backfill and promotion", "[taxonomy_decorator]") {
	// root(0) +-- x(1) +-- t3, t4  D1; P1 (t3 pinned to D1; P1; C1; O1; F1; G1)
	//         +-- y(2) +-- t5, t6  D1; P1
	Lineages rows;
	Add(rows, {"D1", "P1"}, {3, 4, 5, 6});
	const auto c = MakePinCase({kNoParent, 0, 0, 1, 1, 2, 2}, rows, {{3, UnderF1({"G1"})}});
	const CladeCountIndex index(c.tree, c.store, c.row_of_node);
	const auto result = Decorate(index, c.store, 2, c.row_of_node, c.pin_of_node);
	CHECK(InjectionTexts(result.pins) == Texts {"3: injected 1 c"});
	CHECK(LabelTexts(result.labels, c.store) == TextsOf(7, {{0, kToF1}, {1, "g__G1"}}));
	// The stages run by hand, in that order.
	const auto backfill = BackfillNames(result.assignment, c.store, index.Tree());
	const auto injected = InjectPins(backfill.labels, c.store, index.Tree(), c.row_of_node, c.pin_of_node);
	CHECK(LabelTexts(result.labels, c.store) ==
	      LabelTexts(PromoteCommonNames(injected.labels, c.store, index.Tree()), c.store));
}

// Each node's row and pin are optional only for a store with no pins. A caller that leaves them out
// with pins hears so before any scoring, not as InjectPins' sizes after it.
TEST_CASE("Decorate requires each node's row and pin when the store has pins", "[taxonomy_decorator]") {
	Lineages rows;
	Add(rows, {"D1", "P1"}, {3, 4, 5, 6});
	const auto c = MakePinCase({kNoParent, 0, 0, 1, 1, 2, 2}, rows, {{3, UnderF1({"G1"})}});
	const CladeCountIndex index(c.tree, c.store, c.row_of_node);
	CHECK_THROWS_WITH(Decorate(index, c.store, 2),
	                  "Decorate: a store with pins needs a row and a pin entry for each of the tree's 7 nodes, "
	                  "not 0 and 0");
	CHECK_THROWS_WITH(Decorate(index, c.store, 2, c.row_of_node, {}),
	                  "Decorate: a store with pins needs a row and a pin entry for each of the tree's 7 nodes, "
	                  "not 7 and 0");
}

// A pin binds the ranks from the domain to its deepest; the ranks below are free, so a strain the
// tree places below a species pin does not break it.
TEST_CASE("CheckPins holds a pin whose tip has names deeper than it", "[taxonomy_decorator]") {
	const auto c = MakePinCase(
	    kUvTree, {{5, UnderF1({"Foo", "Foo bar", "Foo bar s1"})}, {6, UnderF1({"Foo", "Foo bar", "Foo bar s1"})}},
	    {{5, UnderF1({"Foo", "Foo bar"})}});
	const auto run = RunPins(c, {{kU, kToF1}, {kA, "g__Foo; s__Foo bar; t__Foo bar s1"}});
	CHECK(InjectionTexts(run.injection.pins) == Texts {"5: held"});
	CHECK(CheckTexts(run.checks) == Texts {"held"});
}

// GTDB's g__Foo_A is one of the clades g__Foo was split into, so a tip pinned to g__Foo; s__Foo bar
// under g__Foo_A holds its pin as g__Foo_A; s__Foo_A bar, binomial correction rewriting the
// species, or, with that off, as g__Foo_A; s__Foo bar. The rule runs one way: g__Foo_B, another
// clade, does not hold a pin of g__Foo_A. The check lists the ranks held as a form, and only
// those, for the diagnostics to write out; a pin not held lists none.
TEST_CASE("CheckPins holds a pin as a polyphyletic form of its names", "[taxonomy_decorator]") {
	const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo_A", "Foo_A bar"})}, {6, UnderF1({"Foo_A", "Foo_A bar"})}},
	                           {{5, UnderF1({"Foo", "Foo bar"})}});
	SECTION("with binomial correction, the default") {
		const auto run = RunPins(c, {{kU, kToF1}, {kA, "g__Foo_A"}});
		CHECK(InjectionTexts(run.injection.pins) == Texts {"5: injected 3 s"});
		CHECK(PartTexts(run.corrected.labels) == TextsOf(11, {{kU, kToF1}, {kA, "g__Foo_A; s__Foo_A bar"}}));
		CHECK(CheckTexts(run.checks) == Texts {"form g 3"});
		CHECK(FormLetters(run.checks[0]) == "gs");
	}
	SECTION("without it") {
		const auto run = RunPins(c, {{kU, kToF1}, {kA, "g__Foo_A"}}, {false, false, true});
		CHECK(PartTexts(run.corrected.labels) == TextsOf(11, {{kU, kToF1}, {kA, "g__Foo_A; s__Foo bar"}}));
		CHECK(CheckTexts(run.checks) == Texts {"form g 3"});
		CHECK(FormLetters(run.checks[0]) == "g");
	}
	SECTION("a form above a rank not held") {
		const auto injection = InjectInto(c, {{kU, kToF1}, {kA, "g__Foo_A"}});
		REQUIRE(InjectionTexts(injection.pins) == Texts {"5: injected 3 s"});
		// Labels by hand: the genus a form, the species another.
		CorrectedDecoration corrected;
		corrected.labels = PartLabelsOf(11, {{kU, kToF1}, {kA, "g__Foo_A; s__Foo_A qux"}});
		const auto checks =
		    CheckPins(injection.pins, corrected, EmitLineages(c.tree, corrected.labels), c.store, c.tree);
		CHECK(CheckTexts(checks) == Texts {"not held s 3, differs"});
		CHECK(FormLetters(checks[0]) == "");
	}
	SECTION("not sideways") {
		const auto sideways =
		    MakePinCase(kUvTree, {{5, UnderF1({})}, {6, UnderF1({"Foo_B"})}}, {{5, UnderF1({"Foo_A"})}});
		const auto run = RunPins(sideways, {{kU, kToF1}, {kA, "g__Foo_B"}});
		CHECK(InjectionTexts(run.injection.pins) == Texts {"5: disagrees 3 g"});
		CHECK(InjectionName(sideways.store, run.injection.pins[0]) == "Foo_B");
		CHECK(CheckTexts(run.checks) == Texts {"not held g 3, not injected"});
	}
}

// A worked example. FOO is pinned to p__P1, and the tree splits P1 into two clades, so uniquing
// numbers the phylum on both. FOO's p__P1_2 still holds its pin: we know exactly which numbers we
// added. A tip under another phylum's label cannot be held to its pin, since on a path the
// shallower name wins; it is not injected, and not held.
TEST_CASE("CheckPins on FOO's split phylum, and on a pin under another phylum", "[taxonomy_decorator]") {
	SECTION("a phylum uniquing numbered still holds") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {9, {"D1", "P1"}}},
		                           {{9, {"D1", "P1", "C9", "O9", "F9", "G9", "G9 foo"}}});
		const auto run = RunPins(c, {{kU, "d__D1"}, {kV, "p__P1; c__C1; o__O1; f__F1"}, {kC, "p__P1"}});
		CHECK(InjectionTexts(run.injection.pins) == Texts {"9: injected 2 c"});
		CHECK(NumberingTexts(run.corrected.numbered) == Texts {"1 p P1 1", "2 p P1 2"});
		CHECK(CheckTexts(run.checks) == Texts {"held"});
		// A number taken off is no form.
		CHECK(FormLetters(run.checks[0]) == "");
	}
	SECTION("a pin under another phylum's label") {
		const auto c = MakePinCase(kUvTree, {{6, UnderF1({"Foo"})}}, {{5, {"D1", "P2", "C2", "O2", "F2", "Foo2"}}});
		const auto run = RunPins(c, {{kU, "d__D1"}, {kV, "p__P1; c__C1; o__O1; f__F1"}});
		CHECK(InjectionTexts(run.injection.pins) == Texts {"5: disagrees 1 p"});
		CHECK(CheckTexts(run.checks) == Texts {"not held p 1, not injected"});
	}
}

// An injected pin can still be lost when correction removes a label on its path for another
// conflict: here v's g__Foo_A, which holds the pin's g__Foo as a form but is a genus of F2, sits
// under f__F1. Its removal leaves the injected species with no genus above it, so a's label goes
// too. The check names the shallowest removal, the cause.
TEST_CASE("CheckPins names the correction that removed a label on a pin's path", "[taxonomy_decorator]") {
	const auto c = MakePinCase(kUvTree, {{5, UnderF1({})}, {7, {"D1", "P1", "C1", "O1", "F2", "Foo_A"}}},
	                           {{5, UnderF1({"Foo", "Foo bar"})}});
	const auto run = RunPins(c, {{kU, kToF1}, {kV, "g__Foo_A"}});
	CHECK(InjectionTexts(run.injection.pins) == Texts {"5: injected 3 s"});
	CHECK(RemovalTexts(run.corrected.removals, c.store) ==
	      Texts {"1 [g__Foo_A] f different: expected F2, held F1 at 0", "3 [s__Foo bar] g none: expected Foo"});
	CHECK(CheckTexts(run.checks) == Texts {"not held g -, removed 0"});
}

// Recovery renames a name to a polyphyletic form a nearby label holds. At the genus the pin still
// holds, as a form. At the species it does not, a species' epithet having to match as written, and
// the check says recovery did it.
TEST_CASE("CheckPins and the names recovery renamed on a pin's path", "[taxonomy_decorator]") {
	const CorrectionOptions recover {true, true, true};
	SECTION("a genus renamed to a form still holds the pin") {
		const auto c =
		    MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {7, UnderF1({"Foo_A"})}}, {{5, UnderF1({"Foo", "Foo bar"})}});
		const auto run = RunPins(c, {{kU, kToF1}, {kA, "g__Foo"}, {kB, "g__Foo_A"}}, recover);
		CHECK(InjectionTexts(run.injection.pins) == Texts {"5: injected 3 s"});
		CHECK(RecoveryTexts(run.corrected.recovered, c.store) == Texts {"3 g Foo -> Foo_A"});
		CHECK(CheckTexts(run.checks) == Texts {"form g 3"});
	}
	SECTION("a species renamed to a form does not") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {7, UnderF1({"Foo", "Foo bar_A"})}},
		                           {{5, UnderF1({"Foo", "Foo bar"})}});
		const auto run = RunPins(c, {{kU, kToF1 + "; g__Foo"}, {kB, "s__Foo bar_A"}}, recover);
		CHECK(InjectionTexts(run.injection.pins) == Texts {"5: injected 3 s"});
		CHECK(RecoveryTexts(run.corrected.recovered, c.store) == Texts {"3 s Foo bar -> Foo bar_A"});
		CHECK(CheckTexts(run.checks) == Texts {"not held s 3, recovered 0"});
	}
}

// A lineage takes each rank's name from the shallowest label on the path holding it, so only a
// recovery of that label's name can explain a pin not held there; one on a deeper label, whose
// name the shallower overrides, cannot.
TEST_CASE("CheckPins blames a recovery only of the name the lineage takes", "[taxonomy_decorator]") {
	const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {7, UnderF1({"Bar"})}}, {{5, UnderF1({"Foo"})}});
	const auto injection = InjectInto(c, {{kU, kToF1}, {kA, "g__Foo"}});
	REQUIRE(InjectionTexts(injection.pins) == Texts {"5: held"});
	// Labels by hand: tip 5's genus is v's Bar, a's genus below it overridden.
	CorrectedDecoration corrected;
	corrected.labels = PartLabelsOf(11, {{kU, kToF1}, {kV, "g__Bar"}, {kA, "g__Foo_C"}});
	const auto emitted = EmitLineages(c.tree, corrected.labels);
	const size_t genus = kGenusRank;
	SECTION("a recovery below the name the lineage takes") {
		corrected.recovered = {{kA, genus, 0, 0}};
		CHECK(CheckTexts(CheckPins(injection.pins, corrected, emitted, c.store, c.tree)) ==
		      Texts {"not held g 1, differs"});
	}
	SECTION("the recovery of that name, listed after another") {
		corrected.recovered = {{kA, genus, 0, 0}, {kV, genus, 0, 0}};
		CHECK(CheckTexts(CheckPins(injection.pins, corrected, emitted, c.store, c.tree)) ==
		      Texts {"not held g 1, recovered 1"});
	}
}

// The explanation a lost pin gets follows the header's order: a recovery of the name the lineage
// takes at that rank, then the shallowest removal on the path of a label holding that rank or a
// shallower one, which took the names below it with it; a removal elsewhere, or of a label starting
// deeper, explains nothing there.
TEST_CASE("CheckPins names the record that explains a lost pin", "[taxonomy_decorator]") {
	const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {7, UnderF1({"Bar"})}}, {{5, UnderF1({"Foo"})}});
	const auto injection = InjectInto(c, {{kU, kToF1}, {kA, "g__Foo"}});
	REQUIRE(InjectionTexts(injection.pins) == Texts {"5: held"});
	// Labels by hand: tip 5's path is a(3), v(1), u(0), and its genus is v's Bar.
	CorrectedDecoration corrected;
	corrected.labels = PartLabelsOf(11, {{kU, kToF1}, {kV, "g__Bar"}});
	const auto emitted = EmitLineages(c.tree, corrected.labels);
	const size_t genus = kGenusRank;
	const auto removal = [](uint32_t node, size_t first_rank) {
		return LabelRemoval {node, {{first_rank, 0}},   first_rank,  LabelConflict::kDifferentName,
		                     0,    LabelRemoval::kNone, kMissingName};
	};
	const auto check = [&]() {
		return CheckTexts(CheckPins(injection.pins, corrected, emitted, c.store, c.tree));
	};
	SECTION("the shallowest removal on the path of a label holding the rank or a shallower one") {
		// a's is deeper; c's is off the path, at v's depth; u's label starts at the species.
		corrected.removals = {removal(kA, genus), removal(kC, genus), removal(kU, kSpeciesRank), removal(kV, genus)};
		CHECK(check() == Texts {"not held g 1, removed 3"});
	}
	SECTION("a recovery of the holder's name at another rank explains nothing") {
		corrected.recovered = {{kV, genus - 1, 0, 0}};
		CHECK(check() == Texts {"not held g 1, differs"});
	}
	SECTION("a recovery before a removal") {
		corrected.recovered = {{kV, genus, 0, 0}};
		corrected.removals = {removal(kV, genus)};
		CHECK(check() == Texts {"not held g 1, recovered 0"});
	}
}

// A pin InjectPins refused is not held, and the check says injection is why, whichever check
// refused it.
TEST_CASE("CheckPins finds a pin injection refused not injected", "[taxonomy_decorator]") {
	SECTION("tips of other names below the parent") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {6, UnderF1({"Foo"})}},
		                           {{5, UnderF1({"Foo", "Foo bar"})}, {6, UnderF1({"Foo", "Foo qux"})}});
		const auto run = RunPins(c, {{kU, kToF1}, {kA, "g__Foo"}});
		REQUIRE(InjectionTexts(run.injection.pins) == Texts {"5: others 3 s 6", "6: others 3 s 5"});
		CHECK(CheckTexts(run.checks) == Texts {"not held s -, not injected", "not held s -, not injected"});
	}
	SECTION("a label below the parent that names otherwise") {
		const auto c = MakePinCase({kNoParent, 0, 1, 1, 3, 3},
		                           {{4, UnderF1({"Foo_A", "Foo_A bar"})}, {5, UnderF1({"Foo_A", "Foo_A bar"})}},
		                           {{2, UnderF1({"Foo", "Foo bar"})}});
		const auto run = RunPins(c, {{0, kToF1}, {3, "g__Foo_A; s__Foo_A bar"}});
		REQUIRE(InjectionTexts(run.injection.pins) == Texts {"2: below 3 g"});
		CHECK(CheckTexts(run.checks) == Texts {"not held g -, not injected"});
	}
}

// Every pin gets a check. One that no record explains is still reported, with the rank and the
// node; a pin on no tip, or emptied by cleaning, holds no tip to anything; and a pinned root, which
// no name can be put above, is not held.
TEST_CASE("CheckPins reports every pin, explained or not", "[taxonomy_decorator]") {
	SECTION("a pin no record explains") {
		const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}, {7, UnderF1({"Bar"})}}, {{5, UnderF1({"Foo"})}});
		const auto injection = InjectInto(c, {{kU, kToF1}, {kA, "g__Foo"}});
		REQUIRE(InjectionTexts(injection.pins) == Texts {"5: held"});
		// Labels that changed after injection in a way no stage records.
		CorrectedDecoration corrected;
		corrected.labels = PartLabelsOf(11, {{kU, kToF1}, {kA, "g__Bar"}});
		const auto checks =
		    CheckPins(injection.pins, corrected, EmitLineages(c.tree, corrected.labels), c.store, c.tree);
		CHECK(CheckTexts(checks) == Texts {"not held g 3, differs"});
	}
	SECTION("on no tip, or emptied by cleaning") {
		const auto c = MakePinCase(kUvTree, {}, {{kNoParent, UnderF1({"Foo"})}, {5, {"D1", "unclassified P1"}}});
		CHECK(CheckTexts(RunPins(c, {}).checks) == Texts {"no tip", "empty"});
	}
	SECTION("a pinned root") {
		const auto c = MakePinCase({kNoParent}, {}, {{0, UnderF1({"Foo"})}});
		CHECK(CheckTexts(RunPins(c, {}).checks) == Texts {"not held d -, not injected"});
	}
}

// CheckPins reads one injection per pin of the store, one label per node of the tree, and an
// emitted lineage for every pinned tip, so inputs made for another store or tree must not reach it.
TEST_CASE("CheckPins rejects inputs for another store or tree", "[taxonomy_decorator]") {
	const auto c = MakePinCase(kUvTree, {{5, UnderF1({"Foo"})}}, {{5, UnderF1({"Foo"})}});
	const auto run = RunPins(c, {{kU, kToF1}, {kA, "g__Foo"}});
	REQUIRE(CheckTexts(run.checks) == Texts {"held"});
	const auto emitted = EmitLineages(c.tree, run.corrected.labels);
	SECTION("injections not one per pin") {
		CHECK_THROWS_WITH(CheckPins({}, run.corrected, emitted, c.store, c.tree), "CheckPins: 0 injections for 1 pins");
	}
	SECTION("labels not one per node") {
		auto corrected = run.corrected;
		corrected.labels.pop_back();
		CHECK_THROWS_WITH(CheckPins(run.injection.pins, corrected, emitted, c.store, c.tree),
		                  "CheckPins: 10 labels for a tree of 11 nodes");
	}
	SECTION("a pinned tip with no emitted lineage") {
		CHECK_THROWS_WITH(CheckPins(run.injection.pins, run.corrected, EmittedLineages {}, c.store, c.tree),
		                  "CheckPins: pinned tip 5 has no emitted lineage");
	}
	SECTION("lineages emitted from other labels") {
		auto corrected = run.corrected;
		corrected.labels[kA].clear();
		CHECK_THROWS_WITH(CheckPins(run.injection.pins, corrected, emitted, c.store, c.tree),
		                  "CheckPins: tip 5's emitted lineage takes the genus from node 3, whose label does not "
		                  "hold it");
	}
	SECTION("lineages emitted over a larger tree") {
		auto larger = emitted;
		larger.holders[0][kGenusRank] = 20;
		CHECK_THROWS_WITH(CheckPins(run.injection.pins, run.corrected, larger, c.store, c.tree),
		                  "CheckPins: tip 5's emitted lineage takes the genus from node 20, past the tree's 11 nodes");
	}
}
