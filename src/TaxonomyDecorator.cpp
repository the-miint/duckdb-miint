#include "TaxonomyDecorator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace miint {

namespace {
constexpr size_t kRanks = kLineageRanks.size();
static_assert(kRanks <= 8, "a rank mask is one byte");

// Whether a tip's row, if it has one, kept a lineage after cleaning. Placement counts only such
// tips, and injection reads only such a row as naming no strain, so the two agree on them.
bool HasInformativeRow(const TaxonomyStore &store, const std::optional<size_t> &row) {
	return row && store.IsInformative(*row);
}

// See F1Score::Threshold for why min_count 0 is rejected.
void RequireMinCount(const char *caller, uint32_t min_count) {
	if (min_count == 0) {
		throw std::invalid_argument(std::string(caller) + ": min_count must be at least 1");
	}
}

// A stage reads a node's label by its index, so labels made for another tree must not reach it.
void RequireLabelPerNode(const char *caller, size_t labels, const TreeIndex &tree) {
	if (labels != tree.size()) {
		throw std::invalid_argument(std::string(caller) + ": " + std::to_string(labels) + " labels for a tree of " +
		                            std::to_string(tree.size()) + " nodes");
	}
}

// As RequireLabelPerNode, for a stage that also reads one `what` per node and, when given, node ids.
void RequireValuesPerNode(const char *caller, size_t labels, size_t values, const char *what,
                          const std::vector<int64_t> *node_ids, const TreeIndex &tree) {
	if (labels != tree.size() || values != tree.size() || (node_ids && node_ids->size() != tree.size())) {
		throw std::invalid_argument(std::string(caller) + ": " + std::to_string(labels) + " labels, " +
		                            std::to_string(values) + " " + what + " and " +
		                            (node_ids ? std::to_string(node_ids->size()) : std::string("no")) +
		                            " node ids for a tree of " + std::to_string(tree.size()) + " nodes");
	}
}

// How an error names node v: by its id when the caller gave ids, else by its index.
std::string NodeName(const std::vector<int64_t> *node_ids, uint32_t v) {
	return std::to_string(node_ids ? (*node_ids)[v] : static_cast<int64_t>(v));
}

// A name with its rank's letter, "g__Foo".
std::string RankedName(size_t rank, std::string_view name) {
	return std::string(1, kLineageRanks[rank].letter) + "__" + std::string(name);
}

// ceil(total / 2): the fewest of a name's tips that give recall of at least one half.
uint32_t CeilHalf(uint32_t total) {
	return total / 2 + total % 2;
}

} // namespace

std::vector<uint32_t> PreorderNodes(const TreeIndex &tree) {
	std::vector<uint32_t> nodes(tree.size());
	for (uint32_t v = 0; v < nodes.size(); v++) {
		nodes[tree.pre(v)] = v;
	}
	return nodes;
}

uint32_t F1Score::Threshold(uint32_t total, uint32_t min_count) {
	RequireMinCount("F1Score", min_count);
	return std::max(min_count, CeilHalf(total));
}

std::strong_ordering F1Score::Compare(uint32_t c1, uint32_t m1, uint32_t c2, uint32_t m2, uint32_t total) {
	// 2c1/(total+m1) against 2c2/(total+m2), cross-multiplied; kMaxTips keeps the products in
	// uint64.
	const uint64_t lhs = uint64_t(c1) * (uint64_t(total) + m2);
	const uint64_t rhs = uint64_t(c2) * (uint64_t(total) + m1);
	return lhs <=> rhs;
}

double F1Score::ScoreForReport(uint32_t c, uint32_t m, uint32_t total) {
	return 2.0 * c / (double(total) + m);
}

CladeCountIndex::CladeCountIndex(TreeIndex tree, const TaxonomyStore &store,
                                 const std::vector<std::optional<size_t>> &row_of_node)
    : tree_(std::move(tree)) {
	const uint32_t n = static_cast<uint32_t>(tree_.size());
	if (row_of_node.size() != n) {
		throw std::invalid_argument("CladeCountIndex: row_of_node has " + std::to_string(row_of_node.size()) +
		                            " entries for a tree of " + std::to_string(n) + " nodes");
	}
	// Tips are visited in preorder below, through node_at_, so each name's occurrences come out
	// ascending.
	node_at_ = PreorderNodes(tree_);
	size_t tips = 0;
	for (uint32_t v = 0; v < n; v++) {
		tips += tree_.is_tip(v);
		const auto &row = row_of_node[v];
		if (!row) {
			continue;
		}
		if (!tree_.is_tip(v)) {
			throw std::invalid_argument("CladeCountIndex: node " + std::to_string(v) +
			                            " is not a tip but carries row " + std::to_string(*row));
		}
		if (*row >= store.RowCount()) {
			throw std::invalid_argument("CladeCountIndex: node " + std::to_string(v) + " carries row " +
			                            std::to_string(*row) + ", but the taxonomy has " +
			                            std::to_string(store.RowCount()) + " rows");
		}
	}
	if (tips > F1Score::kMaxTips) {
		throw std::invalid_argument("CladeCountIndex: the tree has " + std::to_string(tips) + " tips, more than the " +
		                            std::to_string(F1Score::kMaxTips) + " allowed");
	}

	auto informative = [&](uint32_t v) {
		return HasInformativeRow(store, row_of_node[v]);
	};
	// Calls f(rank, name) for each named rank of v's row, if v is an informative tip.
	auto for_each_name = [&](uint32_t v, auto &&f) {
		if (!informative(v)) {
			return;
		}
		for (size_t r = 0; r < kRanks; r++) {
			const NameId name = store.Name(*row_of_node[v], r);
			if (name != kMissingName) {
				f(r, name);
			}
		}
	};

	// First pass, in preorder: the prefix sums, and how many tips carry each name.
	tip_prefix_.assign(n + 1, 0);
	informative_prefix_.assign(n + 1, 0);
	for (size_t r = 0; r < kRanks; r++) {
		offsets_[r].assign(store.NameCount(r) + 1, 0);
	}
	for (uint32_t p = 0; p < n; p++) {
		const uint32_t v = node_at_[p];
		tip_prefix_[p + 1] = tip_prefix_[p] + tree_.is_tip(v);
		informative_prefix_[p + 1] = informative_prefix_[p] + informative(v);
		for_each_name(v, [&](size_t r, NameId name) { offsets_[r][name + 1]++; });
	}

	// Second pass, in preorder: each tip's position into its names' runs.
	std::array<std::vector<uint32_t>, kRanks> next;
	for (size_t r = 0; r < kRanks; r++) {
		std::partial_sum(offsets_[r].begin(), offsets_[r].end(), offsets_[r].begin());
		occurrences_[r].resize(offsets_[r].back());
		next[r].assign(offsets_[r].begin(), offsets_[r].end() - 1);
	}
	for (uint32_t p = 0; p < n; p++) {
		for_each_name(node_at_[p], [&](size_t r, NameId name) { occurrences_[r][next[r][name]++] = p; });
	}
}

const TreeIndex &CladeCountIndex::Tree() const {
	return tree_;
}

uint32_t CladeCountIndex::CladeCount(uint32_t node, size_t rank, NameId name) const {
	const auto occ = Occurrences(rank, name);
	const auto lo = std::lower_bound(occ.begin(), occ.end(), tree_.pre(node));
	const auto hi = std::upper_bound(lo, occ.end(), tree_.last(node));
	return static_cast<uint32_t>(hi - lo);
}

uint32_t CladeCountIndex::InformativeTipCount(uint32_t node) const {
	return informative_prefix_[tree_.last(node) + 1] - informative_prefix_[tree_.pre(node)];
}

uint32_t CladeCountIndex::TipCount(uint32_t node) const {
	return tip_prefix_[tree_.last(node) + 1] - tip_prefix_[tree_.pre(node)];
}

uint32_t CladeCountIndex::Total(size_t rank, NameId name) const {
	return offsets_[rank][name + 1] - offsets_[rank][name];
}

size_t CladeCountIndex::NameCount(size_t rank) const {
	return offsets_[rank].size() - 1;
}

std::span<const uint32_t> CladeCountIndex::Occurrences(size_t rank, NameId name) const {
	return std::span<const uint32_t>(occurrences_[rank]).subspan(offsets_[rank][name], Total(rank, name));
}

uint32_t CladeCountIndex::NodeAtPreorder(uint32_t p) const {
	return node_at_[p];
}

std::vector<uint32_t> LowestEligibleNodes(const CladeCountIndex &index, size_t rank, NameId name, uint32_t threshold) {
	const uint32_t total = index.Total(rank, name);
	if (threshold == 0 || threshold < CeilHalf(total)) {
		throw std::invalid_argument("LowestEligibleNodes: threshold " + std::to_string(threshold) +
		                            " is below 1 or below half of the name's " + std::to_string(total) + " tips");
	}
	// The root holds every tip carrying the name.
	if (total < threshold) {
		return {};
	}
	// An eligible node holds at least threshold >= ceil(t/2) of the name's t tips, and they are a
	// contiguous run of its occurrences, so the run contains the middle one (odd t) or one of the
	// middle two (even t). Every eligible node is therefore an ancestor-or-self of a middle tip,
	// and since eligibility is closed upward, the lowest are among the deepest eligible ancestors
	// of the middle tips. Another tip's deepest eligible ancestor need not be lowest: it can hold
	// an eligible node that does not contain that tip.
	const TreeIndex &tree = index.Tree();
	// The root is eligible, so every walk ends.
	auto deepest_eligible = [&](uint32_t position) {
		uint32_t v = index.NodeAtPreorder(position);
		while (index.CladeCount(v, rank, name) < threshold) {
			v = tree.parent(v);
		}
		return v;
	};
	const auto occ = index.Occurrences(rank, name);
	const size_t t = occ.size();
	const uint32_t a = deepest_eligible(occ[(t - 1) / 2]);
	if (t % 2 == 1) {
		return {a};
	}
	// a's tip precedes b's in preorder. Nested results keep the deeper; disjoint ones are the two
	// halves of a 50/50 split, and a's subtree, holding the earlier tip, comes first.
	const uint32_t b = deepest_eligible(occ[t / 2]);
	if (tree.is_ancestor_or_self(a, b)) {
		return {b};
	}
	if (tree.is_ancestor_or_self(b, a)) {
		return {a};
	}
	return {a, b};
}

uint32_t MinCountAt(size_t rank, uint32_t min_count) {
	return rank == kStrainRank ? 1 : min_count;
}

namespace {

// Per rank, each name's lowest eligible nodes, by NameId.
using LowestByName = std::array<std::vector<std::vector<uint32_t>>, kRanks>;

LowestByName FindLowest(const CladeCountIndex &index, uint32_t min_count) {
	LowestByName lowest;
	for (size_t r = 0; r < kRanks; r++) {
		const uint32_t rank_min_count = MinCountAt(r, min_count);
		lowest[r].resize(index.NameCount(r));
		for (NameId name = 0; name < index.NameCount(r); name++) {
			const uint32_t threshold = F1Score::Threshold(index.Total(r, name), rank_min_count);
			lowest[r][name] = LowestEligibleNodes(index, r, name, threshold);
		}
	}
	return lowest;
}

std::vector<uint8_t> SafeMasks(const CladeCountIndex &index, const LowestByName &lowest) {
	const TreeIndex &tree = index.Tree();
	const uint32_t n = static_cast<uint32_t>(tree.size());
	std::vector<uint8_t> masks(n, 0);
	// Per preorder position, the number of names eligible at that node. Eligibility is closed
	// upward, so that is the number of names with a lowest eligible node at or below it: each
	// lowest node adds 1, and a name with two takes 1 back at their LCA, so it counts once from
	// there up. Before the accumulation a count can wrap below 0; unsigned arithmetic is modular,
	// and every accumulated count, at most the tree's tips, is exact. Counts are not capped at 2:
	// a sum capped before an LCA takes its 1 back would give 1 where two names are eligible, and
	// call the rank safe.
	std::vector<uint32_t> eligible(n);
	for (size_t r = 0; r < kRanks; r++) {
		std::fill(eligible.begin(), eligible.end(), 0);
		for (const auto &nodes : lowest[r]) {
			for (uint32_t v : nodes) {
				eligible[tree.pre(v)]++;
			}
			if (nodes.size() == 2) {
				eligible[tree.pre(tree.lca(nodes[0], nodes[1]))]--;
			}
		}
		// A node follows its parent in preorder, so in reverse preorder each count is complete
		// before it is added to the parent's. Position 0 is the root.
		for (uint32_t p = n; p-- > 1;) {
			eligible[tree.pre(tree.parent(index.NodeAtPreorder(p)))] += eligible[p];
		}
		for (uint32_t p = 0; p < n; p++) {
			const uint32_t v = index.NodeAtPreorder(p);
			if (eligible[p] == 1 && !tree.is_tip(v)) {
				masks[v] |= uint8_t(1) << r;
			}
		}
	}
	return masks;
}

} // namespace

std::vector<uint8_t> RankSafeMasks(const CladeCountIndex &index, uint32_t min_count) {
	RequireMinCount("RankSafeMasks", min_count);
	return SafeMasks(index, FindLowest(index, min_count));
}

uint8_t PickedRanks(uint8_t safe_mask) {
	// Adding the lowest set bit carries through the run of set bits that starts there, clearing
	// it, so the bits that m has and m + low lacks are that run.
	const uint32_t m = safe_mask;
	const uint32_t low = m & (~m + 1);
	return static_cast<uint8_t>(m & ~(m + low));
}

NameAssignment::NameAssignment(std::vector<NameScore> scores, std::vector<NotPlacedName> not_placed,
                               uint32_t node_count)
    : scores_(std::move(scores)), not_placed_(std::move(not_placed)), node_offsets_(node_count + 1, 0) {
	// scores_ is by (rank, name), so a stable counting sort by node keeps each node's names by
	// ascending rank.
	for (const auto &score : scores_) {
		node_offsets_[score.node + 1]++;
	}
	std::partial_sum(node_offsets_.begin(), node_offsets_.end(), node_offsets_.begin());
	by_node_.resize(scores_.size());
	std::vector<uint32_t> next(node_offsets_.begin(), node_offsets_.end() - 1);
	for (const auto &score : scores_) {
		by_node_[next[score.node]++] = score;
	}
}

std::span<const NameScore> NameAssignment::NamesAt(uint32_t node) const {
	return std::span<const NameScore>(by_node_).subspan(node_offsets_[node],
	                                                    node_offsets_[node + 1] - node_offsets_[node]);
}

const NameScore *NameAssignment::Preliminary(uint32_t node) const {
	const auto names = NamesAt(node);
	return names.empty() ? nullptr : &names.back();
}

const std::vector<NameScore> &NameAssignment::Scores() const {
	return scores_;
}

const std::vector<NotPlacedName> &NameAssignment::NotPlaced() const {
	return not_placed_;
}

NameAssignment AssignNames(const CladeCountIndex &index, uint32_t min_count) {
	RequireMinCount("AssignNames", min_count);
	const TreeIndex &tree = index.Tree();
	const auto lowest = FindLowest(index, min_count);
	const auto masks = SafeMasks(index, lowest);

	// v's position in postorder. The nodes before it are its descendants, last(v) - pre(v) of
	// them, and the nodes before it in preorder that are not its ancestors, pre(v) - depth(v).
	auto postorder = [&](uint32_t v) {
		return tree.last(v) - tree.depth(v);
	};
	// Whether candidate a beats candidate b for one name: higher F1, then fewer tips, then later
	// in postorder.
	auto beats = [&](const NameScore &a, const NameScore &b) {
		if (const auto f1 = F1Score::Compare(a.c, a.m, b.c, b.m, a.total); f1 != 0) {
			return f1 > 0;
		}
		const uint32_t tips_a = index.TipCount(a.node), tips_b = index.TipCount(b.node);
		if (tips_a != tips_b) {
			return tips_a < tips_b;
		}
		return postorder(a.node) > postorder(b.node);
	};

	std::vector<NameScore> scores;
	std::vector<NotPlacedName> not_placed;
	for (size_t r = 0; r < kRanks; r++) {
		const uint8_t bit = uint8_t(1) << r;
		for (NameId name = 0; name < index.NameCount(r); name++) {
			const uint32_t total = index.Total(r, name);
			if (total == 0) {
				continue;
			}
			const auto &nodes = lowest[r][name];
			if (nodes.empty()) {
				not_placed.push_back({r, name, total, NotPlacedReason::kNeverEligible});
				continue;
			}
			// The nodes where the name is eligible are the lowest ones and their ancestors. At such
			// a node with rank r safe, this name is the one eligible there, so its candidates are
			// the ones that also pick rank r. At an internal one with rank r unsafe, another name is
			// eligible too, and so at every ancestor, so the walk stops. The second walk stops below
			// the LCA too: the LCA and its ancestors are on the first walk's path, which either went
			// through them or stopped below them at a node where every ancestor is unsafe.
			std::optional<NameScore> best;
			bool ever_safe = false, ever_picked = false;
			auto walk = [&](uint32_t from, std::optional<uint32_t> stop) {
				for (uint32_t v = from;; v = tree.parent(v)) {
					if (stop && v == *stop) {
						return;
					}
					if (masks[v] & bit) {
						ever_safe = true;
						if (PickedRanks(masks[v]) & bit) {
							ever_picked = true;
							const NameScore candidate {
							    r, name, v, index.CladeCount(v, r, name), index.InformativeTipCount(v), total};
							// A strain only on a node whose informative tips all carry it.
							const bool clean = r != kStrainRank || candidate.c == candidate.m;
							if (clean && (!best || beats(candidate, *best))) {
								best = candidate;
							}
						}
					} else if (!tree.is_tip(v)) {
						return;
					}
					if (v == tree.root()) {
						return;
					}
				}
			};
			walk(nodes[0], std::nullopt);
			if (nodes.size() == 2) {
				walk(nodes[1], tree.lca(nodes[0], nodes[1]));
			}
			if (best) {
				scores.push_back(*best);
			} else {
				const auto reason = ever_picked ? NotPlacedReason::kNoCladeOfItsOwn
				                    : ever_safe ? NotPlacedReason::kBlockedByContiguity
				                                : NotPlacedReason::kNeverRankSafe;
				not_placed.push_back({r, name, total, reason});
			}
		}
	}
	return NameAssignment(std::move(scores), std::move(not_placed), static_cast<uint32_t>(tree.size()));
}

Backfill BackfillNames(const NameAssignment &assignment, const TaxonomyStore &store, const TreeIndex &tree) {
	const uint32_t n = static_cast<uint32_t>(tree.size());
	constexpr uint32_t kNone = TreeIndex::NO_PARENT;

	// Per node, itself if it has a preliminary name, else its nearest ancestor that has one, else
	// kNone; filled in preorder, so a node's parent is filled before it.
	std::vector<uint32_t> named(n, kNone);
	for (const uint32_t v : PreorderNodes(tree)) {
		const uint32_t parent = tree.parent(v);
		named[v] = assignment.Preliminary(v) ? v : parent == kNone ? kNone : named[parent];
	}

	Backfill out;
	out.labels.resize(n);
	for (uint32_t v = 0; v < n; v++) {
		const NameScore *own = assignment.Preliminary(v);
		if (own == nullptr) {
			continue;
		}
		// The shallowest rank the label reaches: 0 with no named ancestor, else the rank below the
		// ancestor's, and the node's own when that is deeper than the node's.
		size_t from = 0;
		const uint32_t parent = tree.parent(v);
		if (const uint32_t ancestor = parent == kNone ? kNone : named[parent]; ancestor != kNone) {
			const size_t ancestor_rank = assignment.Preliminary(ancestor)->rank;
			if (own->rank < ancestor_rank) {
				out.inverted.push_back({v, own->rank, own->name, ancestor, ancestor_rank});
			}
			from = std::min(ancestor_rank + 1, own->rank);
		}
		// The names at ranks from..own->rank up the hierarchy from the preliminary name. Every name
		// below rank 0 has a parent one rank shallower (TaxonomyStore::Parent), so the walk never
		// meets a gap.
		auto &label = out.labels[v];
		label.resize(own->rank - from + 1);
		NameId name = own->name;
		for (size_t r = own->rank;; r--) {
			label[r - from] = {r, name};
			if (r == from) {
				break;
			}
			name = store.Parent(r, name);
		}
	}
	return out;
}

bool EqualIgnoringPolyphyly(size_t rank, std::string_view a, std::string_view b) {
	const auto base = [](std::string_view name) {
		return PolyphyleticBase(name, SuffixClass::kLettersAndDigits);
	};
	if (rank != kSpeciesRank) {
		return base(a) == base(b);
	}
	// A name with no space is all genus part, with an empty rest.
	const auto [genus_a, rest_a] = SplitSpecies(a).value_or(std::pair {a, std::string_view {}});
	const auto [genus_b, rest_b] = SplitSpecies(b).value_or(std::pair {b, std::string_view {}});
	return base(genus_a) == base(genus_b) && base(rest_a) == base(rest_b);
}

namespace {
// The name the first names of a node's labeled descendants agree on: their one distinct name, or
// of two distinct names at one rank, the one whose PolyphyleticBase is the other.
std::optional<RankName> AgreedName(const std::vector<uint32_t> &descendants, const std::vector<NodeLabel> &labels,
                                   const TaxonomyStore &store) {
	std::optional<RankName> first, second;
	for (const uint32_t d : descendants) {
		const RankName &name = labels[d].front();
		if (!first || name == *first) {
			first = name;
		} else if (!second || name == *second) {
			second = name;
		} else {
			return std::nullopt;
		}
	}
	if (!second) {
		return first;
	}
	if (first->rank != second->rank) {
		return std::nullopt;
	}
	const std::string &a = store.NameText(first->rank, first->name);
	const std::string &b = store.NameText(second->rank, second->name);
	if (PolyphyleticBase(b, SuffixClass::kLetters) == a) {
		return second;
	}
	if (PolyphyleticBase(a, SuffixClass::kLetters) == b) {
		return first;
	}
	return std::nullopt;
}
} // namespace

std::vector<NodeLabel> PromoteCommonNames(std::vector<NodeLabel> labels, const TaxonomyStore &store,
                                          const TreeIndex &tree) {
	const uint32_t n = static_cast<uint32_t>(tree.size());
	// Each node's internal children: those of v are children[offsets[v] .. offsets[v + 1]).
	std::vector<uint32_t> offsets(n + 1, 0);
	for (uint32_t v = 0; v < n; v++) {
		if (v != tree.root() && !tree.is_tip(v)) {
			offsets[tree.parent(v) + 1]++;
		}
	}
	std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
	std::vector<uint32_t> children(offsets[n]);
	std::vector<uint32_t> next(offsets.begin(), offsets.end() - 1);
	for (uint32_t v = 0; v < n; v++) {
		if (v != tree.root() && !tree.is_tip(v)) {
			children[next[tree.parent(v)]++] = v;
		}
	}

	// Per node, once visited, one past the deepest rank its path from the root holds, its own label
	// included; 0 when the path holds none. A name promoted onto a node must be deeper than that.
	std::vector<uint8_t> path_bound(n, 0);
	std::vector<uint32_t> stack, descendants;
	for (const uint32_t v : PreorderNodes(tree)) {
		size_t bound = v == tree.root() ? 0 : path_bound[tree.parent(v)];
		if (!labels[v].empty()) {
			bound = std::max(bound, labels[v].back().rank + 1);
		}
		// v's nearest internal descendants with a non-empty label, found below the empty ones.
		descendants.clear();
		stack.assign(children.begin() + offsets[v], children.begin() + offsets[v + 1]);
		while (!stack.empty()) {
			const uint32_t d = stack.back();
			stack.pop_back();
			if (labels[d].empty()) {
				stack.insert(stack.end(), children.begin() + offsets[d], children.begin() + offsets[d + 1]);
			} else {
				descendants.push_back(d);
			}
		}
		for (bool more = !descendants.empty(); more;) {
			const auto name = AgreedName(descendants, labels, store);
			// A strain never moves (kStrainRank).
			if (!name || name->rank < bound || name->rank == kStrainRank) {
				break;
			}
			labels[v].push_back(*name);
			bound = name->rank + 1;
			for (const uint32_t d : descendants) {
				labels[d].erase(labels[d].begin());
				more = more && labels[d].size() > 1;
			}
		}
		path_bound[v] = static_cast<uint8_t>(bound);
	}
	return labels;
}

std::string FormatLabel(const NodeLabel &label, const TaxonomyStore &store) {
	std::string out;
	for (const auto &[rank, name] : label) {
		if (!out.empty()) {
			out += "; ";
		}
		out += RankedName(rank, store.NameText(rank, name));
	}
	return out;
}

std::string FormatLabel(const std::vector<LabelPart> &label) {
	std::string out;
	for (const auto &part : label) {
		if (!out.empty()) {
			out += "; ";
		}
		out += RankedName(part.rank, part.name);
	}
	return out;
}

namespace {
// The tips below a node at one rank, each by the name it gives there: a pinned tip by its pin, an
// unpinned one by its row. With them InjectPins finds the first tip in preorder that does not
// agree with a name, reading the tips again only for a name both `name` and `other_name` hold.
struct TipsAtRank {
	static constexpr uint32_t kNone = PinInjection::kNone;
	// The first pinned tip, its pin's name (kMissingName for none), and the first pinned tip whose
	// pin gives another.
	uint32_t pinned = kNone;
	NameId pinned_name = kMissingName;
	uint32_t other_pinned = kNone;
	// The first unpinned tip whose row gives a name, and that name; then the first whose row gives
	// another, and that one.
	uint32_t named = kNone;
	NameId name = kMissingName;
	uint32_t other_named = kNone;
	NameId other_name = kMissingName;
	// At the strain rank, the first unpinned tip whose row is informative and gives no strain: a
	// genome without the strain, which does not carry it.
	uint32_t strainless = kNone;
	// A name `name` and `other_name` both hold, once one has been asked about, and the first
	// unpinned tip whose row's name does not hold it.
	NameId held_by_both = kMissingName;
	uint32_t not_holding = kNone;
};

// InjectPins' work once its inputs are checked: each pin's injection into `labels`, read with the
// store, the tree and each node's row and pin. What is below each parent a pin is checked against
// is read once per parent, so that a wide polytomy of pinned tips does not visit every tip below
// it once per pin, and let go after the parent's last pin. A node an injection labels joins the
// labeled nodes of each parent above it already read, so that each pin reads the labels as the
// pins before it left them.
class PinInjector {
public:
	// `pins` are InjectPins' records, where an informative pin on a tip reads kInjected until its
	// tip is reached.
	PinInjector(std::vector<NodeLabel> &labels, const TaxonomyStore &store, const TreeIndex &tree,
	            const std::vector<std::optional<size_t>> &row_of_node,
	            const std::vector<std::optional<size_t>> &pin_of_node, const std::vector<PinInjection> &pins)
	    : labels_(labels), store_(store), tree_(tree), row_of_node_(row_of_node), pin_of_node_(pin_of_node),
	      node_at_(PreorderNodes(tree)) {
		for (const auto &record : pins) {
			if (record.outcome == PinInjectionOutcome::kInjected && tree.parent(record.tip) != TreeIndex::NO_PARENT) {
				pins_left_[tree.parent(record.tip)]++;
			}
		}
	}

	// Injects the informative pin `pin`, on `tip`, below `parent`, and returns the record of what
	// it did; after the parent's last pin, lets go of what is below it. It is called once for each
	// pin the constructor counted: an informative pin on a tip with a parent.
	PinInjection Inject(uint32_t tip, size_t pin, uint32_t parent) {
		const auto record = TryInject(tip, pin, parent);
		if (--pins_left_[parent] == 0) {
			pins_left_.erase(parent);
			below_.erase(parent);
		}
		return record;
	}

private:
	static constexpr uint32_t kNone = PinInjection::kNone;

	// The path's name at each rank, its shallowest holder, and the ranks to the anchor.
	struct Path {
		std::array<uint32_t, kRanks> holder;
		std::array<NameId, kRanks> held {};
		size_t below_anchor = 0;
	};
	// What is below a parent.
	struct Below {
		std::array<TipsAtRank, kRanks> tips;
		// The internal nodes below the parent with a label, in preorder.
		std::vector<uint32_t> labeled;
	};
	// A node that stands in the way of a pin, the rank at which it does, and, for a label, its name
	// there; kNone for none.
	struct Found {
		uint32_t node = kNone;
		size_t rank = 0;
		NameId name = kMissingName;
	};

	// Injects the pin, if the rule above InjectPins in the header allows it, and returns the record
	// of what it did.
	PinInjection TryInject(uint32_t tip, size_t pin, uint32_t parent) {
		const auto path = ReadPath(parent);
		size_t depth = 0;
		while (depth < kRanks && store_.PinName(pin, depth) != kMissingName) {
			depth++;
		}
		for (size_t r = 0; r < std::min(path.below_anchor, depth); r++) {
			if (path.holder[r] == kNone ||
			    !HoldsPinnedName(r, store_.NameText(r, path.held[r]), store_.NameText(r, store_.PinName(pin, r)))) {
				const NameId held = path.holder[r] == kNone ? kMissingName : path.held[r];
				return {PinInjectionOutcome::kDisagrees, tip, path.holder[r], r, kNone, held};
			}
		}
		if (path.below_anchor >= depth) {
			return {PinInjectionOutcome::kAlreadyHeld, tip, kNone, 0, kNone};
		}
		auto &below = ReadBelow(parent);
		const auto other_tip = FirstDisagreeingTip(parent, below, pin, path.below_anchor, depth);
		if (other_tip.node != kNone) {
			return {PinInjectionOutcome::kParentHoldsOtherNames, tip, parent, other_tip.rank, other_tip.node};
		}
		const auto losing = FirstLosingLabel(below, pin, path.below_anchor, depth);
		if (losing.node != kNone) {
			return {PinInjectionOutcome::kBelowHoldsOtherNames, tip, losing.node, losing.rank, kNone, losing.name};
		}
		Label(parent, pin, path.below_anchor, depth);
		return {PinInjectionOutcome::kInjected, tip, parent, path.below_anchor, kNone};
	}

	Path ReadPath(uint32_t parent) const {
		Path path;
		path.holder.fill(kNone);
		for (uint32_t a = parent; a != TreeIndex::NO_PARENT; a = tree_.parent(a)) {
			for (const auto &part : labels_[a]) {
				path.holder[part.rank] = a;
				path.held[part.rank] = part.name;
				path.below_anchor = std::max(path.below_anchor, part.rank + 1);
			}
		}
		return path;
	}

	// The name a tip gives at `rank`, and whether it is its pin's: a tip whose pin cleaning emptied
	// is read as unpinned, by its row.
	std::pair<NameId, bool> NamedAt(uint32_t tip, size_t rank) const {
		if (pin_of_node_[tip] && store_.IsPinInformative(*pin_of_node_[tip])) {
			return {store_.PinName(*pin_of_node_[tip], rank), true};
		}
		return {row_of_node_[tip] ? store_.Name(*row_of_node_[tip], rank) : kMissingName, false};
	}

	Below &ReadBelow(uint32_t parent) {
		const auto [it, added] = below_.try_emplace(parent);
		if (!added) {
			return it->second;
		}
		for (uint32_t p = tree_.pre(parent) + 1; p <= tree_.last(parent); p++) {
			const uint32_t v = node_at_[p];
			if (!tree_.is_tip(v)) {
				if (!labels_[v].empty()) {
					it->second.labeled.push_back(v);
				}
				continue;
			}
			for (size_t r = 0; r < kRanks; r++) {
				auto &at = it->second.tips[r];
				const auto [name, pinned] = NamedAt(v, r);
				if (pinned && at.pinned == kNone) {
					at.pinned = v;
					at.pinned_name = name;
				} else if (pinned && at.other_pinned == kNone && name != at.pinned_name) {
					at.other_pinned = v;
				} else if (!pinned && name != kMissingName && at.named == kNone) {
					at.named = v;
					at.name = name;
				} else if (!pinned && name != kMissingName && at.other_named == kNone && name != at.name) {
					at.other_named = v;
					at.other_name = name;
				} else if (!pinned && name == kMissingName && r == kStrainRank && at.strainless == kNone &&
				           HasInformativeRow(store_, row_of_node_[v])) {
					at.strainless = v;
				}
			}
		}
		return it->second;
	}

	// The first other tip below the parent, in preorder, that does not name what would be put
	// above it, and the shallowest rank it does not; the tip itself, whose pin gives the names,
	// never is. Ranks ascend, and a tip found at a deeper rank is kept only when earlier in
	// preorder, so the rank kept is the shallowest at which the tip kept does not agree.
	Found FirstDisagreeingTip(uint32_t parent, Below &below, size_t pin, size_t below_anchor, size_t depth) {
		Found found;
		for (size_t r = below_anchor; r < depth; r++) {
			const uint32_t other = FirstDisagreeingAt(parent, below.tips[r], r, store_.PinName(pin, r));
			if (other != kNone && (found.node == kNone || tree_.pre(other) < tree_.pre(found.node))) {
				found = {other, r};
			}
		}
		return found;
	}

	// The first tip in preorder below `parent` that does not agree with `name` at `rank`: a pinned
	// tip whose pin gives another name there, or none, or an unpinned tip whose row gives a name
	// that does not hold it (HoldsPinnedName), or, at the strain rank, is informative and gives
	// none; kNone when every tip agrees.
	uint32_t FirstDisagreeingAt(uint32_t parent, TipsAtRank &at, size_t rank, NameId name) {
		const auto holds = [&](NameId given) {
			return HoldsPinnedName(rank, store_.NameText(rank, given), store_.NameText(rank, name));
		};
		const uint32_t pinned = at.pinned != kNone && at.pinned_name != name ? at.pinned : at.other_pinned;
		uint32_t unpinned = kNone;
		if (at.named != kNone && !holds(at.name)) {
			unpinned = at.named;
		} else if (at.other_named != kNone && !holds(at.other_name)) {
			unpinned = at.other_named;
		} else if (at.other_named != kNone) {
			// Both names hold `name`, so every unpinned tip before `other_named`, giving the first,
			// does too, and the search starts there. Two names hold at most one name in common,
			// each holding only itself and its base, so it runs once for these tips at this rank.
			if (at.held_by_both != name) {
				at.held_by_both = name;
				at.not_holding = kNone;
				for (uint32_t p = tree_.pre(at.other_named); p <= tree_.last(parent); p++) {
					const uint32_t v = node_at_[p];
					if (!tree_.is_tip(v)) {
						continue;
					}
					const auto [given, by_pin] = NamedAt(v, rank);
					if (!by_pin && given != kMissingName && !holds(given)) {
						at.not_holding = v;
						break;
					}
				}
			}
			unpinned = at.not_holding;
		}
		if (at.strainless != kNone && (unpinned == kNone || tree_.pre(at.strainless) < tree_.pre(unpinned))) {
			unpinned = at.strainless;
		}
		if (pinned == kNone || unpinned == kNone) {
			return pinned == kNone ? unpinned : pinned;
		}
		return tree_.pre(pinned) < tree_.pre(unpinned) ? pinned : unpinned;
	}

	// The first labeled node below the parent, in preorder, that would lose a name once the pin's
	// names go above it, and the shallowest such rank, its parts ascending by rank: another name at
	// a rank to inject, or, on a label holding a rank to inject, a name deeper than the pin's,
	// which correction would remove with the label as that rank's second holder.
	Found FirstLosingLabel(const Below &below, size_t pin, size_t below_anchor, size_t depth) const {
		for (const uint32_t v : below.labeled) {
			bool holds_a_rank_to_inject = false;
			for (const auto &part : labels_[v]) {
				const bool to_inject = part.rank >= below_anchor && part.rank < depth;
				if ((to_inject && part.name != store_.PinName(pin, part.rank)) ||
				    (part.rank >= depth && holds_a_rank_to_inject)) {
					return {v, part.rank, part.name};
				}
				holds_a_rank_to_inject = holds_a_rank_to_inject || to_inject;
			}
		}
		return {};
	}

	// Appends the pin's names below the anchor to the parent's label, and keeps the labeled nodes
	// of the parents above it current (see the class comment).
	void Label(uint32_t parent, size_t pin, size_t below_anchor, size_t depth) {
		if (labels_[parent].empty()) {
			for (uint32_t a = tree_.parent(parent); a != TreeIndex::NO_PARENT; a = tree_.parent(a)) {
				const auto it = below_.find(a);
				if (it != below_.end()) {
					auto &labeled = it->second.labeled;
					const auto by_preorder = [&](uint32_t x, uint32_t y) {
						return tree_.pre(x) < tree_.pre(y);
					};
					labeled.insert(std::lower_bound(labeled.begin(), labeled.end(), parent, by_preorder), parent);
				}
			}
		}
		for (size_t r = below_anchor; r < depth; r++) {
			labels_[parent].push_back({r, store_.PinName(pin, r)});
		}
	}

	std::vector<NodeLabel> &labels_;
	const TaxonomyStore &store_;
	const TreeIndex &tree_;
	const std::vector<std::optional<size_t>> &row_of_node_;
	const std::vector<std::optional<size_t>> &pin_of_node_;
	const std::vector<uint32_t> node_at_;
	std::unordered_map<uint32_t, Below> below_;
	// The informative pins on each parent's tips not yet visited.
	std::unordered_map<uint32_t, uint32_t> pins_left_;
};
} // namespace

Injection InjectPins(std::vector<NodeLabel> labels, const TaxonomyStore &store, const TreeIndex &tree,
                     const std::vector<std::optional<size_t>> &row_of_node,
                     const std::vector<std::optional<size_t>> &pin_of_node) {
	const size_t n = tree.size();
	if (labels.size() != n || row_of_node.size() != n || pin_of_node.size() != n) {
		throw std::invalid_argument(
		    "InjectPins: " + std::to_string(labels.size()) + " labels, " + std::to_string(row_of_node.size()) +
		    " rows and " + std::to_string(pin_of_node.size()) + " pins for a tree of " + std::to_string(n) + " nodes");
	}
	constexpr uint32_t kNone = PinInjection::kNone;
	std::vector<PinInjection> pins(store.PinCount(), {PinInjectionOutcome::kNoTip, kNone, kNone, 0, kNone});
	for (uint32_t v = 0; v < n; v++) {
		if (row_of_node[v] && *row_of_node[v] >= store.RowCount()) {
			throw std::invalid_argument("InjectPins: node " + std::to_string(v) + " carries row " +
			                            std::to_string(*row_of_node[v]) + ", but the store has " +
			                            std::to_string(store.RowCount()));
		}
		if (!pin_of_node[v]) {
			continue;
		}
		const size_t pin = *pin_of_node[v];
		if (pin >= store.PinCount()) {
			throw std::invalid_argument("InjectPins: node " + std::to_string(v) + " carries pin " +
			                            std::to_string(pin) + ", but the store has " +
			                            std::to_string(store.PinCount()));
		}
		const auto misplaced = [&](const std::string &where) {
			return std::invalid_argument("InjectPins: pin '" + store.PinFeatureId(pin) + "' is on " + where);
		};
		if (!tree.is_tip(v)) {
			throw misplaced("internal node " + std::to_string(v));
		}
		if (pins[pin].tip != kNone) {
			throw misplaced("nodes " + std::to_string(pins[pin].tip) + " and " + std::to_string(v));
		}
		pins[pin].tip = v;
		// An informative pin's outcome is set below, once its tip is reached.
		pins[pin].outcome = store.IsPinInformative(pin) ? PinInjectionOutcome::kInjected : PinInjectionOutcome::kEmpty;
	}
	if (store.PinCount() == 0) {
		return {std::move(labels), std::move(pins)};
	}
	PinInjector injector(labels, store, tree, row_of_node, pin_of_node, pins);
	for (uint32_t tip = 0; tip < n; tip++) {
		if (!pin_of_node[tip] || pins[*pin_of_node[tip]].outcome == PinInjectionOutcome::kEmpty) {
			continue;
		}
		auto &record = pins[*pin_of_node[tip]];
		const uint32_t parent = tree.parent(tip);
		if (parent == TreeIndex::NO_PARENT) {
			record.outcome = PinInjectionOutcome::kNoParent;
			continue;
		}
		record = injector.Inject(tip, *pin_of_node[tip], parent);
	}
	return {std::move(labels), std::move(pins)};
}

DecorateResult Decorate(const CladeCountIndex &index, const TaxonomyStore &store, uint32_t min_count,
                        const std::vector<std::optional<size_t>> &row_of_node,
                        const std::vector<std::optional<size_t>> &pin_of_node) {
	const size_t n = index.Tree().size();
	if (store.PinCount() > 0 && (row_of_node.size() != n || pin_of_node.size() != n)) {
		throw std::invalid_argument("Decorate: a store with pins needs a row and a pin entry for each of the tree's " +
		                            std::to_string(n) + " nodes, not " + std::to_string(row_of_node.size()) + " and " +
		                            std::to_string(pin_of_node.size()));
	}
	auto assignment = AssignNames(index, min_count);
	auto backfill = BackfillNames(assignment, store, index.Tree());
	std::vector<PinInjection> pins;
	if (store.PinCount() > 0) {
		auto injection = InjectPins(std::move(backfill.labels), store, index.Tree(), row_of_node, pin_of_node);
		backfill.labels = std::move(injection.labels);
		pins = std::move(injection.pins);
	}
	auto labels = PromoteCommonNames(std::move(backfill.labels), store, index.Tree());
	return {std::move(assignment), std::move(labels), std::move(backfill.inverted), std::move(pins)};
}

namespace {
// A sum of doubles in the order they are added, as Python's sum() of floats is since 3.12, which
// scikit-bio's TreeNode.distance uses: Neumaier's compensated summation, the compensation added once
// at the end when it is finite. It follows CPython's builtin_sum_impl (Python/bltinmodule.c at
// v3.12.0, PSF License; see THIRD_PARTY_LICENSES.md, "CPython").
class PythonSum {
public:
	void Add(double x) {
		const double t = sum_ + x;
		compensation_ += std::fabs(sum_) >= std::fabs(x) ? (sum_ - t) + x : (x - t) + sum_;
		sum_ = t;
	}
	double Result() const {
		return compensation_ != 0 && std::isfinite(compensation_) ? sum_ + compensation_ : sum_;
	}

private:
	double sum_ = 0;
	double compensation_ = 0;
};
} // namespace

Recovery RecoverPolyphyleticNames(std::vector<NodeLabel> labels, const TaxonomyStore &store, const TreeIndex &tree,
                                  const std::vector<std::optional<double>> &lengths,
                                  const std::vector<int64_t> *node_ids) {
	RequireValuesPerNode("RecoverPolyphyleticNames", labels.size(), lengths.size(), "lengths", node_ids, tree);
	const size_t n = tree.size();

	// Each labeled node but the root belongs to the group of its nearest labeled ancestor, or of the
	// root when it has none, and its candidates are the rest of its group: no node of a group is
	// below another. Per group, rank and base, the group's polyphyletic forms of that base and the
	// nodes holding them, in preorder.
	std::vector<uint32_t> group(n, tree.root());
	std::map<std::tuple<uint32_t, size_t, std::string_view>, std::vector<std::pair<uint32_t, NameId>>> forms;
	for (const uint32_t v : PreorderNodes(tree)) {
		if (v == tree.root()) {
			continue;
		}
		const uint32_t p = tree.parent(v);
		group[v] = labels[p].empty() ? group[p] : p;
		for (const auto &[rank, name] : labels[v]) {
			// A strain has no forms here, so none is renamed (kStrainRank).
			if (rank == kStrainRank) {
				continue;
			}
			const std::string &text = store.NameText(rank, name);
			const std::string_view base = PolyphyleticBase(text, SuffixClass::kLetters);
			if (base.size() != text.size()) {
				forms[{group[v], rank, base}].push_back({v, name});
			}
		}
	}

	// The error for the edge above x having no finite length, met choosing among `choices` for `name`
	// at v; the choices are listed by name.
	const auto bad_length = [&](uint32_t v, uint32_t x, size_t rank, NameId name, std::vector<NameId> choices) {
		std::sort(choices.begin(), choices.end(),
		          [&](NameId a, NameId b) { return store.NameText(rank, a) < store.NameText(rank, b); });
		std::string listed;
		for (const NameId choice : choices) {
			listed += (listed.empty() ? "" : " or ") + RankedName(rank, store.NameText(rank, choice));
		}
		const auto &length = lengths[x];
		return std::invalid_argument("RecoverPolyphyleticNames: choosing a name for " +
		                             RankedName(rank, store.NameText(rank, name)) + " at node " +
		                             NodeName(node_ids, v) + " (" + listed + ") needs the branch_length of node " +
		                             NodeName(node_ids, x) + ", which is " +
		                             (!length               ? "NULL"
		                              : std::isnan(*length) ? "NaN"
		                                                    : "infinite"));
	};
	// The length of the path between v and s: the edges above each up to their lowest common
	// ancestor, v's from v up, then s's from s up, summed as scikit-bio's TreeNode.distance sums them.
	// Not TreeIndex::path_length: it subtracts distances from the root, which rounds differently, so
	// ties tax2tree has can fall apart, and it keeps no NULL length to name in an error.
	const auto distance = [&](uint32_t v, uint32_t s, size_t rank, NameId name, const std::vector<NameId> &choices) {
		const uint32_t lca = tree.lca(v, s);
		PythonSum total;
		for (const uint32_t from : {v, s}) {
			for (uint32_t x = from; x != lca; x = tree.parent(x)) {
				if (!lengths[x] || !std::isfinite(*lengths[x])) {
					throw bad_length(v, x, rank, name, choices);
				}
				total.Add(*lengths[x]);
			}
		}
		return total.Result();
	};

	// What the loop reads of another node's label is in `forms`, so v's label is rewritten in place
	// and every node still sees the labels as they were before the stage.
	Recovery out;
	for (uint32_t v = 0; v < n; v++) {
		// The root has no candidates: every labeled node is below it.
		if (v == tree.root()) {
			continue;
		}
		for (size_t i = 0; i < labels[v].size(); i++) {
			const auto [rank, name] = labels[v][i];
			const auto found = forms.find({group[v], rank, store.NameText(rank, name)});
			if (found == forms.end()) {
				continue;
			}
			// v holds `name` at `rank`, not a form of it, so it is not among the holders.
			const auto &candidates = found->second;
			std::vector<NameId> choices;
			for (const auto &candidate : candidates) {
				if (std::find(choices.begin(), choices.end(), candidate.second) == choices.end()) {
					choices.push_back(candidate.second);
				}
			}
			NameId best = choices.front();
			if (choices.size() > 1) {
				double best_distance = 0;
				best = kMissingName;
				for (const auto &[s, form] : candidates) {
					const double d = distance(v, s, rank, name, choices);
					if (best == kMissingName || d < best_distance ||
					    (d == best_distance && store.NameText(rank, form) < store.NameText(rank, best))) {
						best = form;
						best_distance = d;
					}
				}
			}
			labels[v][i].name = best;
			out.recovered.push_back({v, rank, name, best});
		}
	}
	out.labels = std::move(labels);
	return out;
}

Correction CorrectLabels(std::vector<NodeLabel> labels, const TaxonomyStore &store, const TreeIndex &tree) {
	RequireLabelPerNode("CorrectLabels", labels.size(), tree);
	constexpr uint32_t kNone = LabelRemoval::kNone;
	Correction out;
	// Per node, once visited, the nearest node on its path from the root, itself included, whose
	// label was kept. The kept labels on a path hold each rank from the domain to the deepest of
	// them once, each adding the ranks below the one above it, so there are at most kRanks of them.
	std::vector<uint32_t> kept(tree.size(), kNone);
	const auto kept_above = [&](uint32_t v) {
		return v == tree.root() ? kNone : kept[tree.parent(v)];
	};
	for (const uint32_t v : PreorderNodes(tree)) {
		kept[v] = kept_above(v);
		if (labels[v].empty()) {
			continue;
		}
		// The names the kept labels above v hold, and their nodes.
		std::array<uint32_t, kRanks> holder;
		std::array<NameId, kRanks> held;
		holder.fill(kNone);
		held.fill(kMissingName);
		for (uint32_t k = kept[v]; k != kNone; k = kept_above(k)) {
			for (const auto &[rank, name] : labels[k]) {
				holder[rank] = k;
				held[rank] = name;
			}
		}
		// v's own names, and the lineage of its deepest one.
		std::array<NameId, kRanks> own, expected;
		own.fill(kMissingName);
		for (const auto &[rank, name] : labels[v]) {
			own[rank] = name;
		}
		const RankName deepest = labels[v].back();
		NameId name = deepest.name;
		for (size_t r = deepest.rank;; r--) {
			expected[r] = name;
			if (r == 0) {
				break;
			}
			name = store.Parent(r, name);
		}

		std::optional<LabelRemoval> removal;
		for (size_t r = 0; r <= deepest.rank && !removal; r++) {
			if (holder[r] != kNone && own[r] != kMissingName) {
				removal = LabelRemoval {v, {}, r, LabelConflict::kRankTwice, expected[r], holder[r], held[r]};
			} else if (holder[r] == kNone && own[r] == kMissingName) {
				removal = LabelRemoval {v, {}, r, LabelConflict::kNoName, expected[r], kNone, kMissingName};
			} else {
				const uint32_t by = holder[r] != kNone ? holder[r] : v;
				const NameId observed = holder[r] != kNone ? held[r] : own[r];
				if (observed != expected[r] &&
				    !EqualIgnoringPolyphyly(r, store.NameText(r, observed), store.NameText(r, expected[r]))) {
					removal = LabelRemoval {v, {}, r, LabelConflict::kDifferentName, expected[r], by, observed};
				}
			}
		}
		if (removal) {
			removal->label = std::move(labels[v]);
			labels[v].clear();
			out.removals.push_back(std::move(*removal));
		} else {
			kept[v] = v;
		}
	}
	std::sort(out.removals.begin(), out.removals.end(),
	          [](const LabelRemoval &a, const LabelRemoval &b) { return a.node < b.node; });
	out.labels = std::move(labels);
	return out;
}

namespace {
std::string_view TrimSpace(std::string_view text) {
	while (!text.empty() && IsLineageSpace(text.front())) {
		text.remove_prefix(1);
	}
	while (!text.empty() && IsLineageSpace(text.back())) {
		text.remove_suffix(1);
	}
	return text;
}
} // namespace

std::vector<LabelPart> ParseNodeLabel(std::string_view label) {
	std::vector<LabelPart> parts;
	if (label.empty()) {
		return parts;
	}
	auto fail = [&](std::string_view component, const std::string &why) {
		throw std::invalid_argument("ParseNodeLabel: label \"" + std::string(label) + "\": component \"" +
		                            std::string(component) + "\" " + why);
	};
	// Each rank's component, once the label gives the rank.
	std::array<std::string_view, kRanks> component_at {};
	std::array<bool, kRanks> seen {};
	// The shallowest component with an empty name: no name at its rank, unless a deeper rank is
	// named, which makes it a gap.
	std::string_view empty_component;
	size_t empty_rank = kRanks;
	for (size_t start = 0;;) {
		const size_t end = std::min(label.find(';', start), label.size());
		const std::string_view component = TrimSpace(label.substr(start, end - start));
		if (component.empty()) {
			fail(component, "is empty");
		}
		if (component.size() < 3 || component.substr(1, 2) != "__") {
			fail(component, "is not a rank letter, two underscores and a name");
		}
		const char letter = component[0] == 'k' ? 'd' : component[0];
		const auto rank = static_cast<size_t>(std::find_if(kLineageRanks.begin(), kLineageRanks.end(),
		                                                   [&](const LineageRank &r) { return r.letter == letter; }) -
		                                      kLineageRanks.begin());
		if (rank == kRanks) {
			std::string letters;
			for (const auto &r : kLineageRanks) {
				letters += r.letter;
			}
			fail(component, "has an unknown rank letter; the letters are " + letters + ", and k for the domain");
		}
		const std::string_view name = component.substr(3);
		if (!name.empty() && IsLineageSpace(name.front())) {
			fail(component, "has a name that starts with whitespace");
		}
		if (StartsWithRankPrefix(name)) {
			fail(component, "has a name that starts with a rank prefix of its own");
		}
		if (seen[rank]) {
			fail(component, "gives a rank the label already has");
		}
		seen[rank] = true;
		component_at[rank] = component;
		if (name.empty()) {
			if (rank < empty_rank) {
				empty_rank = rank;
				empty_component = component;
			}
		} else {
			parts.push_back({rank, std::string(name)});
		}
		if (end == label.size()) {
			break;
		}
		start = end + 1;
	}
	std::sort(parts.begin(), parts.end(), [](const LabelPart &a, const LabelPart &b) { return a.rank < b.rank; });
	if (!parts.empty() && parts.back().rank > empty_rank) {
		fail(empty_component, "has an empty name, but the label names a deeper rank: a gap");
	}
	for (size_t i = 1; i < parts.size(); i++) {
		if (parts[i].rank != parts[i - 1].rank + 1) {
			fail(component_at[parts[i].rank], std::string("has no ") + kLineageRanks[parts[i - 1].rank + 1].column +
			                                      " above it in the label: a gap");
		}
	}
	return parts;
}

EmittedLineages EmitLineages(const TreeIndex &tree, const std::vector<std::vector<LabelPart>> &labels) {
	RequireLabelPerNode("EmitLineages", labels.size(), tree);
	const uint32_t n = static_cast<uint32_t>(tree.size());
	constexpr uint32_t kNone = EmittedLineages::kNone;
	EmittedLineages out;
	// Each tip's position in `tips`, which lists them by ascending node.
	std::vector<uint32_t> tip_position(n, kNone);
	for (uint32_t v = 0; v < n; v++) {
		if (tree.is_tip(v)) {
			tip_position[v] = static_cast<uint32_t>(out.tips.size());
			out.tips.push_back(v);
		}
	}
	out.holders.resize(out.tips.size());

	// The holder of each rank on the path from the root to the node being visited. Each internal
	// node on that path is on `path`, with the length `set` had when it was entered; the ranks it
	// set are set's entries after that, cleared again when the walk leaves its subtree.
	std::array<uint32_t, kRanks> holder;
	holder.fill(kNone);
	std::vector<std::pair<uint32_t, size_t>> path;
	std::vector<size_t> set;
	for (const uint32_t v : PreorderNodes(tree)) {
		while (!path.empty() && !tree.is_ancestor_or_self(path.back().first, v)) {
			for (size_t i = path.back().second; i < set.size(); i++) {
				holder[set[i]] = kNone;
			}
			set.resize(path.back().second);
			path.pop_back();
		}
		if (tree.is_tip(v)) {
			out.holders[tip_position[v]] = holder;
			continue;
		}
		path.push_back({v, set.size()});
		uint8_t ranks_seen = 0;
		for (const auto &part : labels[v]) {
			if (part.rank >= kRanks) {
				throw std::invalid_argument("EmitLineages: the label of node " + std::to_string(v) + " holds rank " +
				                            std::to_string(part.rank) + ", past the last");
			}
			if (ranks_seen & (1u << part.rank)) {
				throw std::invalid_argument("EmitLineages: the label of node " + std::to_string(v) + " holds the " +
				                            kLineageRanks[part.rank].column + " rank twice");
			}
			ranks_seen |= uint8_t(1u << part.rank);
			if (holder[part.rank] == kNone) {
				holder[part.rank] = v;
				set.push_back(part.rank);
			} else {
				out.repeats.push_back({v, part.rank, holder[part.rank]});
			}
		}
	}
	std::sort(out.repeats.begin(), out.repeats.end(), [](const RankRepeat &a, const RankRepeat &b) {
		return std::tie(a.node, a.rank) < std::tie(b.node, b.rank);
	});
	return out;
}

std::vector<PinCheck> CheckPins(const std::vector<PinInjection> &injections, const CorrectedDecoration &corrected,
                                const EmittedLineages &emitted, const TaxonomyStore &store, const TreeIndex &tree) {
	if (injections.size() != store.PinCount()) {
		throw std::invalid_argument("CheckPins: " + std::to_string(injections.size()) + " injections for " +
		                            std::to_string(store.PinCount()) + " pins");
	}
	RequireLabelPerNode("CheckPins", corrected.labels.size(), tree);
	constexpr uint32_t kNone = PinCheck::kNone;
	// A check's node is the emitted holder, kNone included.
	static_assert(PinCheck::kNone == EmittedLineages::kNone, "PinCheck::node takes EmittedLineages' kNone");
	// The name each part uniquing numbered had before it, by node and rank.
	std::unordered_map<uint64_t, const std::string *> unnumbered;
	unnumbered.reserve(corrected.numbered.size());
	for (const auto &numbering : corrected.numbered) {
		unnumbered.emplace(uint64_t(numbering.node) * kRanks + numbering.rank, &numbering.name);
	}
	// Why a pin injected or already held is not held at `rank`, where the tip's lineage takes its
	// name from `holder` (see CheckPins).
	const auto loss_at = [&](uint32_t tip, size_t rank, uint32_t holder) -> std::pair<PinLoss, size_t> {
		const auto on_path = [&](uint32_t v) {
			return v != tip && tree.is_ancestor_or_self(v, tip);
		};
		for (size_t i = 0; i < corrected.recovered.size(); i++) {
			if (corrected.recovered[i].rank == rank && corrected.recovered[i].node == holder) {
				return {PinLoss::kNameRecovered, i};
			}
		}
		std::optional<size_t> shallowest;
		for (size_t i = 0; i < corrected.removals.size(); i++) {
			const auto &removal = corrected.removals[i];
			if (on_path(removal.node) && removal.label.front().rank <= rank &&
			    (!shallowest || tree.depth(removal.node) < tree.depth(corrected.removals[*shallowest].node))) {
				shallowest = i;
			}
		}
		if (shallowest) {
			return {PinLoss::kLabelRemoved, *shallowest};
		}
		return {PinLoss::kDiffers, 0};
	};

	std::vector<PinCheck> checks;
	checks.reserve(injections.size());
	for (size_t pin = 0; pin < injections.size(); pin++) {
		const auto &injection = injections[pin];
		PinCheck check {PinCheckOutcome::kHeld, 0, kNone, PinLoss::kDiffers, 0};
		if (injection.outcome == PinInjectionOutcome::kNoTip || injection.outcome == PinInjectionOutcome::kEmpty) {
			check.outcome =
			    injection.outcome == PinInjectionOutcome::kNoTip ? PinCheckOutcome::kNoTip : PinCheckOutcome::kEmpty;
			checks.push_back(check);
			continue;
		}
		const auto found = std::lower_bound(emitted.tips.begin(), emitted.tips.end(), injection.tip);
		if (found == emitted.tips.end() || *found != injection.tip) {
			throw std::invalid_argument("CheckPins: pinned tip " + std::to_string(injection.tip) +
			                            " has no emitted lineage");
		}
		const auto &holders = emitted.holders[found - emitted.tips.begin()];
		for (size_t r = 0; r < kRanks && store.PinName(pin, r) != kMissingName; r++) {
			const std::string &pinned = store.NameText(r, store.PinName(pin, r));
			const uint32_t holder = holders[r];
			const std::string *name = nullptr;
			if (holder != EmittedLineages::kNone) {
				const auto mismatch = [&](const std::string &why) {
					return std::invalid_argument("CheckPins: tip " + std::to_string(injection.tip) +
					                             "'s emitted lineage takes the " + kLineageRanks[r].column +
					                             " from node " + std::to_string(holder) + ", " + why);
				};
				if (holder >= tree.size()) {
					throw mismatch("past the tree's " + std::to_string(tree.size()) + " nodes");
				}
				const LabelPart *part = PartAt(corrected.labels[holder], r);
				if (!part) {
					throw mismatch("whose label does not hold it");
				}
				const auto before = unnumbered.find(uint64_t(holder) * kRanks + r);
				name = before != unnumbered.end() ? before->second : &part->name;
			}
			if (name && *name == pinned) {
				continue;
			}
			if (name && HoldsPinnedName(r, *name, pinned)) {
				if (check.outcome == PinCheckOutcome::kHeld) {
					check = {PinCheckOutcome::kHeldAsForm, r, holder, PinLoss::kDiffers, 0};
				}
				check.forms.set(r);
				continue;
			}
			const bool injected = injection.outcome == PinInjectionOutcome::kInjected ||
			                      injection.outcome == PinInjectionOutcome::kAlreadyHeld;
			const auto [loss, record] =
			    injected ? loss_at(injection.tip, r, holder) : std::pair {PinLoss::kNotInjected, size_t(0)};
			check = {PinCheckOutcome::kNotHeld, r, holder, loss, record};
			break;
		}
		checks.push_back(check);
	}
	return checks;
}

std::string ErrorReason(std::string_view message, std::string_view who) {
	const std::string prefix = std::string(who) + ": ";
	if (message.starts_with(prefix)) {
		message.remove_prefix(prefix.size());
	}
	return std::string(message);
}

const LabelPart *PartAt(const std::vector<LabelPart> &label, size_t rank) {
	const auto found =
	    std::find_if(label.begin(), label.end(), [rank](const LabelPart &part) { return part.rank == rank; });
	return found == label.end() ? nullptr : &*found;
}

LabelPart *PartAt(std::vector<LabelPart> &label, size_t rank) {
	const LabelPart *part = PartAt(std::as_const(label), rank);
	return part ? &label[part - label.data()] : nullptr;
}

Binomials CorrectSpeciesBinomials(std::vector<std::vector<LabelPart>> labels, const TreeIndex &tree) {
	RequireLabelPerNode("CorrectSpeciesBinomials", labels.size(), tree);
	constexpr uint32_t kNone = TreeIndex::NO_PARENT;
	constexpr size_t kGenusRank = kSpeciesRank - 1;
	// Per internal node, the nearest node on its path from the root, itself included, whose label
	// holds a genus.
	std::vector<uint32_t> genus_holder(tree.size(), kNone);
	for (const uint32_t v : PreorderNodes(tree)) {
		if (tree.is_tip(v)) {
			continue;
		}
		const uint32_t above = v == tree.root() ? kNone : genus_holder[tree.parent(v)];
		genus_holder[v] = PartAt(labels[v], kGenusRank) ? v : above;
	}
	Binomials out;
	for (uint32_t v = 0; v < tree.size(); v++) {
		LabelPart *species = tree.is_tip(v) ? nullptr : PartAt(labels[v], kSpeciesRank);
		if (!species || genus_holder[v] == kNone) {
			continue;
		}
		const std::string &genus = PartAt(labels[genus_holder[v]], kGenusRank)->name;
		const std::string_view base = PolyphyleticBase(genus, SuffixClass::kLetters);
		const auto split = SplitSpecies(species->name);
		if (base.size() == genus.size() || !split) {
			continue;
		}
		const auto [genus_part, rest] = *split;
		if (genus_part == genus || PolyphyleticBase(genus_part, SuffixClass::kLetters) != base) {
			continue;
		}
		std::string corrected = genus + " " + std::string(rest);
		out.corrected.push_back({v, species->name, corrected});
		species->name = std::move(corrected);
	}
	out.labels = std::move(labels);
	return out;
}

UniqueNames MakeNamesUnique(std::vector<std::vector<LabelPart>> labels, const TaxonomyStore &store,
                            const TreeIndex &tree) {
	RequireLabelPerNode("MakeNamesUnique", labels.size(), tree);
	// Per rank: how many internal nodes hold each name, and every name the store or a label holds.
	std::array<std::unordered_map<std::string, uint32_t>, kRanks> holders;
	std::array<std::unordered_set<std::string>, kRanks> taken;
	for (size_t rank = 0; rank < kRanks; rank++) {
		for (NameId name = 0; name < store.NameCount(rank); name++) {
			taken[rank].insert(store.NameText(rank, name));
		}
	}
	for (uint32_t v = 0; v < tree.size(); v++) {
		if (tree.is_tip(v)) {
			continue;
		}
		for (const auto &[rank, name] : labels[v]) {
			holders[rank][name]++;
			taken[rank].insert(name);
		}
	}
	// Per rank and name, the next number to try.
	std::array<std::unordered_map<std::string, uint32_t>, kRanks> next;
	UniqueNames out;
	for (const uint32_t v : PreorderNodes(tree)) {
		if (tree.is_tip(v)) {
			continue;
		}
		for (auto &[rank, name] : labels[v]) {
			if (holders[rank][name] < 2) {
				continue;
			}
			uint32_t &number = next[rank].try_emplace(name, 1).first->second;
			while (taken[rank].count(name + "_" + std::to_string(number))) {
				number++;
			}
			out.numbered.push_back({v, rank, name, number});
			name += "_" + std::to_string(number++);
		}
	}
	std::sort(out.numbered.begin(), out.numbered.end(), [](const NameNumbering &a, const NameNumbering &b) {
		return std::tie(a.node, a.rank) < std::tie(b.node, b.rank);
	});
	out.labels = std::move(labels);
	return out;
}

CorrectedDecoration CorrectDecoration(std::vector<NodeLabel> labels, const TaxonomyStore &store, const TreeIndex &tree,
                                      const CorrectionOptions &options,
                                      const std::vector<std::optional<double>> &lengths,
                                      const std::vector<int64_t> *node_ids) {
	CorrectedDecoration out;
	if (options.recover_polyphyletic) {
		auto recovery = RecoverPolyphyleticNames(std::move(labels), store, tree, lengths, node_ids);
		labels = std::move(recovery.labels);
		out.recovered = std::move(recovery.recovered);
	}
	auto correction = CorrectLabels(std::move(labels), store, tree);
	out.removals = std::move(correction.removals);
	// From here on a stage can make a name the store lacks, so labels are text.
	std::vector<std::vector<LabelPart>> text;
	text.reserve(correction.labels.size());
	for (const auto &label : correction.labels) {
		auto &parts = text.emplace_back();
		for (const auto &[rank, name] : label) {
			parts.push_back({rank, store.NameText(rank, name)});
		}
	}
	if (options.correct_binomials) {
		auto binomials = CorrectSpeciesBinomials(std::move(text), tree);
		text = std::move(binomials.labels);
		out.binomials = std::move(binomials.corrected);
	}
	if (options.unique_names) {
		auto unique = MakeNamesUnique(std::move(text), store, tree);
		text = std::move(unique.labels);
		out.numbered = std::move(unique.numbered);
	}
	out.labels = std::move(text);
	return out;
}

void PromoteToMultifurcation(const TreeIndex &tree, std::vector<std::optional<std::string>> &labels,
                             const std::vector<bool> &is_fragment, const std::vector<int64_t> *node_ids) {
	RequireValuesPerNode("PromoteToMultifurcation", labels.size(), is_fragment.size(), "fragment flags", node_ids,
	                     tree);
	const size_t n = tree.size();
	const auto labeled = [&](uint32_t v) {
		return labels[v] && !labels[v]->empty();
	};

	// Every label is read before any moves, so a bad one leaves `labels` as it was.
	for (uint32_t v = 0; v < n; v++) {
		if (tree.is_tip(v) || !labeled(v)) {
			continue;
		}
		try {
			ParseNodeLabel(*labels[v]);
		} catch (const std::invalid_argument &e) {
			throw std::invalid_argument("PromoteToMultifurcation: the label of node " + NodeName(node_ids, v) +
			                            " cannot be read: " + ErrorReason(e.what(), "ParseNodeLabel"));
		}
	}

	// The nodes in postorder, children by ascending index: v's position is last(v) - depth(v) (see
	// AssignNames).
	std::vector<uint32_t> postorder(n);
	for (uint32_t v = 0; v < n; v++) {
		postorder[tree.last(v) - tree.depth(v)] = v;
	}
	// Each node's child count, and the sum of its children, which gives a two-child node's other
	// child; and whether every tip below a node is a fragment.
	std::vector<uint32_t> child_count(n, 0);
	std::vector<uint64_t> child_sum(n, 0);
	std::vector<bool> only_fragments(n);
	for (uint32_t v = 0; v < n; v++) {
		only_fragments[v] = !tree.is_tip(v) || is_fragment[v];
	}
	for (const uint32_t v : postorder) {
		const uint32_t p = tree.parent(v);
		if (p != TreeIndex::NO_PARENT) {
			child_count[p]++;
			child_sum[p] += v;
			only_fragments[p] = only_fragments[p] && only_fragments[v];
		}
	}

	for (const uint32_t v : postorder) {
		const uint32_t p = tree.parent(v);
		if (p == TreeIndex::NO_PARENT || tree.is_tip(v) || !labeled(v) || labeled(p) || child_count[p] != 2) {
			continue;
		}
		const auto sibling = static_cast<uint32_t>(child_sum[p] - v);
		if (only_fragments[sibling]) {
			labels[p] = std::move(labels[v]);
			labels[v].reset();
		}
	}
}

} // namespace miint
