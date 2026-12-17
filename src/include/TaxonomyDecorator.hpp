#pragma once

#include "TaxonomyStore.hpp"
#include "TreeIndex.hpp"

#include <array>
#include <bitset>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace miint {

// The scoring rule that decides which node of a tree a taxonomy name is assigned to:
// tax2tree's F1 measure. For a node, c is the number of informative tips below it carrying
// the name, m the number of informative tips below it, and total the number of informative
// tips in the tree carrying the name. Precision is c/m and recall c/total, so
// F1 = 2pr/(p+r) = 2c/(total+m), and nodes are compared by exact integer cross-multiplication.
// tax2tree compares F1 as doubles, so two nodes whose F1 is the same rational can come out
// unequal there: c=2, m=2 against c=3, m=5 at total=4 gives 0.6666666666666666 against
// 0.6666666666666665. Here they tie.
//
// Contract. Decoration finds each name's lowest eligible nodes by searching at most two root
// paths, and that search relies on both of these:
//   1. A node is eligible for a name exactly when its count c reaches a threshold that depends
//      only on (total, min_count) and is at least 1 and at least ceil(total/2). Counts never
//      decrease toward the root, so a name's eligible nodes are closed upward. A threshold of
//      at least 1 keeps every node without the name ineligible, and one of at least
//      ceil(total/2) means two disjoint eligible nodes hold at least total between them, so
//      there are at most two lowest ones, and two only when each holds exactly half of an
//      even total.
//   2. The score depends on (c, m, total) only.
// A rule that breaks (1), for example one under which an ancestor is ineligible while a
// descendant is eligible, breaks that search. Decoration would then need per-node count maps
// merged up the tree, small-to-large: O(n log n) map operations to build, against O(n) work to
// build this index and two binary searches per count. Nothing here supports that.
//
// The F-beta family generalizes F1 as (1+b^2)c/(b^2 total+m). For beta = 2 or 1/2 its cross
// products reach 5L^2 for L tips, against F1's 2L^2, which overflows uint64 at kMaxTips: it
// would need a cap of 2^30 tips, or wider products.
struct F1Score {
	// The most tips a tree may have. Every count is at most this, so the cross products in
	// Compare, at most kMaxTips * 2 * kMaxTips = 2^63, fit in uint64.
	static constexpr uint32_t kMaxTips = uint32_t(1) << 31;

	// The count a node needs to be eligible for a name: max(min_count, ceil(total/2)), so
	// recall is at least one half (2c >= total) and c is at least min_count. Throws
	// std::invalid_argument when min_count is 0, which would let a node with no informative
	// tips be eligible, with precision 0/0.
	static uint32_t Threshold(uint32_t total, uint32_t min_count);

	// Orders two nodes' scores for one name by F1: greater when (c1, m1) scores higher than
	// (c2, m2). Requires 1 <= c <= m <= kMaxTips and c <= total <= kMaxTips for each.
	static std::strong_ordering Compare(uint32_t c1, uint32_t m1, uint32_t c2, uint32_t m2, uint32_t total);

	// F1 as a double, for reporting only; nodes are ordered by Compare.
	static double ScoreForReport(uint32_t c, uint32_t m, uint32_t total);
};

// The tree's nodes in preorder: entry p is the node at preorder position p, so each node comes after
// its parent, and a node's subtree is the entries tree.pre(v) to tree.last(v).
std::vector<uint32_t> PreorderNodes(const TreeIndex &tree);

// Counts of taxonomy names over a tree's subtrees: for a node, a rank and a name, how many
// informative tips below the node carry the name, in two binary searches.
//
// Each subtree is a contiguous range of preorder positions (TreeIndex), so the tips carrying
// a name, listed by preorder position, hold the ones below a node as one contiguous run.
// Memory is O(n) per-node arrays, one entry per (informative tip, named rank), and one offset
// per name in the store.
//
// A tip is informative when it carries a taxonomy row that kept a lineage after cleaning
// (TaxonomyStore::IsInformative). A tip with no row, or with a row cleaning emptied, counts
// in TipCount only.
//
// Accessors take nodes, ranks (kLineageRanks indexes) and NameIds in range for the tree and
// store the index was built from; kMissingName is not a NameId.
class CladeCountIndex {
public:
	// `row_of_node` has one entry per node of `tree`: the store row a tip carries, or nullopt.
	// Throws std::invalid_argument when its size is not the tree's, when an internal node
	// carries a row, when a row is out of range for `store`, or when the tree has more than
	// F1Score::kMaxTips tips.
	CladeCountIndex(TreeIndex tree, const TaxonomyStore &store, const std::vector<std::optional<size_t>> &row_of_node);

	const TreeIndex &Tree() const;

	// Informative tips below `node` (itself included) carrying `name` at `rank`.
	uint32_t CladeCount(uint32_t node, size_t rank, NameId name) const;
	// Informative tips below `node`: the denominator of precision. tax2tree calls it NumTips.
	uint32_t InformativeTipCount(uint32_t node) const;
	// All tips below `node`, informative or not: what tax2tree breaks ties between equally
	// scored nodes with.
	uint32_t TipCount(uint32_t node) const;
	// Informative tips in the tree carrying `name` at `rank`: the denominator of recall.
	uint32_t Total(size_t rank, NameId name) const;

	// The number of names at `rank` in the store the index was built from; NameIds at that
	// rank are 0..NameCount-1.
	size_t NameCount(size_t rank) const;
	// The preorder positions of the informative tips carrying `name` at `rank`, ascending.
	std::span<const uint32_t> Occurrences(size_t rank, NameId name) const;
	// The node at preorder position `p`.
	uint32_t NodeAtPreorder(uint32_t p) const;

private:
	TreeIndex tree_;
	// The node at each preorder position.
	std::vector<uint32_t> node_at_;
	// Over preorder positions: entry p counts the tips (informative tips) at positions less than p.
	std::vector<uint32_t> tip_prefix_;
	std::vector<uint32_t> informative_prefix_;
	// Per rank, the preorder positions of the informative tips carrying each name, ascending:
	// name k's are occurrences_[rank][offsets_[rank][k] .. offsets_[rank][k + 1]).
	std::array<std::vector<uint32_t>, kLineageRanks.size()> offsets_;
	std::array<std::vector<uint32_t>, kLineageRanks.size()> occurrences_;
};

// A name's lowest eligible nodes at `rank`: the nodes whose count reaches `threshold` while no
// child's does, in ascending preorder. There are none when even the root falls short of
// `threshold`, and two only when each holds exactly half of an even total. Throws
// std::invalid_argument for a threshold below 1 or below ceil(Total/2), which
// F1Score::Threshold never gives.
std::vector<uint32_t> LowestEligibleNodes(const CladeCountIndex &index, size_t rank, NameId name, uint32_t threshold);

// The min_count rank `rank` uses: `min_count`, except 1 at strain, the last rank. A strain on
// one tip can be held alone only by nodes spanning that tip, and under a min_count of 2 it would
// be eligible nowhere.
uint32_t MinCountAt(size_t rank, uint32_t min_count);

// Per node, bit r is set when rank r is safe there: exactly one name is eligible at rank r, each
// name's threshold being F1Score::Threshold(Total, MinCountAt(r, min_count)). Tips get 0, since
// no name is assigned to a tip. Throws std::invalid_argument when min_count is 0.
std::vector<uint8_t> RankSafeMasks(const CladeCountIndex &index, uint32_t min_count);

// The ranks a node takes names at, from its safe mask: the run of safe ranks that starts at its
// shallowest safe rank and stops at the first unsafe rank after it (tax2tree's pick_names).
uint8_t PickedRanks(uint8_t safe_mask);

// A name assigned to a node, and the counts its score came from: c of the node's m informative
// tips carry the name, of `total` in the tree.
struct NameScore {
	size_t rank;
	NameId name;
	uint32_t node;
	uint32_t c;
	uint32_t m;
	uint32_t total;

	bool operator==(const NameScore &) const = default;
};

// Why a name some informative tip carries was assigned to no node.
enum class NotPlacedReason {
	// Fewer tips carry it than its rank's min_count.
	kNeverEligible,
	// Eligible, but at every internal node where it is, so is another name at its rank.
	kNeverRankSafe,
	// Its rank is safe somewhere, but at each such node an unsafe shallower rank ended the
	// node's run of picked ranks first.
	kBlockedByContiguity,
	// A strain whose every candidate holds an informative tip without it.
	kNoCladeOfItsOwn,
};

struct NotPlacedName {
	size_t rank;
	NameId name;
	uint32_t total;
	NotPlacedReason reason;

	bool operator==(const NotPlacedName &) const = default;
};

// The names AssignNames gave each internal node, with the counts each score came from, and the
// names it gave no node, with why.
class NameAssignment {
public:
	// The names assigned to `node`, by ascending rank; empty for most nodes and every tip.
	std::span<const NameScore> NamesAt(uint32_t node) const;
	// The deepest of NamesAt(node), or nullptr when it is empty (tax2tree's
	// set_preliminary_name_and_rank).
	const NameScore *Preliminary(uint32_t node) const;
	// Every assigned name, by (rank, name).
	const std::vector<NameScore> &Scores() const;
	// Every name with an informative tip that was assigned nowhere, by (rank, name).
	const std::vector<NotPlacedName> &NotPlaced() const;

private:
	friend NameAssignment AssignNames(const CladeCountIndex &index, uint32_t min_count);
	// Keeps `scores` and `not_placed`, both by (rank, name), and groups the scores by node.
	NameAssignment(std::vector<NameScore> scores, std::vector<NotPlacedName> not_placed, uint32_t node_count);

	std::vector<NameScore> scores_;
	std::vector<NotPlacedName> not_placed_;
	// The scores again, grouped by node, each node's by ascending rank: node v's are
	// by_node_[node_offsets_[v] .. node_offsets_[v + 1]).
	std::vector<NameScore> by_node_;
	std::vector<uint32_t> node_offsets_;
};

// Assigns each name to the node that scores best for it (tax2tree's pick_names and
// name_node_score_fold). A node's candidates are its picked ranks (PickedRanks of its
// RankSafeMasks entry), each for the one name eligible there. A name's best candidate has the
// highest F1 (F1Score::Compare), then the fewest tips (TipCount), then is the latest in
// postorder, children visited in ascending index as TreeIndex visits them. At the strain rank, the
// last, only a candidate whose informative tips all carry the strain (c == m) may take it: a
// strain names one genome or a few, so a node holding a genome without it is not its clade, and
// the strain would reach that genome. A strain with candidates but no such one is placed nowhere
// (kNoCladeOfItsOwn). Throws std::invalid_argument when min_count is 0.
NameAssignment AssignNames(const CladeCountIndex &index, uint32_t min_count);

// A name on a node at a rank (a kLineageRanks index).
struct RankName {
	size_t rank;
	NameId name;

	bool operator==(const RankName &) const = default;
};

// A node's label: its names by ascending rank, at most one per rank.
using NodeLabel = std::vector<RankName>;

// A node whose preliminary name is at a shallower rank than its nearest named ancestor's
// (tax2tree's levels < 0). tax2tree empties such a node's label, losing a name AssignNames
// placed, unless the name is a domain, which it never compares; here the node keeps its
// preliminary name, and this records that the ranks were inverted, at the domain too.
struct InvertedBackfill {
	uint32_t node;
	size_t rank;
	NameId name;
	uint32_t ancestor;
	size_t ancestor_rank;

	bool operator==(const InvertedBackfill &) const = default;
};

struct Backfill {
	// One label per node of the tree.
	std::vector<NodeLabel> labels;
	// By ascending node.
	std::vector<InvertedBackfill> inverted;
};

// Each node's label after tax2tree's set_preliminary_name_and_rank and backfill_names_gap. An
// internal node keeps its preliminary name (NameAssignment::Preliminary), preceded by the
// names the hierarchy (TaxonomyStore::Parent) gives it at the ranks between that name's rank
// and the preliminary rank of its nearest named ancestor, the nearest ancestor with a
// preliminary name. The node's other assigned names are dropped; where the fill reaches their
// ranks, the hierarchy's names stand in their place.
//   - Tips, and internal nodes with no preliminary name, get an empty label.
//   - With no named ancestor, the root included, the fill reaches rank 0. tax2tree skips such
//     a node and keeps its name alone, so the shallower names AssignNames placed on it are lost:
//     a root named down to the phylum leaves every lineage without a domain.
//   - With the ancestor's rank equal to the node's or one above it, there is no gap to fill.
//   - With the ancestor's rank deeper than the node's, the node keeps its preliminary name
//     alone and `inverted` records it. tax2tree empties the label.
// `assignment` must come from AssignNames over an index built on `tree` and `store`.
Backfill BackfillNames(const NameAssignment &assignment, const TaxonomyStore &store, const TreeIndex &tree);

// Whether two names at `rank` (a kLineageRanks index) are one taxon, polyphyletic suffixes aside
// (tax2tree's equal_ignoring_polyphyletic): their PolyphyleticBase in kLettersAndDigits are equal,
// so "Foo_A", "Foo_B", "Foo_1" and "Foo" all match. A species name is split at its first space into
// a genus part and the rest of the name, everything after that space; a name with no space is all
// genus part, its rest empty. The two names match when their genus parts match and their rests
// match, each without its suffix. Never throws.
bool EqualIgnoringPolyphyly(size_t rank, std::string_view a, std::string_view b);

// tax2tree's commonname_promotion over the labels BackfillNames gave a tree's nodes. In preorder,
// each internal node finds its nearest descendants with a non-empty label, searching below the
// empty ones, and takes their first names. While those agree, it appends the name to its own
// label and removes it from each of theirs, stopping after the round that leaves one of them with
// one name or none, so a descendant's last name can be taken. With one such descendant, agreement
// is trivial, so a name moves up to the topmost node whose only labeled descendant holds it.
//   - Two names agree when they are equal, or when, at one rank, one is the other's
//     PolyphyleticBase, and the suffixed one is promoted. tax2tree matches by substring, so Baci
//     and Bacillus_A agree there.
//   - A name no deeper than every rank the node's path from the root holds, its own label
//     included, stops the node's promotion before it is appended: a promoted name says the node is
//     that taxon, which must fit below what the node's lineage already says it is, and a node with
//     an empty label says what its ancestors say. Such a name can only come from an inverted-rank
//     node, so an inverted name stays on the node it was placed on, and an inverted-rank node takes
//     no name at a rank its path holds above it. tax2tree appends the name, which moves an inverted
//     name up, or gives a label two names at one rank or a shallower name after deeper ones.
//   - A strain stops the node's promotion: it is on the clade of the genomes that carry it, and
//     moving it up would give it to the other genomes there. tax2tree has no strain rank.
// Labels stay by ascending rank. `labels` must come from BackfillNames over `tree` and `store`.
std::vector<NodeLabel> PromoteCommonNames(std::vector<NodeLabel> labels, const TaxonomyStore &store,
                                          const TreeIndex &tree);

// A label as text: its names in rank order, each after its rank's letter and two underscores
// ("d__Bacteria", "s__Escherichia coli"), joined by "; ". An empty label gives "".
std::string FormatLabel(const NodeLabel &label, const TaxonomyStore &store);

// What InjectPins did with one pin. A pinned tip's path is its ancestors, from its parent to the
// root; the path's name at a rank is the one its shallowest label holding the rank gives, as
// EmitLineages reads it, and the anchor is the deepest rank a label on the path holds.
enum class PinInjectionOutcome {
	// The pin's names below the anchor were appended to the label of `node`, the tip's parent,
	// `rank` being the shallowest of them.
	kInjected,
	// The path holds every rank the pin names, each with a name that holds the pin's
	// (HoldsPinnedName): there was nothing to inject.
	kAlreadyHeld,
	// At `rank`, at or above the anchor, the path's name, on `node`, does not hold the pin's, or no
	// label on the path holds the rank (`node` is kNone).
	kDisagrees,
	// `other_tip`, the first in preorder below `node` (the tip's parent), would take at `rank` a
	// name it does not name: its pin names another there, or none, or its taxonomy row, when it has
	// no pin, names one that does not hold the pin's, or, at the strain rank, is informative and
	// names none. A tip whose pin cleaning emptied is read as unpinned, by its row.
	kParentHoldsOtherNames,
	// Every tip agrees, but `node`, the first internal node in preorder below the tip's parent
	// whose label would lose a name, holds one at `rank`, the shallowest such: another name at a
	// rank to inject (a form of the pin's included), which the names put above would override; or,
	// on a label holding a rank to inject, a name deeper than the pin's, which correction would
	// remove with the label as that rank's second holder.
	kBelowHoldsOtherNames,
	// The tip is the root, so no node above it can take a name.
	kNoParent,
	// No tip carries the pin.
	kNoTip,
	// Cleaning left the pin, on a tip, no lineage (TaxonomyStore::IsPinInformative); an emptied pin
	// on no tip is kNoTip.
	kEmpty,
};

struct PinInjection {
	static constexpr uint32_t kNone = UINT32_MAX;
	PinInjectionOutcome outcome;
	// The tip carrying the pin; kNone for kNoTip.
	uint32_t tip;
	// As the outcome says; kNone and 0 where it says nothing.
	uint32_t node;
	size_t rank;
	uint32_t other_tip;
	// kDisagrees: the path's name at `rank`, kMissingName when no label holds it.
	// kBelowHoldsOtherNames: the name `node`'s label holds there, which it would lose. Promotion
	// can move it after, so a caller cannot read it from the labels Decorate returns.
	// kMissingName otherwise.
	NameId name = kMissingName;

	bool operator==(const PinInjection &) const = default;
};

struct Injection {
	// One label per node.
	std::vector<NodeLabel> labels;
	// One per pin of the store, by pin.
	std::vector<PinInjection> pins;
};

// Injects pins, known lineages for listed tips, into the labels BackfillNames gave a tree's nodes.
// For each pinned tip, by ascending node, the pin's names below the anchor are appended to its
// parent's label when the path holds, at every rank from the domain to the anchor, a name that
// holds the pin's (HoldsPinnedName), and every other tip below the parent agrees with the names: a
// pinned tip's pin names each of them, and an unpinned tip's row names nothing at their ranks or a
// name that holds them, except that an informative row naming no strain does not carry a strain
// to inject (a strain names one genome or a few; a tip with no row is no genome). Then no label
// below the parent may lose a name (kBelowHoldsOtherNames): it may hold the very names at those
// ranks, which correction removes as a second holder, but not another, a form of them included,
// and, if it holds one of them, no name deeper than the pin's. A tip whose path holds no name gets
// its whole pin, under the same checks. Each pin reads the labels as the pins before it left them,
// so a second tip pinned to the same names under one parent finds them held. tax2tree's
// backfill_from_secondary differs: it starts below the deepest name of the tip's nearest labeled
// ancestor and compares none of the ranks above; it injects nothing for a tip with no labeled
// ancestor or whose anchor is a species; and it refuses a parent whose pinned tips have more than
// one deepest name, reading no taxonomy row and no label below.
// `row_of_node` and `pin_of_node` have one entry per node of `tree`: the store row (as the
// CladeCountIndex was given) and the store pin a tip carries, or nullopt. Throws
// std::invalid_argument when `labels`, `row_of_node` or `pin_of_node` differ in size from `tree`,
// for a row or pin out of range, and for a pin on an internal node or on two tips.
Injection InjectPins(std::vector<NodeLabel> labels, const TaxonomyStore &store, const TreeIndex &tree,
                     const std::vector<std::optional<size_t>> &row_of_node,
                     const std::vector<std::optional<size_t>> &pin_of_node);

// Decoration: AssignNames, then BackfillNames, then InjectPins when the store has pins, then
// PromoteCommonNames.
struct DecorateResult {
	NameAssignment assignment;
	// One label per node, after promotion.
	std::vector<NodeLabel> labels;
	// The inversions BackfillNames recorded.
	std::vector<InvertedBackfill> inverted;
	// InjectPins' record, one per pin of the store.
	std::vector<PinInjection> pins;
};

// `row_of_node` and `pin_of_node` are InjectPins', read only when the store has pins, and then
// required. Throws std::invalid_argument when min_count is 0, or, before any scoring, when the store
// has pins and either has not one entry per node.
DecorateResult Decorate(const CladeCountIndex &index, const TaxonomyStore &store, uint32_t min_count,
                        const std::vector<std::optional<size_t>> &row_of_node = {},
                        const std::vector<std::optional<size_t>> &pin_of_node = {});

// A name sibling recovery replaced: at `rank` of `node`'s label, `from` became `to`.
struct NameRecovery {
	uint32_t node;
	size_t rank;
	NameId from;
	NameId to;

	bool operator==(const NameRecovery &) const = default;
};

struct Recovery {
	// One label per node.
	std::vector<NodeLabel> labels;
	// By ascending node, then rank.
	std::vector<NameRecovery> recovered;
};

// tax2tree's recover_from_polyphyletic_sibling over the labels promotion gave a tree's nodes: a name
// takes a polyphyletic form of itself that a nearby label holds. A node's candidates are the
// nearest labeled descendants of its nearest labeled ancestor (of the root, labeled or not, when it
// has none), outside its own subtree. A name N at rank r of its label is replaced when a candidate
// holds at r a name M other than N whose PolyphyleticBase in kLetters is N: with one such M among
// them all, N becomes M; with two or more, the M of the candidate nearest by path length, then the
// smallest. Every node reads the labels as they were before the stage, so no replacement depends on
// the order nodes are visited in. The root has no candidates, so its names never change.
//
// `lengths` holds the length of the edge above each node, the root's ignored; the path between two
// nodes is the edges above each up to their lowest common ancestor, negative lengths summed as
// given. Paths are measured only to choose between two or more names, and a length on one that is
// NULL, NaN or infinite throws std::invalid_argument: "choosing a name for <N> at node <v> (<M1> or
// <M2>...) needs the branch_length of node <w>, which is NULL|NaN|infinite", names with their rank
// letter, the M by name. `node_ids` (optional, as TreeIndex::Build's) names nodes in errors. Throws
// std::invalid_argument when `labels`, `lengths` or `node_ids` differ in size from `tree`.
// tax2tree measures the path to every candidate holding a form of N, even when they all hold the
// same one, raises on any missing length on a measured path (scikit-bio's NoLengthError), and fails
// on a root holding a name with a polyphyletic form elsewhere.
// `labels` has one entry per node of `tree`, each a label of names in `store` by ascending rank.
Recovery RecoverPolyphyleticNames(std::vector<NodeLabel> labels, const TaxonomyStore &store, const TreeIndex &tree,
                                  const std::vector<std::optional<double>> &lengths,
                                  const std::vector<int64_t> *node_ids = nullptr);

// How a node's path disagrees, at one rank, with the lineage its label's deepest name has in the
// store, whose names are the taxonomy's and the pins'.
enum class LabelConflict {
	// The one label on the path holding the rank holds another name there (EqualIgnoringPolyphyly).
	kDifferentName,
	// No label on the path holds the rank.
	kNoName,
	// Two labels on the path hold the rank.
	kRankTwice,
};

// A label CorrectLabels removed, and why: the first rank, from the domain down, at which the
// node's path disagreed with the lineage of the label's deepest name.
struct LabelRemoval {
	static constexpr uint32_t kNone = UINT32_MAX;
	uint32_t node;
	// The label as it was, never empty.
	NodeLabel label;
	size_t rank;
	LabelConflict conflict;
	// The lineage's name at `rank`.
	NameId expected;
	// The shallowest node on the path whose label holds `rank`, and its name there; kNone and
	// kMissingName for kNoName. For kRankTwice, the other holder is `node` itself.
	uint32_t holder;
	NameId held;

	bool operator==(const LabelRemoval &) const = default;
};

struct Correction {
	// One label per node.
	std::vector<NodeLabel> labels;
	// By ascending node.
	std::vector<LabelRemoval> removals;
};

// tax2tree's correct_decorated over the labels promotion gave a tree's nodes: removes each label
// that disagrees with the store's lineages, the taxonomy's and the pins'. Nodes are judged in
// preorder, the root included, each against its path from the root, its own label included, with
// the labels removed before it gone. At each rank from the domain to the label's deepest, the path
// must hold one name, the one the deepest name's lineage holds there (TaxonomyStore::Parent),
// suffixes aside (EqualIgnoringPolyphyly). At the first rank that fails, the whole label is
// removed, its names that agree too, as tax2tree does: the conflict usually means a name was paired
// with the wrong ones. A removal leaves a hole in the path of every labeled node below that relied
// on it, which is then removed in turn. tax2tree differs: it compares lineages by position, not
// rank, and leaves out the root's label, so a path that does not start at the domain is misaligned;
// it compares every node with the paths as they were before any removal, so a node can survive
// under a removed label; it never judges the root; and it has no ranks to find one held twice.
// `labels` has one entry per node of `tree`, each a label of names in `store` by ascending rank;
// throws std::invalid_argument when the two differ in size.
Correction CorrectLabels(std::vector<NodeLabel> labels, const TaxonomyStore &store, const TreeIndex &tree);

// A name of a label read from text, at a rank (a kLineageRanks index).
struct LabelPart {
	size_t rank;
	std::string name;

	bool operator==(const LabelPart &) const = default;
};

// The part of `label` at `rank`, or nullptr; the first, if the label gives the rank twice.
const LabelPart *PartAt(const std::vector<LabelPart> &label, size_t rank);
LabelPart *PartAt(std::vector<LabelPart> &label, size_t rank);

// A label read from text, as FormatLabel writes it or another tool did. Its components are
// separated by ';' and trimmed of whitespace (IsLineageSpace), and each is a rank letter
// (dpcofgst, or k for the domain), two underscores and a name. The ranks a label names are
// contiguous, as decoration fills every rank between a node's name and its named ancestor's; a
// component with an empty name ("s__") gives no name at its rank, below every named one. The parts
// come by ascending rank; an empty label has none. Throws std::invalid_argument, naming the label
// and the component, for an empty component, one not of that form, an unknown letter, a name that
// starts with whitespace ("f__ A") or with a rank prefix of its own ("c__c__A"), and a rank given
// twice; then, once every component is read, for a gap: an empty name above a named rank
// ("p__B; c__; o__D") or a rank left out between two named ones ("p__B; o__D"). Unlike
// ParseLineageString, which reads a whole lineage, the components may come in any order (tax2tree
// can put a shallower name after a deeper one), either k or d names the domain, and an empty name
// above a named rank is a gap, not a missing rank.
std::vector<LabelPart> ParseNodeLabel(std::string_view label);

// A label read from text, or made by the stages after promotion, as text: as FormatLabel writes a
// NodeLabel, its names in the order given, each after its rank's letter and two underscores,
// joined by "; ". An empty label gives "".
std::string FormatLabel(const std::vector<LabelPart> &label);

// The reason an error these functions throw gives: `message` ("ParseNodeLabel: label ...") without
// its leading "<who>: ", for a caller that words the error in its own name. A message without that
// prefix comes back whole.
std::string ErrorReason(std::string_view message, std::string_view who);

// A species name binomial correction rewrote on a node.
struct BinomialCorrection {
	uint32_t node;
	std::string from;
	std::string to;

	bool operator==(const BinomialCorrection &) const = default;
};

struct Binomials {
	// One label per node.
	std::vector<std::vector<LabelPart>> labels;
	// By ascending node.
	std::vector<BinomialCorrection> corrected;
};

// tax2tree's correct_species_binomial over corrected labels: a species named after another
// polyphyletic form of its genus takes the form its path holds. For a node whose label holds a
// species, the genus is the nearest on its path from the root, its own label included. With a
// genus G that has a suffix in kLetters, a species "<genus part> <rest>" (split at the first space)
// whose genus part differs from G but has G's PolyphyleticBase in kLetters becomes "<G> <rest>":
// "Bacillus_B subtilis" or "Bacillus subtilis" under "Bacillus_A" becomes "Bacillus_A
// subtilis". Anything else is left as it is: no genus on the path, a genus with no such suffix
// ("Bacillus", "Bacillus_1"), another base, or a species with no space. The root is included.
// tax2tree reads the genus on the ancestors only, so a species beside its genus on one label is
// never rewritten; matches bases by substring and by the first underscore, so "Baci_A" rewrites
// "Bacillus subtilis"; raises on a species with no space; and skips the root.
// `labels` has one entry per node of `tree`, each with at most one part per rank, by ascending
// rank; a tip's label is ignored. Throws std::invalid_argument when the two differ in size.
Binomials CorrectSpeciesBinomials(std::vector<std::vector<LabelPart>> labels, const TreeIndex &tree);

// A name uniquing numbered: `node`'s name at `rank` was `name` and is now `name` + "_" + `number`.
struct NameNumbering {
	uint32_t node;
	size_t rank;
	std::string name;
	uint32_t number;

	bool operator==(const NameNumbering &) const = default;
};

struct UniqueNames {
	// One label per node.
	std::vector<std::vector<LabelPart>> labels;
	// By ascending node, then rank.
	std::vector<NameNumbering> numbered;
};

// tax2tree's make_names_unique: a name a label holds at one rank on two or more internal nodes, the
// root included, is numbered on each, "_1", "_2", ... in preorder (children by ascending node, as
// TreeIndex visits them), skipping a number whose name the store (the taxonomy or the pins) holds
// at that rank or a label holds there before numbering, so no name it makes was already one. Ranks
// are numbered apart: "f__X" and "g__X" are two names. tax2tree appends the node's id from
// assign_ids instead, so its numbers depend on how the tree was numbered.
// `labels` has one entry per node of `tree`, each with at most one part per rank; a tip's label is
// ignored. Throws std::invalid_argument when the two differ in size.
UniqueNames MakeNamesUnique(std::vector<std::vector<LabelPart>> labels, const TaxonomyStore &store,
                            const TreeIndex &tree);

// CorrectDecoration's optional stages. Recovery is off by default, as in tax2tree's command line:
// with a GTDB taxonomy it renames a clade of g__Bacillus to g__Bacillus_A, another genus. Binomial
// correction is on, though tax2tree's --correct-binomials is off by default, and uniquing is on, as
// tax2tree's is without --no-suffix.
struct CorrectionOptions {
	bool recover_polyphyletic = false;
	bool correct_binomials = true;
	bool unique_names = true;
};

// Each node's label after correction, as text, and each stage's record; a stage that did not run
// leaves its record empty.
struct CorrectedDecoration {
	// One label per node.
	std::vector<std::vector<LabelPart>> labels;
	std::vector<NameRecovery> recovered;
	std::vector<LabelRemoval> removals;
	std::vector<BinomialCorrection> binomials;
	std::vector<NameNumbering> numbered;
};

// The stages after promotion, in order: RecoverPolyphyleticNames (with recover_polyphyletic) and
// CorrectLabels on the labels Decorate gave, then, on the labels as text, CorrectSpeciesBinomials
// (with correct_binomials) and MakeNamesUnique (with unique_names). tax2tree numbers names before
// it corrects binomials, so a number can land inside a binomial ("s__Bacillus_A_12 subtilis"), and
// a species a rewrite makes equal to another node's is left unnumbered. `lengths` and `node_ids`
// are passed to RecoverPolyphyleticNames, and read only when it runs. `labels` has one entry per
// node of `tree`, each a label of names in `store` by ascending rank; a stage throws
// std::invalid_argument when the two differ in size, whatever the options.
CorrectedDecoration CorrectDecoration(std::vector<NodeLabel> labels, const TaxonomyStore &store, const TreeIndex &tree,
                                      const CorrectionOptions &options,
                                      const std::vector<std::optional<double>> &lengths = {},
                                      const std::vector<int64_t> *node_ids = nullptr);

// A rank that a node's label holds and a label above it on its path already holds; the tips
// below get the ancestor's name at that rank.
struct RankRepeat {
	uint32_t node;
	size_t rank;
	// The shallowest node above `node` whose label holds `rank`.
	uint32_t ancestor;

	bool operator==(const RankRepeat &) const = default;
};

// Each tip's lineage from the labels on its path (tax2tree's pull_consensus_strings), given as
// the nodes whose labels supply each rank, so names are not copied once per tip.
struct EmittedLineages {
	static constexpr uint32_t kNone = UINT32_MAX;
	// The tips, by ascending node.
	std::vector<uint32_t> tips;
	// Per tip, per rank: the shallowest node on the path from the root to the tip whose label
	// holds the rank, since tax2tree, writing from the tip up, lets the shallower name win; kNone
	// where no label on the path holds it.
	std::vector<std::array<uint32_t, kLineageRanks.size()>> holders;
	// By ascending node, then rank.
	std::vector<RankRepeat> repeats;
};

// `labels` has one entry per node of `tree`, each with at most one part per rank, as
// ParseNodeLabel gives them. A tip's label is ignored, its name being its id. Throws
// std::invalid_argument when `labels` and `tree` differ in size, or when an internal node's label
// holds a rank twice or a rank past the last.
EmittedLineages EmitLineages(const TreeIndex &tree, const std::vector<std::vector<LabelPart>> &labels);

// Whether a pinned tip's emitted lineage holds its pin.
enum class PinCheckOutcome {
	// Every rank from the domain to the pin's deepest holds the pin's name itself, once any number
	// uniquing added is taken off.
	kHeld,
	// Every such rank holds the pin's name, and at least one as a polyphyletic form of it
	// (HoldsPinnedName); `rank` is the first.
	kHeldAsForm,
	// At `rank`, the first that fails, the emitted name does not hold the pin's, or there is none.
	kNotHeld,
	// No tip carries the pin.
	kNoTip,
	// Cleaning left the pin no lineage, so it holds a tip to nothing.
	kEmpty,
};

// Why a pin is not held, from the records of the stages that touched the tip's path.
enum class PinLoss {
	// InjectPins neither injected it nor found it held; its PinInjection says why.
	kNotInjected,
	// Correction removed a label on the path: `record` indexes CorrectedDecoration::removals.
	kLabelRemoved,
	// Recovery renamed the name at `rank` of the label the lineage takes it from: `record` indexes
	// CorrectedDecoration::recovered.
	kNameRecovered,
	// No record explains it: the output names another name at `rank`, or none.
	kDiffers,
};

struct PinCheck {
	static constexpr uint32_t kNone = UINT32_MAX;
	PinCheckOutcome outcome;
	// kHeldAsForm and kNotHeld: the rank the outcome names, and the node whose label gives the tip
	// its emitted name there (kNone for none). 0 and kNone otherwise.
	size_t rank;
	uint32_t node;
	// kNotHeld only.
	PinLoss loss;
	size_t record;
	// kHeldAsForm: the ranks whose name holds the pin's as a form rather than as written, `rank`
	// the first. Empty otherwise.
	std::bitset<kLineageRanks.size()> forms = {};

	bool operator==(const PinCheck &) const = default;
};

// The final check: each pinned tip's emitted lineage against its pin, from the domain to the pin's
// deepest rank, the ranks below being free. An emitted name holds the pinned one by
// HoldsPinnedName, once the number MakeNamesUnique gave it, if any, is taken off
// (CorrectedDecoration::numbered lists them), so "p__Firmicutes_2" holds a pin of p__Firmicutes. A
// pin not held is explained, at its first failing rank, by the first that applies: InjectPins
// neither injected it nor found it held; recovery renamed the name there of the label the lineage
// takes it from; correction removed a label on the path holding that rank or a shallower one (the
// shallowest such); or nothing did. One check per pin of the store, by pin. `injections` is
// InjectPins' record and `corrected` CorrectDecoration's result from its labels, and `emitted` is
// EmitLineages over corrected.labels and `tree`. Throws std::invalid_argument when `injections` is
// not one per pin of the store, when corrected.labels differ in size from `tree`, when a pinned tip
// has no emitted lineage, or when the lineage takes a rank from a node past `tree` or from a label
// that does not hold it.
std::vector<PinCheck> CheckPins(const std::vector<PinInjection> &injections, const CorrectedDecoration &corrected,
                                const EmittedLineages &emitted, const TaxonomyStore &store, const TreeIndex &tree);

// tax2tree's promote_to_multifurcation (t2t/nlevel.py:1332-1385 at b737947), for a tree with placements resolved
// into it: an internal node's label moves to its parent when the parent has no label and two
// children, and the other child holds only fragments, so the fragments placed on the edge above a
// labeled node take its name. Nodes are visited in postorder, children by ascending index, so a
// label that moved can move again when its new node is visited (up a chain of placements on one
// edge), and a label moved into a parent blocks the other child's. The root's label stays.
//
// `labels` holds each node's label as text, nullopt or "" for none; a tip's is ignored, its name
// being its id. A label moves as it is, and leaves nullopt behind. `is_fragment` marks the tips that
// are fragments; an internal node holds only fragments when every tip below it is one. `node_ids`
// (optional, as TreeIndex::Build's) names nodes in errors. Every internal node's non-empty label is
// read with ParseNodeLabel before any moves, so a label tax2tree would skip for not starting with a
// rank letter is an error here. Throws std::invalid_argument when `labels`, `is_fragment` or
// `node_ids` differ in size from `tree`, or "the label of node <id> cannot be read: <why>" when
// ParseNodeLabel rejects a label.
void PromoteToMultifurcation(const TreeIndex &tree, std::vector<std::optional<std::string>> &labels,
                             const std::vector<bool> &is_fragment, const std::vector<int64_t> *node_ids = nullptr);

} // namespace miint
