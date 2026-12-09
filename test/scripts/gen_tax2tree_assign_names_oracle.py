#!/usr/bin/env python
"""Generate the tax2tree parity fixtures for AssignNames, Decorate and CorrectDecoration
(src/TaxonomyDecorator.cpp).

AssignNames ports how tax2tree gives a tree's internal nodes names: its pick_names and
name_node_score_fold (tax2tree, BSD-3-Clause; Copyright (c) 2011, The tax2tree project;
https://github.com/biocore/tax2tree). This script runs tax2tree's own stages, unchanged and in
the order its `t2t decorate` command runs them, on small random trees and taxonomies, and writes
the names each internal node keeps as the expected result:

  determine_rank_order, load_consensus_map, load_tree, collect_names_at_ranks_counts,
  decorate_ntips, decorate_name_relative_freqs, set_ranksafe, pick_names,
  name_node_score_fold

tax2tree is never a build- or test-time dependency: the outputs are committed, and
test/cpp/test_TaxonomyDecoratorParity.cpp reads them. That test's header lists where AssignNames
differs from tax2tree and how these draws keep clear of each difference. One of them, equal F1
from different counts, which tax2tree orders by floating-point rounding, is handled here: a draw
where some name's candidates include such a pair is rejected and drawn again.

Each case is drawn from an RNG seeded from (SEED, the case's name, the attempt), so adding a case
never changes another. Nodes are numbered at random, except that each node's children ascend
left to right, the order AssignNames reads siblings in; so neither node index nor its reverse
is postorder.

The script stops with an error, before writing anything, when the tax2tree checkout has tracked
changes, when tax2tree's floating-point scores order two of a name's candidates differently
from their exact F1, and when the fixture lacks any of: a name decided by fewer tips; one
decided by postorder; and among those, one whose node has a smaller index than another tied
node's, and one whose node has a larger index. Without the last two, a tie-break that compared
indices, in one direction or the other, would match.

It then generates a second fixture, for decoration after the fold (Decorate, FormatLabel and
EmitLineages; test/cpp/test_TaxonomyDecoratorParity.cpp again), by running tax2tree's next
stages on each case, unchanged and in `t2t decorate` order, without correction, which Decorate
does not do:

  set_preliminary_name_and_rank, make_consensus_tree, backfill_names_gap,
  commonname_promotion, pull_consensus_strings

A case is left out of it when it hits a difference from miint that the parity test's header
lists: a root named below the domain, a node with no named ancestor, an inverted-rank node, a
label out of rank order, or a merge by substring. The cases left out are listed with the
differences they hit; more cases, drawn under their own names (dec00, ...), bring the random
ones to N_DECORATE. A hand-built golden case, Greengenes-shaped with GTDB-style names and genome
ids, comes on top, and must hit no difference and include a gap fill, a promotion and a merge of
a name with its polyphyletic variant.

Outputs, under data/tax2tree/assign_names/, each table gzip-compressed with no timestamp or
file name in its header, so the same tables give the same bytes:
  cases.tsv.gz          case, min_count
  trees.tsv.gz          case, node_index, parent_index (empty for the root), name (tips only);
                        each case's nodes in index order
  taxonomy.tsv.gz       case, feature_id, then the eight rank columns (empty for NULL)
  expected.tsv.gz       case, node_index, rank, name: every name an internal node keeps after
                        the fold, by node, then rank
  provenance.txt        the tax2tree commit, the scikit-bio, numpy and Python versions, the
                        seed, the redraws, how many names each tie-break decided and by which
                        index, the command

Outputs, under data/tax2tree/decorate/, in the same form:
  cases.tsv.gz              case, min_count
  trees.tsv.gz              case, node_index, parent_index (empty for the root), name (tips only)
  taxonomy.tsv.gz           case, feature_id, then the eight rank columns (empty for NULL)
  expected_labels.tsv.gz    case, node_index, label: each internal node's label after promotion,
                            as tax2tree writes it ("f__X; g__Y"), by node
  expected_lineages.tsv.gz  case, feature_id, then the eight rank columns: each tip's lineage
                            from pull_consensus_strings, bare names, empty for tax2tree's "x__";
                            every tip, by node
  provenance.txt            the versions, the cases left out and why, the extra draws rejected,
                            what the cases exercise, the command

A third fixture, for the stages after promotion (CorrectDecoration;
test/cpp/test_TaxonomyDecoratorParity.cpp again), runs tax2tree's next stages on random cases and
a hand-built one, unchanged and in `t2t decorate` order, with recovery on:

  recover_from_polyphyletic_sibling, correct_decorated, make_names_unique,
  correct_species_binomial, pull_consensus_strings

Its random cases are drawn as above, with a length on every edge and the names renamed
(correct_lineage): no underscore, so that no name has a polyphyletic suffix by accident; families
and genera in threes, a base and its _A and _B forms, so that recovery and binomial correction act;
and each species a binomial of its genus. make_names_unique appends node ids, which miint does not
use, so the expected labels and lineages have its numbers taken off, and numbered.tsv.gz lists
the names it numbered. A draw is drawn again when it hits a difference the parity test's header
lists: equal F1 from different counts, as above, or one from 5 on; provenance.txt counts them. A
binomial disagreement no listed difference explains stops the script. The hand-built case must hit
none, and the fixture must recover, remove, rewrite and number at least once each.

Outputs, under data/tax2tree/correct/, in the same form:
  cases.tsv.gz              case, min_count
  trees.tsv.gz              case, node_index, parent_index, name (tips only), branch_length
                            (empty for the root)
  taxonomy.tsv.gz           case, feature_id, then the eight rank columns (empty for NULL)
  expected_labels.tsv.gz    case, node_index, label: each labeled internal node's final label,
                            numbers taken off, by node
  expected_lineages.tsv.gz  case, feature_id, then the eight rank columns: every tip's lineage,
                            numbers taken off, by node
  numbered.tsv.gz           case, node_index, rank, name: each name make_names_unique numbered,
                            as the final label holds it without its number, by node, then rank
  provenance.txt            the versions, what each stage did, the draws rejected by the
                            difference each hit, and the command

A fourth fixture, for decoration with pins (Decorate, which runs InjectPins, then
CorrectDecoration; test/cpp/test_TaxonomyDecoratorParity.cpp again), draws its random cases as the
third does, splices a name-holder above every tip as tax2tree's --add-nameholder does, and pins
about a third of the tips with a lineage to that lineage, extended to the species with new names
(extend_pin). It runs tax2tree's stages as `t2t decorate --secondary-taxonomy` does: the fold,
set_preliminary_name_and_rank, make_consensus_tree, backfill_names_gap, backfill_from_secondary,
commonname_promotion, then the third fixture's stages. A pin that hits a difference at injection
(screen_pin) is left out before tax2tree runs; a draw that hits another, or keeps no pin, is drawn
again; provenance.txt counts both. The script stops when tax2tree injects other names than
InjectPins would. The hand-built case pins a species the taxonomy lacks, which promotion moves up,
and must leave no pin out.

Outputs, under data/tax2tree/pins/, the tables of data/tax2tree/correct/, with trees.tsv.gz holding
the name-holders, and:
  pins.tsv.gz               case, feature_id, then the eight rank columns: the pins kept
  provenance.txt            the versions, what each stage did, the pins left out and the draws
                            rejected by the difference each hit, and the command

Usage, from the repository root:
  conda run -n miint-beta-oracle python -I test/scripts/gen_tax2tree_assign_names_oracle.py \\
      --tax2tree PATH_TO_TAX2TREE_CHECKOUT
Running it again must leave `git diff data/tax2tree` empty.
"""
import argparse
import contextlib
import gzip
import hashlib
import io
import os
import platform
import random
import subprocess
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.normpath(os.path.join(HERE, "..", "..", "data", "tax2tree", "assign_names"))
DECORATE_OUTDIR = os.path.normpath(os.path.join(HERE, "..", "..", "data", "tax2tree", "decorate"))
CORRECT_OUTDIR = os.path.normpath(os.path.join(HERE, "..", "..", "data", "tax2tree", "correct"))
PINS_OUTDIR = os.path.normpath(os.path.join(HERE, "..", "..", "data", "tax2tree", "pins"))
SEED = 20261117
N_CASES = 20
# Random cases in the decoration fixture: the assign_names cases that keep clear of every difference, then
# more drawn under their own names. The hand-built golden case comes on top.
N_DECORATE = 20
# Random cases in the correction fixture; the hand-built case comes on top.
N_CORRECT = 20
# Random cases in the pins fixture; the hand-built case comes on top.
N_PINS = 20
MAX_ATTEMPTS = 1000
RANK_LETTERS = "dpcofgs"
COLUMNS = ["domain", "phylum", "class", "order", "family", "genus", "species", "strain"]


def case_rng(name, attempt):
    """An RNG for one draw of one case, independent of every other case."""
    digest = hashlib.sha256(f"{SEED}:{name}:{attempt}".encode()).digest()
    return random.Random(int.from_bytes(digest[:8], "little"))


def draw_shape(rng):
    """Children lists of a random rooted tree (shape node 0 the root) with 8 to 60 tips, and
    the tips that must carry no lineage.

    Each node's parent is an earlier node, often the one just before it, so unary chains
    appear, and otherwise any earlier node, so multifurcations do. Then some internal nodes get
    one more tip, which carries no lineage: such a node has its other children's informative
    tips and one tip more, so where it ties with one of them on F1, fewer tips decides. Each
    child list is then shuffled, so left-to-right order is not creation order.
    """
    while True:
        n = rng.randint(12, 90)
        children = [[] for _ in range(n)]
        for k in range(1, n):
            parent = k - 1 if rng.random() < 0.3 else rng.randrange(k)
            children[parent].append(k)
        rowless = set()
        for v in range(n):
            if children[v] and rng.random() < 0.15:
                rowless.add(len(children))
                children[v].append(len(children))
                children.append([])
        tips = sum(1 for ch in children if not ch)
        if 8 <= tips <= 60:
            break
    for ch in children:
        rng.shuffle(ch)
    return children, rowless


def draw_numbering(rng, children):
    """Each shape node's index: a random permutation, re-sorted within each set of siblings so
    that they ascend left to right."""
    index = list(range(len(children)))
    rng.shuffle(index)
    for ch in children:
        for child, idx in zip(ch, sorted(index[c] for c in ch)):
            index[child] = idx
    return index


def postorder(children):
    """Shape nodes in postorder, children visited left to right."""
    order = []
    stack = [(0, False)]
    while stack:
        v, expanded = stack.pop()
        if expanded:
            order.append(v)
            continue
        stack.append((v, True))
        for child in reversed(children[v]):
            stack.append((child, False))
    return order


def draw_hierarchy(rng):
    """parent_name[r][k]: the index at rank r - 1 of name k at rank r's parent."""
    parent_name = []
    for r in range(len(RANK_LETTERS)):
        count = 1 + rng.randint(0, r + 1)
        parent_name.append([0 if r == 0 else rng.randrange(len(parent_name[r - 1])) for _ in range(count)])
    return parent_name


def draw_lineage(rng, parent_name):
    """Seven names, domain first, with None below a random depth of at least two."""
    depth = rng.randint(2, len(RANK_LETTERS))
    names = [None] * len(RANK_LETTERS)
    k = rng.randrange(len(parent_name[depth - 1]))
    for r in range(depth - 1, -1, -1):
        names[r] = f"N{r}_{k}"
        k = parent_name[r][k]
    return names


def draw_case(rng):
    """A tree, as (index, parent index, is_tip) rows by index, the lineage each tip index
    carries, and the indices in postorder.

    Lineages follow clades: a few internal nodes, the root always among them, each get a
    lineage, and a tip takes its nearest such ancestor's with probability 0.8, or a random one.
    About one tip in eight carries none, as do the tips draw_shape added for that purpose.
    """
    children, rowless = draw_shape(rng)
    n = len(children)
    index = draw_numbering(rng, children)
    parent = [None] * n
    for v, ch in enumerate(children):
        for child in ch:
            parent[child] = v
    hierarchy = draw_hierarchy(rng)
    seeded = {0: draw_lineage(rng, hierarchy)}
    for v in range(1, n):
        if children[v] and rng.random() < 0.25:
            seeded[v] = draw_lineage(rng, hierarchy)
    lineage_of = {}
    for v in range(n):
        if children[v] or v in rowless or rng.random() < 0.12:
            continue
        a = v
        while a not in seeded:
            a = parent[a]
        lineage_of[index[v]] = seeded[a] if rng.random() < 0.8 else draw_lineage(rng, hierarchy)
    tree_rows = sorted((index[v], None if parent[v] is None else index[parent[v]], not children[v]) for v in range(n))
    return tree_rows, lineage_of, [index[v] for v in postorder(children)]


def tip_name(names, idx):
    """A tip's name: T<index>, or the one `names` gives it."""
    return f"T{idx}" if names is None else names[idx]


def build_skbio_tree(tree_rows, expected_postorder, names=None, lengths=None):
    """An skbio TreeNode with each node's index in attribute `idx`, tips named by tip_name, and
    each node's edge length from `lengths` (by index) when given.

    Internal nodes stay unnamed: load_tree would read a numeric internal name, such as an index,
    as a support value and drop it.
    """
    from skbio import TreeNode

    nodes = {}
    for idx, _, is_tip in tree_rows:
        node = TreeNode(
            name=tip_name(names, idx) if is_tip else None, length=None if lengths is None else lengths.get(idx)
        )
        node.idx = idx
        nodes[idx] = node
    # Siblings ascend left to right, so appending each node to its parent in index order keeps
    # them in that order.
    root = None
    for idx, parent, _ in tree_rows:
        if parent is None:
            root = nodes[idx]
        else:
            nodes[parent].append(nodes[idx])
    assert [n.idx for n in root.postorder(include_self=True)] == expected_postorder
    return root


def consensus_lines(lineage_of, names=None):
    lines = []
    for idx in sorted(lineage_of):
        fields = [f"{RANK_LETTERS[r]}__{name or ''}" for r, name in enumerate(lineage_of[idx])]
        lines.append(f"{tip_name(names, idx)}\t" + "; ".join(fields))
    return lines


def candidates(tree):
    """After pick_names: rank -> name -> the nodes that picked it."""
    by_rank = {}
    for node in tree.non_tips(include_self=True):
        for rank, name in enumerate(node.RankNames):
            if name is not None:
                by_rank.setdefault(rank, {}).setdefault(name, []).append(node)
    return by_rank


def score_names(nl, tree, counts):
    """After pick_names: each name's candidates with their exact F1 and the float score the fold
    sorts them by, computed from the same ValidRelFreq and ConsensusRelFreq values the fold
    reads.

    Returns (rational_tie, decided, postorder_ties): rational_tie is True when two of a name's
    candidates have equal F1 from different counts; decided counts the names whose best
    candidates tie on F1, by the rule that separates them ("fewer tips" or "postorder");
    postorder_ties lists (rank, name, the tied nodes' indices) for each name postorder decides.
    Raises when the float scores order two candidates differently from their exact F1.
    """
    decided = {"fewer tips": 0, "postorder": 0}
    postorder_ties = []
    for rank, names in candidates(tree).items():
        for name, nodes in names.items():
            total = counts[rank][name]
            scored = []
            for node in nodes:
                c = sum(1 for tip in node.tips() if tip.Consensus[rank] == name)
                exact = Fraction(2 * c, total + node.NumTips)
                floating = nl.fmeasure(node.ValidRelFreq[rank][name], node.ConsensusRelFreq[rank][name])
                scored.append((exact, floating, c, node.NumTips, len(list(node.tips())), node.idx))
            for i in range(len(scored)):
                for j in range(i + 1, len(scored)):
                    ei, fi, ci, mi, _, _ = scored[i]
                    ej, fj, cj, mj, _, _ = scored[j]
                    if ei == ej and (ci, mi) != (cj, mj):
                        return True, None, None
                    if (ei < ej) != (fi < fj) or (ei == ej) != (fi == fj):
                        raise RuntimeError(f"rank {rank}, {name}: float scores order candidates unlike exact F1")
            best = max(s[0] for s in scored)
            tied_tips = [s[4] for s in scored if s[0] == best]
            if len(tied_tips) > 1:
                fewest = min(tied_tips)
                if tied_tips.count(fewest) == 1:
                    decided["fewer tips"] += 1
                else:
                    decided["postorder"] += 1
                    postorder_ties.append((rank, name, [s[5] for s in scored if s[0] == best and s[4] == fewest]))
    return False, decided, postorder_ties


def run_tax2tree(nl, tree_rows, lineage_of, expected_postorder, min_count, names=None, lengths=None):
    """The names each internal node keeps, or None for a draw to reject; the tie-break counts,
    with the names postorder decided counted by whether a smaller or a larger index won (a
    winner between two tied nodes counts as both); and the tree and consensus map, for
    run_decorate to go on with."""
    lines = consensus_lines(lineage_of, names)
    nl.determine_rank_order(lines[0].split("\t")[1])
    tipname_map = nl.load_consensus_map(lines, False)
    tree = nl.load_tree(build_skbio_tree(tree_rows, expected_postorder, names, lengths), tipname_map)
    counts = nl.collect_names_at_ranks_counts(tree)
    nl.decorate_ntips(tree)
    nl.decorate_name_relative_freqs(tree, counts, min_count)
    nl.set_ranksafe(tree)
    nl.pick_names(tree)
    rational_tie, decided, postorder_ties = score_names(nl, tree, counts)
    if rational_tie:
        return None, None, None, None
    nl.name_node_score_fold(tree)
    kept = []
    holder = {}
    for node in tree.non_tips(include_self=True):
        for rank, name in enumerate(node.RankNames):
            if name is not None:
                kept.append((node.idx, rank, name.split("__", 1)[1]))
                holder[(rank, name)] = node.idx
    decided["postorder, won by a smaller index"] = 0
    decided["postorder, won by a larger index"] = 0
    for rank, name, tied in postorder_ties:
        winner = holder[(rank, name)]
        assert winner in tied, (rank, name, winner, tied)
        decided["postorder, won by a smaller index"] += winner < max(tied)
        decided["postorder, won by a larger index"] += winner > min(tied)
    return sorted(kept), decided, tree, tipname_map


def poly_base(name):
    """PolyphyleticBase: a bare name without a trailing underscore and capital letters, when what
    precedes them is not empty."""
    head, sep, tail = name.rpartition("_")
    if sep and head and tail and all("A" <= ch <= "Z" for ch in tail):
        return head
    return name


def run_decorate(nl, tree, tipname_map):
    """tax2tree's stages after the fold, unchanged and in `t2t decorate` order, skipping
    correction, which Decorate does not do: set_preliminary_name_and_rank, make_consensus_tree,
    backfill_names_gap, commonname_promotion, pull_consensus_strings.

    Returns each internal node's label by index, each tip's seven names by tip name (None where
    tax2tree writes an empty "x__"), the differences from miint the case hits (empty for a case
    the fixture can use), and counts of what the case exercises.
    """
    differences = run_backfill(nl, tree, tipname_map)
    return run_promote(nl, tree, differences)


def run_backfill(nl, tree, tipname_map):
    """The first of run_decorate's stages: set_preliminary_name_and_rank, make_consensus_tree,
    backfill_names_gap. Returns the differences from miint they hit, as a set, for run_promote."""
    differences = set()
    inverted_below_domain = False
    nl.set_preliminary_name_and_rank(tree)
    for node in tree.non_tips(include_self=True):
        if node.name is None:
            continue
        if node.is_root():
            if node.Rank > 0:
                differences.add("5. root named below the domain (miint fills it to the domain)")
            continue
        ancestor = nl.get_nearest_named_ancestor(node)
        if ancestor is None:
            if node.Rank > 0:
                differences.add("6. no named ancestor (miint fills to the domain)")
        elif node.Rank < ancestor.Rank:
            differences.add("7. inverted ranks (miint keeps the label and records the inversion)")
            # tax2tree never compares a domain's rank, so it reports only the others.
            inverted_below_domain = inverted_below_domain or node.Rank > 0
    _, lookup = nl.make_consensus_tree(tipname_map.values())
    printed = io.StringIO()
    with contextlib.redirect_stdout(printed):  # it prints each inverted node below the domain
        nl.backfill_names_gap(tree, lookup)
    if bool(printed.getvalue()) != inverted_below_domain:
        raise RuntimeError("tax2tree's report of inverted nodes disagrees with the generator's")
    return differences


def run_promote(nl, tree, differences):
    """The rest of run_decorate's stages, after run_backfill and, in the pins fixture, the secondary
    backfill: commonname_promotion, pull_consensus_strings. Returns what run_decorate returns, the
    differences added to those given."""
    backfilled = {node.idx: len(node.BackFillNames) for node in tree.non_tips(include_self=True)}

    merges = 0
    original = nl.polyphyletic_unique

    def checked(names):
        nonlocal merges
        result = original(names)
        distinct = sorted(set(names))
        if len(distinct) == 2:
            a, b = distinct
            base_exact = a[:3] == b[:3] and (poly_base(b[3:]) == a[3:] or poly_base(a[3:]) == b[3:])
            if len(result) == 1 and not base_exact:
                differences.add("9. merged by substring (miint merges only a name and its own variant)")
            elif len(result) == 1:
                merges += 1
            elif base_exact:
                raise RuntimeError(f"tax2tree kept {a} and {b} apart, which miint merges")
        return result

    nl.polyphyletic_unique = checked
    try:
        nl.commonname_promotion(tree)
    finally:
        nl.polyphyletic_unique = original

    labels = {}
    promotions = 0
    for node in tree.non_tips(include_self=True):
        promotions += len(node.BackFillNames) > backfilled[node.idx]
        if node.name:
            ranks = [RANK_LETTERS.index(part.strip()[0]) for part in node.name.split(";")]
            if any(later <= earlier for earlier, later in zip(ranks, ranks[1:])):
                differences.add("8. label out of rank order (miint never promotes a name that shallow)")
            labels[node.idx] = node.name
    lineages = {}
    for line in nl.pull_consensus_strings(tree):
        tip, consensus = line.split("\t")
        lineages[tip] = [part.split("__", 1)[1] or None for part in consensus.split("; ")]
    stats = {
        "gap fills": sum(1 for count in backfilled.values() if count > 1),
        "promotions": promotions,
        "polyphyletic merges": merges,
    }
    return labels, lineages, sorted(differences), stats


def correct_name(side, rank, name):
    """A drawn name N<rank>_<k> as the correction fixture writes it, <side><rank>x<k>: a side letter
    so that the two halves of a tree (draw_correct_case) have their own names, and no underscore,
    since correction reads "_<digits>" as a polyphyletic suffix and every N<rank>_<k> would be one
    name. At the family and the genus, names come in threes, a base and its _A and _B forms: k = 3j,
    3j + 1 and 3j + 2 are <side><rank>x<3j>, <side><rank>x<3j>_A and <side><rank>x<3j>_B.
    """
    r, k = (int(x) for x in name[1:].split("_"))
    if r in (4, 5):
        return f"{side}{r}x{3 * (k // 3)}" + ("", "_A", "_B")[k % 3]
    return f"{side}{r}x{k}"


def correct_lineage(side, lineage):
    """A drawn lineage with correct_name's names, one domain for the side, so that each half of a
    tree has a named root and every node below one a named ancestor (difference 6), and its species,
    k, named as a binomial of its genus, "<genus> s<k>": tax2tree's binomial correction raises on a
    species with no space."""
    names = [None if name is None else correct_name(side, r, name) for r, name in enumerate(lineage)]
    names[0] = f"{side}0x0"
    if names[6] is not None:
        names[6] = f"{names[5]} s{lineage[6].split('_')[1]}"
    return names


def draw_correct_case(rng):
    """A case for the correction fixture: two cases drawn as draw_case does, side by side under a new
    root, the left's names renamed with side L and the right's with side R, so each half has its own
    domain and the root, holding two, is unlabeled (a labeled root is difference 10). Returned as
    draw_case returns one: the left's indices, then the right's, then the root's."""
    left_rows, left_lineages, left_post = draw_case(rng)
    right_rows, right_lineages, right_post = draw_case(rng)
    shift = len(left_rows)
    root = shift + len(right_rows)
    rows = [(idx, root if parent is None else parent, is_tip) for idx, parent, is_tip in left_rows]
    rows += [(idx + shift, root if parent is None else parent + shift, is_tip) for idx, parent, is_tip in right_rows]
    rows.append((root, None, False))
    lineage_of = {idx: correct_lineage("L", lineage) for idx, lineage in left_lineages.items()}
    lineage_of.update({idx + shift: correct_lineage("R", lineage) for idx, lineage in right_lineages.items()})
    return rows, lineage_of, left_post + [idx + shift for idx in right_post] + [root]


def draw_lengths(rng, tree_rows):
    """A length on every edge, k / 1000 for k in 1..1000: Python and C++ read its shortest decimal
    form back as the same double."""
    return {idx: rng.randint(1, 1000) / 1000 for idx, parent, _ in tree_rows if parent is not None}


def general_base(name):
    """PolyphyleticBase in kLettersAndDigits: a bare name without a trailing underscore and capital
    letters or digits, when what precedes them is not empty."""
    head, sep, tail = name.rpartition("_")
    if sep and head and tail and all("A" <= ch <= "Z" or "0" <= ch <= "9" for ch in tail):
        return head
    return name


def parsed_alike(nl, rank, name):
    """Whether tax2tree's suffix patterns read a bare name at `rank` as miint's parser does: the
    letters suffix promotion, recovery and binomial correction look for, and the base and, for a
    species, the epithet correction compares (difference 13)."""
    prefixed = f"{RANK_LETTERS[rank]}__{name}"
    letters = nl.POLY_RE.match(prefixed)
    base = letters.group(1)[3:] if letters else name
    # In a species, tax2tree's letters pattern can find the genus part's suffix ("s__Foo_A bar" has the
    # base "s__Foo"), where miint reads none. Recovery would then take the species as a form of a
    # species named the base, which has no space; every species here has one, so none is.
    if base != poly_base(name) and not (rank == 6 and " " not in base):
        return False
    general = nl.GENERAL_POLY_RE.match(prefixed)
    if general is None:
        return False
    if rank != 6:
        return general.group(1)[3:] == general_base(name)
    genus_part, _, epithet = name.partition(" ")
    species = nl.SPECIES_POLY_RE.match(prefixed)
    return (
        species is not None
        and " " not in epithet
        and general.group(1)[3:] == general_base(genus_part)
        and species.group(2) == general_base(epithet)
    )


def removals_in_preorder(nl, tree, contree):
    """The nodes correct_decorated would empty if it compared each with its path as the removals
    before it, in preorder, left it, as miint does (difference 11); the comparison otherwise
    tax2tree's own."""
    from skbio.tree import MissingNodeError

    nl.lineage_cache(contree)
    removed = set()
    path = {}
    for node in tree.preorder(include_self=True):
        above = [] if node.is_root() else path[id(node.parent)]
        cache = list(above)
        if not node.is_root() and node.name is not None and node.name[1:3] == "__":
            cache.extend(node.name.split("; "))
            try:
                expected = contree.find(cache[-1]).lineage_cache
            except MissingNodeError:
                expected = None
            if (
                expected is not None
                and cache != expected
                and any(not nl.equal_ignoring_polyphyletic(o, e) for o, e in zip(cache, expected))
            ):
                removed.add(node.idx)
                cache = list(above)
        path[id(node)] = cache
    return removed


def miint_binomial(genus, species):
    """CorrectSpeciesBinomials's rewrite of a bare species under a bare genus, or the species."""
    genus_part, space, epithet = species.partition(" ")
    if genus is None or not space or poly_base(genus) == genus or genus_part == genus:
        return species
    return f"{genus} {epithet}" if poly_base(genus_part) == poly_base(genus) else species


def run_correct(nl, tree, tipname_map, pin_map=None):
    """tax2tree's stages after promotion, unchanged and in `t2t decorate` order, recovery on:
    recover_from_polyphyletic_sibling, correct_decorated, make_names_unique,
    correct_species_binomial, pull_consensus_strings. `pin_map`, the pins' consensus map in the pins
    fixture, adds their names to those the suffix patterns must read alike (difference 13), and
    its hierarchy to the one a label is judged against (difference 21).

    Returns each internal node's final label by index and each tip's names by tip name, both with
    make_names_unique's numbers taken off; the (index, rank, name) it numbered, the name as the
    final label holds it without its number; the differences from miint the case hits (empty for a
    case the fixture can use); and counts of what each stage did."""
    stats = {"recoveries": 0, "removals": 0, "binomial rewrites": 0, "numbered names": 0}
    if tree.name:
        return (None, None, None, ["10. a labeled root (miint compares rank by rank and corrects the root)"], stats)
    differences = set()
    all_lineages = [*tipname_map.values(), *(pin_map or {}).values()]
    names = {(r, part[3:]) for lineage in all_lineages for r, part in enumerate(lineage) if part and part[3:]}
    if not all(parsed_alike(nl, r, name) for r, name in names):
        differences.add("13. a name the suffix patterns read otherwise (miint parses one suffix, at the end)")
    nodes = {node.idx: node for node in tree.non_tips(include_self=True)}

    def labels():
        return {idx: node.name.split("; ") for idx, node in nodes.items() if node.name}

    promoted = labels()
    nl.recover_from_polyphyletic_sibling(tree)
    recovered = labels()
    stats["recoveries"] = sum(a != b for idx in promoted for a, b in zip(promoted[idx], recovered[idx]))

    contree, _ = nl.make_consensus_tree(tipname_map.values())
    in_preorder = removals_in_preorder(nl, tree, contree)
    if pin_map:
        # tax2tree skips a label whose deepest name its taxonomy lacks; miint judges it against the
        # hierarchy the taxonomy and the pins form.
        combined, _ = nl.make_consensus_tree(all_lineages)
        if removals_in_preorder(nl, tree, combined) != in_preorder:
            differences.add(
                "21. a label whose deepest name only a pin gives (miint judges it against the taxonomy and the pins)"
            )
    nl.correct_decorated(tree, contree)
    corrected = labels()
    removed = set(recovered) - set(corrected)
    stats["removals"] = len(removed)
    if removed != in_preorder:
        differences.add(
            "11. a node compared with its path before the removals above it (miint compares with the path as corrected)"
        )

    nl.make_names_unique(tree)
    numbered = labels()
    suffixes = {}
    for idx, label in corrected.items():
        for old, new in zip(label, numbered[idx]):
            if old != new:
                suffix = f"_{nodes[idx].id}"
                if new != old + suffix:
                    raise RuntimeError(f"make_names_unique wrote {new} for {old}")
                suffixes[(idx, RANK_LETTERS.index(old[0]))] = suffix
    stats["numbered names"] = len(suffixes)

    nl.correct_species_binomial(tree)
    final = labels()

    def bare(idx, part):
        """A label part without its number and its rank prefix."""
        suffix = suffixes.get((idx, RANK_LETTERS.index(part[0])), "")
        if not part.endswith(suffix):
            raise RuntimeError(f"{part} lost its number {suffix}")
        return part[3 : len(part) - len(suffix)]

    def shared(label_map, numbered):
        """The (index, rank) of each name, numbers off when `numbered`, that two or more internal
        nodes hold."""
        holders = {}
        for idx, label in label_map.items():
            for part in label:
                name = bare(idx, part) if numbered else part[3:]
                holders.setdefault((part[0], name), []).append((idx, RANK_LETTERS.index(part[0])))
        return {holder for held in holders.values() if len(held) > 1 for holder in held}

    if shared(corrected, False) != set(suffixes):
        raise RuntimeError("make_names_unique numbered names other than those two or more nodes hold")
    if shared(final, True) != set(suffixes):
        differences.add(
            "16. binomial correction changes which names are shared (miint corrects binomials before uniquing)"
        )
    # The genus each internal node reads, its own included, as miint's binomial correction does,
    # from the corrected labels it reads.
    genus_of = {}
    for node in tree.preorder(include_self=True):
        if node.is_tip():
            continue
        own = [part[3:] for part in corrected.get(node.idx, []) if part.startswith("g__")]
        genus_of[node.idx] = own[0] if own else (None if node.is_root() else genus_of[node.parent.idx])
    for idx, label in corrected.items():
        species = [part[3:] for part in label if part.startswith("s__")]
        if not species:
            continue
        theirs = next(bare(idx, part) for part in final[idx] if part.startswith("s__"))
        stats["binomial rewrites"] += theirs != species[0]
        if miint_binomial(genus_of[idx], species[0]) == theirs:
            continue
        if any(part.startswith("g__") for part in label):
            differences.add("17. a species beside its genus on one label (miint corrects its binomial)")
        elif any(
            (other, 5) in suffixes and genus == theirs.partition(" ")[0]
            for other, olabel in numbered.items()
            for genus in [p[3:] for p in olabel if p.startswith("g__")]
        ):
            differences.add("16. a number inside a binomial (miint corrects binomials before uniquing)")
        elif (
            genus_of[idx] is not None
            and nl.normalize_species_binomial("g__" + genus_of[idx], "s__" + species[0]) == "s__" + theirs
        ):
            # tax2tree's own rule, given the genus miint reads, gives tax2tree's result: the rules differ.
            differences.add("18. a binomial rewrite miint does not make, or the reverse (exact bases)")
        else:
            sys.exit(
                f"node {idx}: {species[0]!r} under the genus {genus_of[idx]!r} is {theirs!r} to tax2tree and "
                f"{miint_binomial(genus_of[idx], species[0])!r} to miint, which no listed difference explains"
            )

    final_labels = {idx: "; ".join(part[:3] + bare(idx, part) for part in label) for idx, label in final.items()}
    unnumbered = {}
    for idx, label in final.items():
        for part in label:
            unnumbered[part] = part[:3] + bare(idx, part)
    lineages = {}
    for line in nl.pull_consensus_strings(tree):
        tip, consensus = line.split("\t")
        lineages[tip] = [unnumbered.get(part, part).split("__", 1)[1] or None for part in consensus.split("; ")]
    numbered_names = sorted(
        (idx, rank, bare(idx, next(p for p in final[idx] if RANK_LETTERS.index(p[0]) == rank)))
        for idx, rank in suffixes
    )
    return final_labels, lineages, numbered_names, sorted(differences), stats


# The hand-built correction case: GTDB-shaped, two domains, so the root is unlabeled. Bacillales'
# node holds Bacillaceae's clade (B. subtilis, B. velezensis), 0.09 from Bacillaceae_G's and 0.35
# from Bacillaceae_H's, so recovery gives it the nearer form, Bacillaceae_G, which uniquing then
# numbers on both nodes; Bacillaceae_H's Bacillus_A clade holds a B. cereus clade, which binomial
# correction names Bacillus_A cereus; and a Lactobacillus clade, of the order Lactobacillales, sits
# under Bacillales, so correction removes its label. Streptococcus keeps Lactobacillales from being
# eligible at Bacillales' node. One genome carries no taxonomy.
CORRECT_BACILLALES = ["Bacteria", "Bacillota", "Bacilli", "Bacillales"]
CORRECT_LINEAGES = {
    "subtilis": [*CORRECT_BACILLALES, "Bacillaceae", "Bacillus", "Bacillus subtilis"],
    "velezensis": [*CORRECT_BACILLALES, "Bacillaceae", "Bacillus", "Bacillus velezensis"],
    "cereus": [*CORRECT_BACILLALES, "Bacillaceae", "Bacillus", "Bacillus cereus"],
    "simplex": [*CORRECT_BACILLALES, "Bacillaceae_G", "Peribacillus", "Peribacillus simplex"],
    "frigoritolerans": [*CORRECT_BACILLALES, "Bacillaceae_G", "Peribacillus", "Peribacillus frigoritolerans"],
    "anthracis": [*CORRECT_BACILLALES, "Bacillaceae_H", "Bacillus_A", "Bacillus_A anthracis"],
    "megaterium": [*CORRECT_BACILLALES, "Bacillaceae_H", "Priestia", "Priestia megaterium"],
    "acidophilus": [
        *CORRECT_BACILLALES[:3],
        "Lactobacillales",
        "Lactobacillaceae",
        "Lactobacillus",
        "Lactobacillus acidophilus",
    ],
    "pyogenes": [
        *CORRECT_BACILLALES[:3],
        "Lactobacillales",
        "Streptococcaceae",
        "Streptococcus",
        "Streptococcus pyogenes",
    ],
    "aeruginosa": [
        "Bacteria",
        "Pseudomonadota",
        "Gammaproteobacteria",
        "Pseudomonadales",
        "Pseudomonadaceae",
        "Pseudomonas",
        "Pseudomonas aeruginosa",
    ],
    "coli": [
        "Bacteria",
        "Pseudomonadota",
        "Gammaproteobacteria",
        "Enterobacterales",
        "Enterobacteriaceae",
        "Escherichia",
        "Escherichia coli",
    ],
    "smithii": [
        "Archaea",
        "Methanobacteriota",
        "Methanobacteria",
        "Methanobacteriales",
        "Methanobacteriaceae",
        "Methanobrevibacter",
        "Methanobrevibacter smithii",
    ],
    "maritimus": [
        "Archaea",
        "Thermoproteota",
        "Nitrososphaeria",
        "Nitrososphaerales",
        "Nitrosopumilaceae",
        "Nitrosopumilus",
        "Nitrosopumilus maritimus",
    ],
}


def correct_tips(key, first, count):
    """`count` tips of lineage `key`, each 0.01 from its parent, with synthetic genome ids."""
    return [(0.01, f"G9{first + i:08d}", key) for i in range(count)]


# Each node is (length, children) or, for a tip, (length, genome id, lineage key or None).
CORRECT_TREE = (
    None,
    [
        (  # Bacteria
            0.1,
            [
                (  # Bacillota
                    0.1,
                    [
                        (  # Bacillales
                            0.1,
                            [
                                (  # Bacillaceae: B. subtilis, B. velezensis
                                    0.05,
                                    [(0.02, correct_tips("subtilis", 1, 2)), (0.03, correct_tips("velezensis", 3, 2))],
                                ),
                                (  # Bacillaceae_G: Peribacillus
                                    0.04,
                                    [
                                        (0.02, correct_tips("simplex", 5, 2)),
                                        (0.02, correct_tips("frigoritolerans", 7, 2)),
                                    ],
                                ),
                                (  # Bacillaceae_H: Bacillus_A, with a B. cereus clade inside, and Priestia
                                    0.3,
                                    [
                                        (
                                            0.05,
                                            [
                                                (0.02, correct_tips("anthracis", 9, 3)),
                                                (0.02, correct_tips("cereus", 12, 2)),
                                            ],
                                        ),
                                        (0.05, correct_tips("megaterium", 14, 2)),
                                    ],
                                ),
                                (0.2, correct_tips("acidophilus", 16, 2)),  # misplaced Lactobacillus
                            ],
                        ),
                        (0.1, correct_tips("pyogenes", 18, 3)),  # Lactobacillales
                    ],
                ),
                (  # Pseudomonadota
                    0.1,
                    [(0.05, correct_tips("aeruginosa", 21, 2)), (0.05, correct_tips("coli", 23, 2))],
                ),
            ],
        ),
        (0.1, [(0.05, correct_tips("smithii", 25, 2)), (0.05, correct_tips("maritimus", 27, 2))]),  # Archaea
        (0.1, "G900000029", None),
    ],
)


def correct_case(tree=CORRECT_TREE, lineages=CORRECT_LINEAGES):
    """The hand-built correction case as draw_case gives a random one, numbered in preorder, plus its
    tip names and lengths; or another hand-built tree in its form."""
    tree_rows, lineage_of, names, lengths, post = [], {}, {}, {}, []

    def visit(node, parent):
        idx = len(tree_rows)
        is_tip = len(node) == 3
        tree_rows.append((idx, parent, is_tip))
        if node[0] is not None:
            lengths[idx] = node[0]
        if is_tip:
            _, genome, key = node
            names[idx] = genome
            if key is not None:
                lineage_of[idx] = lineages[key]
        else:
            for child in node[1]:
                visit(child, idx)
        post.append(idx)

    visit(tree, None)
    return tree_rows, lineage_of, names, lengths, post


def postorder_of(tree_rows):
    """The indices of a tree given as (index, parent index, is_tip) rows in postorder, each node's
    children by ascending index, as build_skbio_tree appends them."""
    children = {}
    root = None
    for idx, parent, _ in sorted(tree_rows):
        if parent is None:
            root = idx
        else:
            children.setdefault(parent, []).append(idx)
    order = []
    stack = [(root, False)]
    while stack:
        v, expanded = stack.pop()
        if expanded:
            order.append(v)
            continue
        stack.append((v, True))
        for child in reversed(children.get(v, [])):
            stack.append((child, False))
    return order


def splice_holders(tree_rows, lineage_of, names, lengths):
    """The tree with a name-holder above every tip, as tax2tree's --add-nameholder makes one: a node
    whose edge has length 0, the tip below it keeping its name and edge. The holder takes the tip's
    index, so siblings keep their order, and the tip a new one after every node. Returns the tree
    rows, lineages, tip names (each tip's name as before) and lengths, by the new indices, and the
    postorder."""
    moved = {}
    for idx, _, is_tip in sorted(tree_rows):
        if is_tip:
            moved[idx] = len(tree_rows) + len(moved)
    rows = [(idx, parent, False) for idx, parent, _ in tree_rows]
    new_lengths = {idx: 0.0 if idx in moved else length for idx, length in lengths.items()}
    new_names = {}
    for old, new in moved.items():
        rows.append((new, old, True))
        new_lengths[new] = lengths[old]
        new_names[new] = tip_name(names, old)
    new_lineages = {moved[idx]: lineage for idx, lineage in lineage_of.items()}
    rows.sort()
    return rows, new_lineages, new_names, new_lengths, postorder_of(rows)


# The share of the tips with a lineage that a random case pins, before screening.
PIN_RATE = 0.3


def extend_pin(lineage, extensions):
    """A tip's lineage as a pin, extended to the species: each rank it lacks takes the one child
    the pins give its parent, <side><rank>p<j> for the j-th parent at that rank to need one, and a
    species a binomial of its genus, "<genus> p<j>". `extensions` maps (rank, parent) to that child,
    shared by a case's pins. Every name a pin adds is new and has one parent, so the pins are
    compatible with the taxonomy and with each other (difference 20). tax2tree's secondary taxonomy
    must reach the species: it reads each tip's secondary parent as its deepest name."""
    pin = list(lineage)
    for r in range(1, len(RANK_LETTERS)):
        if pin[r] is None:
            key = (r, pin[r - 1])
            if key not in extensions:
                j = sum(1 for rank, _ in extensions if rank == r)
                extensions[key] = f"{pin[5]} p{j}" if r == 6 else f"{pin[0][0]}{r}p{j}"
            pin[r] = extensions[key]
    return pin


def holds_pinned(rank, name, pinned):
    """HoldsPinnedName on bare names: equal, or the pinned name with a letters suffix; a species
    compares its genus part so and the rest of its name exactly."""

    def holds(n, p):
        return n == p or poly_base(n) == p

    if rank != 6:
        return holds(name, pinned)
    genus, _, rest = name.partition(" ")
    pinned_genus, _, pinned_rest = pinned.partition(" ")
    return holds(genus, pinned_genus) and rest == pinned_rest


def screen_pin(tip, pin):
    """The difference from miint a pin hits at injection, InjectPins against tax2tree's
    backfill_from_secondary, or None; and the anchor. Reads the labels backfill_names_gap left on
    the tip's ancestors. With a name-holder above every tip, the parent's other tips (difference 24)
    never come into it, and with no strain in the fixture, neither does a species anchor (difference
    22): there both inject nothing."""
    held = {}
    nearest = None
    for a in tip.ancestors():
        for part in a.BackFillNames:
            # Walking up, a shallower holder of a rank overwrites a deeper one, as EmitLineages
            # reads.
            held[RANK_LETTERS.index(part[0])] = part[3:]
        if a.BackFillNames and nearest is None:
            nearest = RANK_LETTERS.index(a.BackFillNames[-1][0])
    if nearest is None:
        return "23. a pinned tip with no labeled ancestor (miint injects the whole pin)", None
    # tax2tree anchors on its nearest labeled ancestor's deepest name, miint on the deepest name on
    # the path; only inverted ranks (difference 7), which the draws keep clear of, part the two.
    if nearest != max(held):
        raise RuntimeError(f"{tip.name}: the nearest labeled ancestor is not the deepest on the path")
    for r in range(nearest + 1):
        if r not in held or not holds_pinned(r, held[r], pin[r]):
            return "19. a pin its path disagrees with (miint does not inject it)", nearest
    return None, nearest


def run_pins(nl, skbio, tree_rows, lineage_of, names, lengths, postorder, min_count, draw_pins):
    """tax2tree's stages, unchanged and in `t2t decorate` order, with a secondary taxonomy: the fold
    (run_tax2tree), set_preliminary_name_and_rank, make_consensus_tree, backfill_names_gap,
    backfill_from_secondary, then run_promote's and run_correct's stages, recovery on.

    `draw_pins` gives the candidate pins, by tip index, once backfill_names_gap has run; each is
    screened (screen_pin), and those that hit a difference are left out. Returns the final labels,
    lineages and numbered names as run_correct does, the pins kept, the differences the case hits
    (empty for a case the fixture can use), the pins left out by the difference each hit, and
    counts of what the case exercises."""
    left_out = {}
    tax2tree_names, _, tree, tipname_map = run_tax2tree(nl, tree_rows, lineage_of, postorder, min_count, names, lengths)
    if tax2tree_names is None:
        return None, None, None, None, ["1. equal F1 from different counts"], left_out, None
    differences = run_backfill(nl, tree, tipname_map)
    if differences:
        return None, None, None, None, sorted(differences), left_out, None

    tips = {node.name: node for node in tree.tips()}
    pins = {}
    anchors = {}
    for idx, pin in sorted(draw_pins().items()):
        difference, anchor = screen_pin(tips[tip_name(names, idx)], pin)
        if difference:
            left_out[difference] = left_out.get(difference, 0) + 1
        else:
            pins[idx] = pin
            anchors[idx] = anchor
    if not pins:
        return None, None, None, None, ["no pin kept"], left_out, None

    # The secondary taxonomy as `t2t decorate --secondary-taxonomy` builds it.
    pin_map = nl.load_consensus_map(consensus_lines(pins, names), False)
    secondary = skbio.TreeNode.from_taxonomy(list(pin_map.items()))
    for node in secondary.non_tips(include_self=False):
        node.Rank = nl.RANK_ORDER.index(node.name[0])
    before = {node.idx: list(node.BackFillNames) for node in tree.non_tips(include_self=True)}
    nl.backfill_from_secondary(tree, secondary)
    # tax2tree must have put on each pinned tip's holder the pin's names below the anchor, as
    # InjectPins does, and changed nothing else.
    expected = dict(before)
    taxonomy_names = {part for lineage in tipname_map.values() for part in lineage}
    injected = {}
    for idx, pin in pins.items():
        holder = tips[tip_name(names, idx)].parent.idx
        added = [f"{RANK_LETTERS[r]}__{pin[r]}" for r in range(anchors[idx] + 1, len(RANK_LETTERS))]
        expected[holder] = before[holder] + added
        if added:
            injected[holder] = added
    after = {node.idx: list(node.BackFillNames) for node in tree.non_tips(include_self=True)}
    if after != expected:
        raise RuntimeError("backfill_from_secondary injected other names than InjectPins would")

    _, _, differences, _ = run_promote(nl, tree, set())
    if differences:
        return None, None, None, None, differences, left_out, None
    nodes = {node.idx: node for node in tree.non_tips(include_self=True)}
    moved_up = sum(1 for holder, added in injected.items() if not set(added) <= set(nodes[holder].BackFillNames))
    labels, lineages, numbered, differences, stats = run_correct(nl, tree, tipname_map, pin_map)
    stats.update(
        {
            "pins": len(pins),
            "injections": len(injected),
            "names injected": sum(len(added) for added in injected.values()),
            "pin-only names injected": sum(
                1 for added in injected.values() for part in added if part not in taxonomy_names
            ),
            "injected names promoted": moved_up,
        }
    )
    return labels, lineages, numbered, pins, differences, left_out, stats


# The hand-built pins case: the hand-built correction tree, with a name-holder above every tip, and
# a clade of two Bacillus genomes whose taxonomy stops at the genus. They are pinned to Bacillus
# pumilus, a species the taxonomy lacks: tax2tree puts it on each genome's holder, below the genus
# Bacillaceae's node holds, and promotion moves it up to their clade. Correction judges that label,
# whose deepest name only the pins give (difference 21); it agrees. A B. subtilis genome and an
# archaeal one are pinned to their own lineages, which their paths already hold.
PINS_LINEAGES = {**CORRECT_LINEAGES, "pumilus": [*CORRECT_BACILLALES, "Bacillaceae", "Bacillus", None]}
PINS = {
    "G900000001": CORRECT_LINEAGES["subtilis"],
    "G900000030": [*PINS_LINEAGES["pumilus"][:6], "Bacillus pumilus"],
    "G900000031": [*PINS_LINEAGES["pumilus"][:6], "Bacillus pumilus"],
    "G900000025": CORRECT_LINEAGES["smithii"],
}


def pins_tree():
    """The hand-built correction tree with the pumilus clade in Bacillaceae's."""
    bacteria = CORRECT_TREE[1][0]
    bacillota = bacteria[1][0]
    bacillales = bacillota[1][0]
    bacillaceae = bacillales[1][0]
    bacillaceae = (bacillaceae[0], [*bacillaceae[1], (0.02, correct_tips("pumilus", 30, 2))])
    bacillales = (bacillales[0], [bacillaceae, *bacillales[1][1:]])
    bacillota = (bacillota[0], [bacillales, *bacillota[1][1:]])
    bacteria = (bacteria[0], [bacillota, *bacteria[1][1:]])
    return (CORRECT_TREE[0], [bacteria, *CORRECT_TREE[1][1:]])


# The golden case: Greengenes-shaped, with GTDB-style names and genome ids. Two domains, so the
# root is unnamed; each domain's clade holds two phyla, so it is named at the domain alone.
# Bacillus and Bacillus_A merge on promotion at Bacillaceae's node; Escherichia's E. albertii
# clade holds most of its genomes, so the clade holding E. coli and E. fergusonii is unnamed, and
# promotion moves their order, family and genus up to it. One genome carries no taxonomy.
GOLDEN_LINEAGES = {
    "subtilis": ["Bacillota", "Bacilli", "Bacillales", "Bacillaceae", "Bacillus", "Bacillus subtilis"],
    "cereus": ["Bacillota", "Bacilli", "Bacillales", "Bacillaceae", "Bacillus_A", "Bacillus_A cereus"],
    "aureus": ["Bacillota", "Bacilli", "Bacillales", "Staphylococcaceae", "Staphylococcus", "Staphylococcus aureus"],
    "coli": [
        "Pseudomonadota",
        "Gammaproteobacteria",
        "Enterobacterales",
        "Enterobacteriaceae",
        "Escherichia",
        "Escherichia coli",
    ],
    "fergusonii": [
        "Pseudomonadota",
        "Gammaproteobacteria",
        "Enterobacterales",
        "Enterobacteriaceae",
        "Escherichia",
        "Escherichia fergusonii",
    ],
    "albertii": [
        "Pseudomonadota",
        "Gammaproteobacteria",
        "Enterobacterales",
        "Enterobacteriaceae",
        "Escherichia",
        "Escherichia albertii",
    ],
    "aeruginosa": [
        "Pseudomonadota",
        "Gammaproteobacteria",
        "Pseudomonadales",
        "Pseudomonadaceae",
        "Pseudomonas",
        "Pseudomonas aeruginosa",
    ],
    "smithii": [
        "Methanobacteriota",
        "Methanobacteria",
        "Methanobacteriales",
        "Methanobacteriaceae",
        "Methanobrevibacter",
        "Methanobrevibacter smithii",
    ],
    "maritimus": [
        "Thermoproteota",
        "Nitrososphaeria",
        "Nitrososphaerales",
        "Nitrosopumilaceae",
        "Nitrosopumilus",
        "Nitrosopumilus maritimus",
    ],
}
GOLDEN_DOMAIN = {key: "Archaea" if key in ("smithii", "maritimus") else "Bacteria" for key in GOLDEN_LINEAGES}


def genomes(key, *ids):
    return [(genome, key) for genome in ids]


# Each internal node is a list of children; each tip is (genome id, lineage key or None).
GOLDEN_TREE = [
    [  # Bacteria
        [  # Bacillota
            [  # Bacillaceae
                genomes("subtilis", "G000009045", "G000227465"),
                genomes("cereus", "G000007825", "G000789275"),
            ],
            genomes("aureus", "G000013425", "G000144955"),
        ],
        [  # Pseudomonadota
            [  # E. coli and E. fergusonii
                genomes("coli", "G000005845", "G000008865"),
                genomes("fergusonii", "G000026225", "G000190695"),
            ],
            genomes("albertii", "G000512125", "G000759775", "G001549955", "G002741595", "G003034175"),
            genomes("aeruginosa", "G000006765", "G000014625"),
        ],
    ],
    [  # Archaea
        genomes("smithii", "G000016525", "G000190615"),
        genomes("maritimus", "G000018465", "G000875775"),
    ],
    ("G900000001", None),
]


def golden_case():
    """The golden case as draw_case gives a random one, numbered in preorder, plus its tip names."""
    tree_rows, lineage_of, names, post = [], {}, {}, []

    def visit(node, parent):
        idx = len(tree_rows)
        is_tip = isinstance(node, tuple)
        tree_rows.append((idx, parent, is_tip))
        if is_tip:
            genome, key = node
            names[idx] = genome
            if key is not None:
                lineage_of[idx] = [GOLDEN_DOMAIN[key], *GOLDEN_LINEAGES[key]]
        else:
            for child in node:
                visit(child, idx)
        post.append(idx)

    visit(GOLDEN_TREE, None)
    return tree_rows, lineage_of, names, post


def write_tsv_gz(path, header, rows):
    text = "\t".join(header) + "\n"
    for row in rows:
        text += "\t".join("" if x is None else str(x) for x in row) + "\n"
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f:
        f.write(text.encode())


def git(args, cwd):
    return subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True).stdout.strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tax2tree", required=True, help="a checkout of tax2tree")
    args = parser.parse_args()
    tax2tree = os.path.abspath(os.path.expanduser(args.tax2tree))
    if sys.version_info < (3, 12):
        # Before 3.12, sum() of floats is not compensated, so scikit-bio's path lengths, and with them
        # recovery's ties, would not be what the parity test reproduces.
        sys.exit(f"Python {platform.python_version()}: the fixtures need Python 3.12 or later")
    if git(["status", "--porcelain", "--untracked-files=no"], tax2tree):
        sys.exit(f"{tax2tree} has tracked changes; generate from a clean checkout")
    sys.path.insert(0, tax2tree)
    import numpy
    import skbio
    import t2t.nlevel as nl

    redraws = 0
    decided_total = {}
    drawn = []
    stats = []
    # (name, min_count, tree_rows, lineage_of, tip names or None, labels, lineages, differences, counts)
    decorated = []
    for i in range(N_CASES):
        name = f"case{i:02d}"
        attempt = 0
        while True:
            rng = case_rng(name, attempt)
            tree_rows, lineage_of, expected_postorder = draw_case(rng)
            min_count = rng.choice([1, 2])
            kept, decided, tree, tipname_map = run_tax2tree(nl, tree_rows, lineage_of, expected_postorder, min_count)
            if kept is not None:
                break
            redraws += 1
            attempt += 1
        for rule, count in decided.items():
            decided_total[rule] = decided_total.get(rule, 0) + count
        drawn.append((name, min_count, tree_rows, lineage_of, kept))
        decorated.append((name, min_count, tree_rows, lineage_of, None, *run_decorate(nl, tree, tipname_map)))
        root = next(idx for idx, parent, _ in tree_rows if parent is None)
        tips = sum(1 for row in tree_rows if row[2])
        below_root = sum(1 for idx, _, _ in kept if idx != root)
        stats.append(
            f"{name}: {len(tree_rows)} nodes, {tips} tips, {len(lineage_of)} with a lineage, min_count {min_count}, "
            f"{len(kept)} names kept ({below_root} below the root); tie-breaks decided {decided['fewer tips']} "
            f"by fewer tips, {decided['postorder']} by postorder; drawn {attempt + 1} time(s)"
        )
    for rule, count in decided_total.items():
        if count == 0:
            sys.exit(f"no name in the fixture is decided by {rule}; change SEED or N_CASES")

    os.makedirs(OUTDIR, exist_ok=True)
    write_tsv_gz(os.path.join(OUTDIR, "cases.tsv.gz"), ["case", "min_count"], [(name, mc) for name, mc, *_ in drawn])
    write_tsv_gz(
        os.path.join(OUTDIR, "trees.tsv.gz"),
        ["case", "node_index", "parent_index", "name"],
        [
            (name, idx, parent, f"T{idx}" if is_tip else None)
            for name, _, tree_rows, _, _ in drawn
            for idx, parent, is_tip in tree_rows
        ],
    )
    write_tsv_gz(
        os.path.join(OUTDIR, "taxonomy.tsv.gz"),
        ["case", "feature_id", *COLUMNS],
        [
            (name, f"T{idx}", *lineage_of[idx], None)
            for name, _, _, lineage_of, _ in drawn
            for idx in sorted(lineage_of)
        ],
    )
    write_tsv_gz(
        os.path.join(OUTDIR, "expected.tsv.gz"),
        ["case", "node_index", "rank", "name"],
        [(name, idx, COLUMNS[rank], text) for name, _, _, _, kept in drawn for idx, rank, text in kept],
    )

    with open(os.path.join(OUTDIR, "provenance.txt"), "w", newline="\n") as f:
        f.write("Generated by test/scripts/gen_tax2tree_assign_names_oracle.py.\n")
        f.write(f"tax2tree: commit {git(['rev-parse', 'HEAD'], tax2tree)}, no tracked changes\n")
        f.write(f"scikit-bio {skbio.__version__}, numpy {numpy.__version__}, Python {platform.python_version()}\n")
        f.write(f"seed {SEED}, {N_CASES} cases\n")
        f.write(f"redrawn for equal F1 from different counts: {redraws}\n")
        f.write(
            f"names decided by a tie-break: {decided_total['fewer tips']} by fewer tips, "
            f"{decided_total['postorder']} by postorder ({decided_total['postorder, won by a smaller index']} "
            f"won by a smaller index than a tied node's, {decided_total['postorder, won by a larger index']} "
            "by a larger)\n"
        )
        f.write(
            "command: conda run -n miint-beta-oracle python -I test/scripts/gen_tax2tree_assign_names_oracle.py "
            "--tax2tree PATH_TO_TAX2TREE_CHECKOUT\n"
        )
        f.write("\n")
        for line in stats:
            f.write(line + "\n")

    write_decorate_fixture(nl, skbio, numpy, tax2tree, decorated)
    write_correct_fixture(nl, skbio, numpy, tax2tree)
    write_pins_fixture(nl, skbio, numpy, tax2tree)


def write_decorate_fixture(nl, skbio, numpy, tax2tree, decorated):
    """The decoration fixture: the assign_names cases that hit no difference from miint, more random cases
    drawn under their own names until there are N_DECORATE, and the golden case."""
    excluded = [(name, differences) for name, *_, differences, _ in decorated if differences]
    kept = [case for case in decorated if not case[7]]
    rejected = {}
    k = 0
    while len(kept) < N_DECORATE:
        name = f"dec{k:02d}"
        for attempt in range(MAX_ATTEMPTS):
            rng = case_rng(name, attempt)
            tree_rows, lineage_of, expected_postorder = draw_case(rng)
            min_count = rng.choice([1, 2])
            tax2tree_names, _, tree, tipname_map = run_tax2tree(
                nl, tree_rows, lineage_of, expected_postorder, min_count
            )
            if tax2tree_names is None:
                rejected["1. equal F1 from different counts"] = rejected.get("1. equal F1 from different counts", 0) + 1
                continue
            labels, lineages, differences, counts = run_decorate(nl, tree, tipname_map)
            if not differences:
                kept.append((name, min_count, tree_rows, lineage_of, None, labels, lineages, differences, counts))
                break
            for difference in differences:
                rejected[difference] = rejected.get(difference, 0) + 1
        else:
            sys.exit(f"{name}: no draw in {MAX_ATTEMPTS} keeps clear of every difference")
        k += 1

    tree_rows, lineage_of, names, expected_postorder = golden_case()
    tax2tree_names, _, tree, tipname_map = run_tax2tree(nl, tree_rows, lineage_of, expected_postorder, 2, names)
    if tax2tree_names is None:
        sys.exit("golden: two candidates tie on F1 from different counts; change the golden tree")
    labels, lineages, differences, counts = run_decorate(nl, tree, tipname_map)
    if differences:
        sys.exit(f"golden: hits {differences}; change the golden tree")
    if counts["polyphyletic merges"] == 0 or counts["promotions"] == 0 or counts["gap fills"] == 0:
        sys.exit(f"golden: lacks a merge, a promotion or a gap fill ({counts}); change the golden tree")
    kept.append(("golden", 2, tree_rows, lineage_of, names, labels, lineages, differences, counts))

    totals = {}
    for *_, counts in kept:
        for what, count in counts.items():
            totals[what] = totals.get(what, 0) + count

    os.makedirs(DECORATE_OUTDIR, exist_ok=True)
    write_tsv_gz(os.path.join(DECORATE_OUTDIR, "cases.tsv.gz"), ["case", "min_count"], [(c[0], c[1]) for c in kept])
    write_tsv_gz(
        os.path.join(DECORATE_OUTDIR, "trees.tsv.gz"),
        ["case", "node_index", "parent_index", "name"],
        [
            (name, idx, parent, tip_name(names, idx) if is_tip else None)
            for name, _, tree_rows, _, names, *_ in kept
            for idx, parent, is_tip in tree_rows
        ],
    )
    write_tsv_gz(
        os.path.join(DECORATE_OUTDIR, "taxonomy.tsv.gz"),
        ["case", "feature_id", *COLUMNS],
        [
            (name, tip_name(names, idx), *lineage_of[idx], None)
            for name, _, _, lineage_of, names, *_ in kept
            for idx in sorted(lineage_of)
        ],
    )
    write_tsv_gz(
        os.path.join(DECORATE_OUTDIR, "expected_labels.tsv.gz"),
        ["case", "node_index", "label"],
        [(name, idx, labels[idx]) for name, _, _, _, _, labels, *_ in kept for idx in sorted(labels)],
    )
    write_tsv_gz(
        os.path.join(DECORATE_OUTDIR, "expected_lineages.tsv.gz"),
        ["case", "feature_id", *COLUMNS],
        [
            (name, tip_name(names, idx), *lineages[tip_name(names, idx)], None)
            for name, _, tree_rows, _, names, _, lineages, *_ in kept
            for idx, _, is_tip in tree_rows
            if is_tip
        ],
    )

    with open(os.path.join(DECORATE_OUTDIR, "provenance.txt"), "w", newline="\n") as f:
        f.write("Generated by test/scripts/gen_tax2tree_assign_names_oracle.py.\n")
        f.write(f"tax2tree: commit {git(['rev-parse', 'HEAD'], tax2tree)}, no tracked changes\n")
        f.write(f"scikit-bio {skbio.__version__}, numpy {numpy.__version__}, Python {platform.python_version()}\n")
        f.write(f"seed {SEED}, {len(kept) - 1} random cases and the golden case\n")
        f.write(
            f"exercised: {totals['gap fills']} gap fills, {totals['promotions']} promotions, "
            f"{totals['polyphyletic merges']} polyphyletic merges\n"
        )
        f.write(
            "command: conda run -n miint-beta-oracle python -I test/scripts/gen_tax2tree_assign_names_oracle.py "
            "--tax2tree PATH_TO_TAX2TREE_CHECKOUT\n"
        )
        f.write(
            "\nassign_names cases left out, each for the differences from miint it hits, numbered as in "
            "the header of test/cpp/test_TaxonomyDecoratorParity.cpp:\n"
        )
        for name, differences in excluded:
            f.write(f"{name}: {'; '.join(differences)}\n")
        f.write("\nExtra draws rejected, by difference (a draw can hit several):\n")
        for difference in sorted(rejected):
            f.write(f"{difference}: {rejected[difference]}\n")
        f.write("\n")
        for name, min_count, tree_rows, lineage_of, _, labels, lineages, _, counts in kept:
            tips = sum(1 for row in tree_rows if row[2])
            f.write(
                f"{name}: {len(tree_rows)} nodes, {tips} tips, {len(lineage_of)} with a lineage, min_count {min_count}, "
                f"{len(labels)} labels; {counts['gap fills']} gap fills, {counts['promotions']} promotions, "
                f"{counts['polyphyletic merges']} polyphyletic merges\n"
            )


def write_corrected_tables(outdir, kept):
    """The tables the correction and pins fixtures share, from their kept cases, each
    (name, min_count, tree_rows, lineage_of, names, lengths, labels, lineages, numbered, stats, ...)."""
    os.makedirs(outdir, exist_ok=True)
    write_tsv_gz(os.path.join(outdir, "cases.tsv.gz"), ["case", "min_count"], [(c[0], c[1]) for c in kept])
    write_tsv_gz(
        os.path.join(outdir, "trees.tsv.gz"),
        ["case", "node_index", "parent_index", "name", "branch_length"],
        [
            (name, idx, parent, tip_name(names, idx) if is_tip else None, lengths.get(idx))
            for name, _, tree_rows, _, names, lengths, *_ in kept
            for idx, parent, is_tip in tree_rows
        ],
    )
    write_tsv_gz(
        os.path.join(outdir, "taxonomy.tsv.gz"),
        ["case", "feature_id", *COLUMNS],
        [
            (name, tip_name(names, idx), *lineage_of[idx], None)
            for name, _, _, lineage_of, names, *_ in kept
            for idx in sorted(lineage_of)
        ],
    )
    write_tsv_gz(
        os.path.join(outdir, "expected_labels.tsv.gz"),
        ["case", "node_index", "label"],
        [(name, idx, labels[idx]) for name, _, _, _, _, _, labels, *_ in kept for idx in sorted(labels)],
    )
    write_tsv_gz(
        os.path.join(outdir, "expected_lineages.tsv.gz"),
        ["case", "feature_id", *COLUMNS],
        [
            (name, tip_name(names, idx), *lineages[tip_name(names, idx)], None)
            for name, _, tree_rows, _, names, _, _, lineages, *_ in kept
            for idx, _, is_tip in tree_rows
            if is_tip
        ],
    )
    write_tsv_gz(
        os.path.join(outdir, "numbered.tsv.gz"),
        ["case", "node_index", "rank", "name"],
        [
            (name, idx, COLUMNS[rank], text)
            for name, *_, numbered, _ in [c[:10] for c in kept]
            for idx, rank, text in numbered
        ],
    )


def write_correct_fixture(nl, skbio, numpy, tax2tree):
    """The correction fixture: N_CORRECT random cases drawn under their own names (cor00, ...),
    each the first draw that hits no difference from miint, and the hand-built case."""
    kept = []
    rejected = {}
    for k in range(N_CORRECT):
        name = f"cor{k:02d}"
        for attempt in range(MAX_ATTEMPTS):
            rng = case_rng(name, attempt)
            tree_rows, lineage_of, expected_postorder = draw_correct_case(rng)
            min_count = rng.choice([1, 2])
            lengths = draw_lengths(rng, tree_rows)
            tax2tree_names, _, tree, tipname_map = run_tax2tree(
                nl, tree_rows, lineage_of, expected_postorder, min_count, lengths=lengths
            )
            if tax2tree_names is None:
                differences = ["1. equal F1 from different counts"]
            else:
                differences = run_decorate(nl, tree, tipname_map)[2]
            if not differences:
                labels, lineages, numbered, differences, stats = run_correct(nl, tree, tipname_map)
            if not differences:
                kept.append((name, min_count, tree_rows, lineage_of, None, lengths, labels, lineages, numbered, stats))
                break
            for difference in differences:
                rejected[difference] = rejected.get(difference, 0) + 1
        else:
            sys.exit(f"{name}: no draw in {MAX_ATTEMPTS} keeps clear of every difference")

    tree_rows, lineage_of, names, lengths, expected_postorder = correct_case()
    tax2tree_names, _, tree, tipname_map = run_tax2tree(
        nl, tree_rows, lineage_of, expected_postorder, 2, names, lengths
    )
    if tax2tree_names is None:
        sys.exit("gtdb: two candidates tie on F1 from different counts; change the hand-built tree")
    differences = run_decorate(nl, tree, tipname_map)[2]
    if differences:
        sys.exit(f"gtdb: hits {differences} before correction; change the hand-built tree")
    labels, lineages, numbered, differences, stats = run_correct(nl, tree, tipname_map)
    if differences or not all(stats.values()):
        sys.exit(f"gtdb: hits {differences} or lacks a stage ({stats}); change the hand-built tree")
    kept.append(("gtdb", 2, tree_rows, lineage_of, names, lengths, labels, lineages, numbered, stats))

    totals = {}
    for *_, stats in kept:
        for what, count in stats.items():
            totals[what] = totals.get(what, 0) + count

    write_corrected_tables(CORRECT_OUTDIR, kept)

    with open(os.path.join(CORRECT_OUTDIR, "provenance.txt"), "w", newline="\n") as f:
        f.write("Generated by test/scripts/gen_tax2tree_assign_names_oracle.py.\n")
        f.write(f"tax2tree: commit {git(['rev-parse', 'HEAD'], tax2tree)}, no tracked changes\n")
        f.write(f"scikit-bio {skbio.__version__}, numpy {numpy.__version__}, Python {platform.python_version()}\n")
        f.write(f"seed {SEED}, {len(kept) - 1} random cases and the hand-built case gtdb\n")
        f.write(
            f"exercised: {totals['recoveries']} recoveries, {totals['removals']} removals, "
            f"{totals['binomial rewrites']} binomial rewrites, {totals['numbered names']} numbered names\n"
        )
        f.write(
            "command: conda run -n miint-beta-oracle python -I test/scripts/gen_tax2tree_assign_names_oracle.py "
            "--tax2tree PATH_TO_TAX2TREE_CHECKOUT\n"
        )
        f.write(
            "\nDraws rejected, by the difference from miint each hits (a draw can hit several), numbered as "
            "in the header of test/cpp/test_TaxonomyDecoratorParity.cpp:\n"
        )
        for difference in sorted(rejected, key=lambda d: (int(d.split(".")[0]), d)):
            f.write(f"{difference}: {rejected[difference]}\n")
        f.write("\n")
        for name, min_count, tree_rows, lineage_of, _, _, labels, _, numbered, stats in kept:
            tips = sum(1 for row in tree_rows if row[2])
            f.write(
                f"{name}: {len(tree_rows)} nodes, {tips} tips, {len(lineage_of)} with a lineage, min_count {min_count}, "
                f"{len(labels)} labels; {stats['recoveries']} recoveries, {stats['removals']} removals, "
                f"{stats['binomial rewrites']} binomial rewrites, {stats['numbered names']} numbered names\n"
            )


def write_pins_fixture(nl, skbio, numpy, tax2tree):
    """The pins fixture: N_PINS random cases drawn under their own names (pin00, ...), each the
    first draw that hits no difference from miint and keeps a pin, and the hand-built case."""
    kept = []
    rejected = {}
    left_out = {}
    for k in range(N_PINS):
        name = f"pin{k:02d}"
        for attempt in range(MAX_ATTEMPTS):
            rng = case_rng(name, attempt)
            tree_rows, lineage_of, postorder = draw_correct_case(rng)
            min_count = rng.choice([1, 2])
            lengths = draw_lengths(rng, tree_rows)
            tree_rows, lineage_of, names, lengths, postorder = splice_holders(tree_rows, lineage_of, None, lengths)

            def draw_pins():
                extensions = {}
                return {
                    idx: extend_pin(lineage, extensions)
                    for idx, lineage in sorted(lineage_of.items())
                    if rng.random() < PIN_RATE
                }

            labels, lineages, numbered, pins, differences, case_left_out, stats = run_pins(
                nl, skbio, tree_rows, lineage_of, names, lengths, postorder, min_count, draw_pins
            )
            if not differences:
                for difference, count in case_left_out.items():
                    left_out[difference] = left_out.get(difference, 0) + count
                kept.append(
                    (name, min_count, tree_rows, lineage_of, names, lengths, labels, lineages, numbered, stats, pins)
                )
                break
            for difference in differences:
                rejected[difference] = rejected.get(difference, 0) + 1
        else:
            sys.exit(f"{name}: no draw in {MAX_ATTEMPTS} keeps clear of every difference")

    tree_rows, lineage_of, names, lengths, postorder = correct_case(pins_tree(), PINS_LINEAGES)
    tree_rows, lineage_of, names, lengths, postorder = splice_holders(tree_rows, lineage_of, names, lengths)
    idx_of = {tip: idx for idx, tip in names.items()}
    labels, lineages, numbered, pins, differences, case_left_out, stats = run_pins(
        nl, skbio, tree_rows, lineage_of, names, lengths, postorder, 2, lambda: {idx_of[g]: p for g, p in PINS.items()}
    )
    if differences or case_left_out or not stats["injected names promoted"] or not stats["pin-only names injected"]:
        sys.exit(
            f"gtdb: hits {differences}, leaves pins out ({case_left_out}) or lacks a promoted, pin-only injection "
            f"({stats}); change the hand-built tree"
        )
    kept.append(("gtdb", 2, tree_rows, lineage_of, names, lengths, labels, lineages, numbered, stats, pins))

    totals = {}
    for case in kept:
        for what, count in case[9].items():
            totals[what] = totals.get(what, 0) + count

    write_corrected_tables(PINS_OUTDIR, kept)
    write_tsv_gz(
        os.path.join(PINS_OUTDIR, "pins.tsv.gz"),
        ["case", "feature_id", *COLUMNS],
        [
            (name, tip_name(names, idx), *pins[idx], None)
            for name, _, _, _, names, *_, pins in kept
            for idx in sorted(pins)
        ],
    )

    with open(os.path.join(PINS_OUTDIR, "provenance.txt"), "w", newline="\n") as f:
        f.write("Generated by test/scripts/gen_tax2tree_assign_names_oracle.py.\n")
        f.write(f"tax2tree: commit {git(['rev-parse', 'HEAD'], tax2tree)}, no tracked changes\n")
        f.write(f"scikit-bio {skbio.__version__}, numpy {numpy.__version__}, Python {platform.python_version()}\n")
        f.write(f"seed {SEED}, {len(kept) - 1} random cases and the hand-built case gtdb\n")
        f.write(
            f"exercised: {totals['pins']} pins, {totals['injections']} injections of {totals['names injected']} "
            f"names ({totals['pin-only names injected']} only the pins give), {totals['injected names promoted']} "
            f"injections promotion moved up; {totals['recoveries']} recoveries, {totals['removals']} removals, "
            f"{totals['binomial rewrites']} binomial rewrites, {totals['numbered names']} numbered names\n"
        )
        f.write(
            "command: conda run -n miint-beta-oracle python -I test/scripts/gen_tax2tree_assign_names_oracle.py "
            "--tax2tree PATH_TO_TAX2TREE_CHECKOUT\n"
        )
        f.write(
            "\nPins left out of the cases kept, by the difference from miint each hits, numbered as in the header "
            "of test/cpp/test_TaxonomyDecoratorParity.cpp:\n"
        )
        for difference in sorted(left_out, key=lambda d: (int(d.split(".")[0]), d)):
            f.write(f"{difference}: {left_out[difference]}\n")
        f.write("\nDraws rejected, by the difference from miint each hits (a draw can hit several):\n")
        for difference in sorted(rejected, key=lambda d: (int(d.split(".")[0]) if d[0].isdigit() else 99, d)):
            f.write(f"{difference}: {rejected[difference]}\n")
        f.write("\n")
        for name, min_count, tree_rows, lineage_of, _, _, labels, _, _, stats, pins in kept:
            tips = sum(1 for row in tree_rows if row[2])
            f.write(
                f"{name}: {len(tree_rows)} nodes, {tips} tips, {len(lineage_of)} with a lineage, {len(pins)} pinned, "
                f"min_count {min_count}, {len(labels)} labels; {stats['injections']} injections, "
                f"{stats['injected names promoted']} moved up; {stats['recoveries']} recoveries, "
                f"{stats['removals']} removals, {stats['binomial rewrites']} binomial rewrites, "
                f"{stats['numbered names']} numbered names\n"
            )


if __name__ == "__main__":
    main()
