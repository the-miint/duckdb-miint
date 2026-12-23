#!/usr/bin/env python
"""Generate data/tax2tree/differences/: a case for each claim the user docs make about tax2tree
(BSD-3-Clause; Copyright (c) 2011, The tax2tree project; https://github.com/biocore/tax2tree),
with what tax2tree does on it.

The claims are those of docs/taxonomy.md's "Differences from tax2tree" list for tree_decorate,
docs/phylogeny.md's list for tree_reroot, and its "Differences from tax2tree" paragraph for
tree_promote_to_multifurcation. A case is named by its list, bullet and claim: decorate-11c is
the third claim about tax2tree in the decorate list's eleventh bullet.
test/sql/tax2tree_differences.test runs the documented function on each case, checks miint's
result, then checks this fixture's record of tax2tree's for the value the claim names.

Each case runs tax2tree's own code, the body of the scripts/t2t command it names (decorate, reroot
or promote-multifurcation), statement for statement, from the state a new process starts in. Only
the inputs arrive differently: the tree is built from the case's rows as `bp`, which the command
parses Newick with, would give it (see build_tree), and the taxonomy, pins, tips and fragments
are lists of lines instead of files. A case records what the command writes, or the exception it raises, and what it prints:
for decorate, each internal node's label and each tip's consensus string; for reroot, the rerooted
tree; for promote-multifurcation, each internal node's name.

tax2tree is never a build- or test-time dependency: the outputs are committed. The script stops
with an error, before writing anything, when the tax2tree checkout has tracked changes, or when a
case raises where it expects tax2tree to finish, finishes where it expects an exception, or raises
outside tax2tree's t2t package.

Outputs, under data/tax2tree/differences/, each table gzip-compressed with no timestamp or file
name in its header, so the same tables give the same bytes; booleans are `true` and `false`:
  cases.tsv.gz        case, command, claim, raises (whether tax2tree raises on it), min_count,
                      recover_polyphyletic, correct_binomials, unique_names: the options, named
                      as miint names them, that both run with
  trees.tsv.gz        case, node_index, parent_index, name, branch_length, edge_id, is_tip: each
                      case's tree, numbered in postorder, children left to right, as read_newick
                      numbers a tree; empty for NULL
  taxonomy.tsv.gz     case, feature_id, then the eight rank columns (empty for NULL), in the
                      order tax2tree reads them
  pins.tsv.gz         the pins (tax2tree's secondary taxonomy), in the same form
  names.tsv.gz        case, name: reroot's tips, or promote-multifurcation's fragments
  t2t_labels.tsv.gz   case, node_index, label: each internal node's name as tax2tree leaves it,
                      after decorate or promote-multifurcation; unnamed nodes are left out
  t2t_lineages.tsv.gz case, feature_id, lineage: each tip's consensus string as decorate writes
                      it ("d__X; p__Y; c__; ...")
  t2t_rerooted.tsv.gz case, clade, parent_clade, name, branch_length, edge_id: each node of the
                      tree reroot writes, in preorder; a node's clade is its tips' names, sorted
                      and joined by commas (a tip's is its name), and the root's parent_clade is
                      empty
  t2t_errors.tsv.gz   case, error, raised_in, message: the exception's type, the innermost
                      function of tax2tree's t2t package it passed through, and its text
  t2t_printed.tsv.gz  case, line, text: what the command prints, line by line; text keeps the
                      tabs tax2tree prints
  provenance.txt      the tax2tree commit, the versions, each case's outcome, the command

    conda run -n miint-beta-oracle python -I test/scripts/gen_tax2tree_differences.py \\
        --tax2tree ~/dev/tax2tree
"""

import argparse
import contextlib
import io
import os
import sys
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
# -I leaves the script's directory off sys.path; importing the other generator must not leave a
# __pycache__ in the repository.
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import gen_tax2tree_assign_names_oracle as base  # noqa: E402

OUTDIR = os.path.normpath(os.path.join(HERE, "..", "..", "data", "tax2tree", "differences"))
SCRIPT = "test/scripts/gen_tax2tree_differences.py"
# The rank letters of the eight lineage columns: tax2tree's seven, then the strain's, as miint's
# kLineageRanks gives it.
LINEAGE_LETTERS = base.RANK_LETTERS + "t"
assert len(LINEAGE_LETTERS) == len(base.COLUMNS)


# ---------------------------------------------------------------------------------------------
# Trees, written as Newick in the cases below
# ---------------------------------------------------------------------------------------------


def parse_newick(text):
    """Rows (node_index, parent_index, name, branch_length, edge_id, is_tip) of a Newick tree,
    numbered in postorder, children left to right, as read_newick numbers them. Names are kept as
    written, unquoted. An edge id follows the length, in braces, which scikit-bio's Newick reader
    does not read (and it turns underscores into spaces)."""
    pos = 0

    def peek():
        return text[pos] if pos < len(text) else ""

    def take(chars):
        nonlocal pos
        start = pos
        while pos < len(text) and text[pos] not in chars:
            pos += 1
        return text[start:pos]

    def node():
        nonlocal pos
        children = []
        if peek() == "(":
            pos += 1
            children.append(node())
            while peek() == ",":
                pos += 1
                children.append(node())
            assert peek() == ")", text[pos:]
            pos += 1
        name = take("(),:;{")
        length = None
        if peek() == ":":
            pos += 1
            length = float(take("(),;{"))
        edge_id = None
        if peek() == "{":
            pos += 1
            edge_id = int(take("}"))
            pos += 1
        return {"name": name or None, "length": length, "edge_id": edge_id, "children": children}

    root = node()
    assert text[pos:] == ";", text[pos:]
    rows = []

    def number(n):
        children = [number(child) for child in n["children"]]
        idx = len(rows)
        rows.append([idx, None, n["name"], n["length"], n["edge_id"], not n["children"]])
        for child in children:
            rows[child][1] = idx
        return idx

    number(root)
    return [tuple(row) for row in rows]


def build_tree(skbio, rows):
    """An skbio TreeNode from rows, each node's index in attribute `idx`, as scripts/t2t's
    bp.to_skbio_treenode(bp.parse_newick(...)) gives it (iow 1.0.8, probed on 2026-12-18): a
    node with no length has 0.0, but the root None, and a node with no edge id has edge_num 0
    (`edge_num` is where tax2tree's reroot reads it)."""
    nodes = {}
    for idx, parent, name, length, edge_id, _ in rows:
        node = skbio.TreeNode(name=name, length=0.0 if length is None and parent is not None else length)
        node.idx = idx
        node.edge_num = 0 if edge_id is None else edge_id
        nodes[idx] = node
    root = None
    # Postorder puts a node's children in ascending index order, left to right.
    for idx, parent, *_ in rows:
        if parent is None:
            root = nodes[idx]
        else:
            nodes[parent].append(nodes[idx])
    return root


# ---------------------------------------------------------------------------------------------
# The cases
# ---------------------------------------------------------------------------------------------


def rows_of(pairs):
    """(tip, names) rows from (tip ids separated by spaces, lineage) pairs, every row as wide as the
    widest: tax2tree reads each row as wide as its first."""
    rows = [(tip, lineage.split("; ")) for tips, lineage in pairs for tip in tips.split()]
    width = max((len(names) for _, names in rows), default=0)
    return [(tip, names + [""] * (width - len(names))) for tip, names in rows]


class Case:
    """One claim's case. `taxonomy` and `pins` are (tip ids separated by spaces, lineage) pairs,
    the lineage bare names separated by "; ", empty for NULL, seven ranks or eight."""

    def __init__(self, name, claim, command, tree, taxonomy=(), pins=(), names=(), raises=False, **options):
        self.name = name
        self.claim = claim
        self.command = command
        self.rows = parse_newick(tree)
        self.taxonomy = rows_of(taxonomy)
        self.pins = rows_of(pins)
        self.names = list(names)
        self.raises = raises
        self.options = {
            "min_count": 2,
            "recover_polyphyletic": False,
            "correct_binomials": False,
            "unique_names": True,
        }
        unknown = set(options) - set(self.options)
        assert not unknown, unknown
        self.options.update(options)


def consensus(rows):
    """tax2tree's input lines for (id, names) rows: "id<TAB>d__X; p__Y; c__; ..."."""
    return [
        f"{tip}\t" + "; ".join(f"{LINEAGE_LETTERS[r]}__{name}" for r, name in enumerate(names)) for tip, names in rows
    ]


BACILLI = "Bacteria; Bacillota; Bacilli"
BACILLALES = f"{BACILLI}; Bacillales"
BACILLACEAE = f"{BACILLALES}; Bacillaceae"
PLANOCOCCACEAE = f"{BACILLALES}; Planococcaceae"
STREPTOCOCCUS = f"{BACILLI}; Lactobacillales; Streptococcaceae; Streptococcus; Streptococcus mutans"
CLOSTRIDIA = "Bacteria; Bacillota; Clostridia; Eubacteriales"
SMITHII = (
    "Archaea; Methanobacteriota; Methanobacteria; Methanobacteriales; Methanobacteriaceae; "
    "Methanobrevibacter; Methanobrevibacter smithii"
)
ECOLI = (
    "Bacteria; Pseudomonadota; Gammaproteobacteria; Enterobacterales; Enterobacteriaceae; "
    "Escherichia; Escherichia coli"
)
VIENNENSIS = (
    "Archaea; Thermoproteota; Nitrososphaeria; Nitrososphaerales; Nitrososphaeraceae; "
    "Nitrososphaera; Nitrososphaera viennensis"
)
OUTGROUPS = [("e1 e2", ECOLI), ("z1 z2", SMITHII), ("w1 w2", VIENNENSIS)]
# Beside a genus and its form, Kurthia's clade keeps promotion from merging the two at their parent,
# so the stages after it see both.
KURTHIA = ("k1 k2", f"{BACILLACEAE}; Kurthia; ")


def two_domains(clade):
    """A tree holding `clade`, Newick for a Bacillota clade without its own edge length, beside the
    OUTGROUPS: an E. coli pair, so the Bacteria clade holds two phyla, and two archaeal phyla. Each
    domain's node is then labeled with the domain alone, and the root, holding two domains, is
    unlabeled, so every label's path starts at the domain. tax2tree's correction removes every
    label on a path that does not (decorate-09a), whatever a case is about."""
    return f"(({clade}:1,(e1:1,e2:1):1):1,((z1:1,z2:1):1,(w1:1,w2:1):1):1);"


CASES = [
    # docs/taxonomy.md, "Differences from tax2tree", for tree_decorate.
    Case(
        "decorate-01a",
        "tax2tree drops only the rank whose name holds a bad-name token: the ranks below it still count "
        "toward where their names go",
        "decorate",
        # a1's order is a bad name. tax2tree keeps a1's family and genus, so its consensus tree has
        # Bacillaceae under o__Bacillales and under an empty order; backfill writes the empty order
        # into a label's path, and correction fails on it.
        two_domains("(((b1,b2),(a1,x1)),(s1,s2))"),
        [
            ("b1 b2", f"{BACILLACEAE}; Bacillus; "),
            ("a1", f"{BACILLI}; uncultured; Bacillaceae; Bacillus; "),
            ("x1", f"{PLANOCOCCACEAE}; Planococcus; "),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
        raises=True,
    ),
    Case(
        "decorate-01b",
        "tax2tree's correction removes the valid labels below the empty rank when the rows come in another order",
        "decorate",
        # 01a with a1's row first.
        two_domains("(((b1,b2),(a1,x1)),(s1,s2))"),
        [
            ("a1", f"{BACILLI}; uncultured; Bacillaceae; Bacillus; "),
            ("b1 b2", f"{BACILLACEAE}; Bacillus; "),
            ("x1", f"{PLANOCOCCACEAE}; Planococcus; "),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
    ),
    Case(
        "decorate-02a",
        "tax2tree backfills a name under two parents with one of them, which one depending on the order of the rows",
        "decorate",
        # Bacillus is under Bacillaceae (x1, x2) and Planococcaceae (y1). (x1,x2,y1) takes the
        # genus; each family goes to its own clade, so the node's nearest named ancestor holds the
        # order, and backfill fills in a family from the taxonomy.
        two_domains("(((x1,x2,y1),(k1,k2,k3,k4),(q1,q2,q3,q4)),(s1,s2))"),
        [
            ("x1 x2", f"{BACILLACEAE}; Bacillus; "),
            ("y1", f"{PLANOCOCCACEAE}; Bacillus; "),
            ("k1 k2 k3 k4", f"{BACILLACEAE}; Kurthia; "),
            ("q1 q2 q3 q4", f"{PLANOCOCCACEAE}; Planococcus; "),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
    ),
    Case(
        "decorate-02a-reordered",
        "decorate-02a's taxonomy with its first two rows swapped",
        "decorate",
        two_domains("(((x1,x2,y1),(k1,k2,k3,k4),(q1,q2,q3,q4)),(s1,s2))"),
        [
            ("y1", f"{PLANOCOCCACEAE}; Bacillus; "),
            ("x1 x2", f"{BACILLACEAE}; Bacillus; "),
            ("k1 k2 k3 k4", f"{BACILLACEAE}; Kurthia; "),
            ("q1 q2 q3 q4", f"{PLANOCOCCACEAE}; Planococcus; "),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
    ),
    Case(
        "decorate-03a",
        "tax2tree compares F-measures as floating-point values, which can split an exact tie",
        "decorate",
        # Nnn has 5 tips. A = ((n1,n2),n3,o1) holds 3 of A's 4 informative tips, and B = (A,n4,(q1,q2))
        # 4 of 7: F1 is 2/3 for both, but tax2tree's floats give A 0.6666666666666665 and B
        # 0.6666666666666666, so it names B, where an exact tie goes to A, the node with fewer tips.
        # Ooo (7 tips) is eligible at C = (n5,o2,...,o5) only. The species below keep promotion from
        # moving the genus: B's labeled descendants are (n1,n2), or A, and (q1,q2), which disagree.
        two_domains("((((n1,n2),n3,o1),n4,(q1,q2)),(n5,o2,o3,o4,o5))"),
        [
            ("n1 n2", f"{BACILLACEAE}; Nnn; Nnn alpha"),
            ("n3 n4 n5", f"{BACILLACEAE}; Nnn; "),
            ("q1 q2", f"{BACILLACEAE}; Ooo; Ooo beta"),
            ("o1 o2 o3 o4 o5", f"{BACILLACEAE}; Ooo; "),
            *OUTGROUPS,
        ],
    ),
    Case(
        "decorate-04a",
        "tax2tree has no strain rank of its own: it applies min_count to the strain rank as to any other",
        "decorate",
        two_domains("(((a1),a2),(s1,s2))"),
        [
            ("a1", f"{BACILLACEAE}; Bacillus; Bacillus subtilis; Bacillus subtilis 168"),
            ("a2", f"{BACILLACEAE}; Bacillus; Bacillus subtilis"),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
    ),
    Case(
        "decorate-05a",
        "tax2tree leaves a node with no named ancestor only its deepest name",
        "decorate",
        # The archaeal clade holds two phyla, so its node is labeled d__Archaea alone, and the root,
        # holding two domains, is unlabeled: (g1,g2) has no named ancestor.
        "((g1:1,g2:1):1,((z1:1,z2:1):1,(w1:1,w2:1):1):1);",
        [("g1 g2", f"{BACILLACEAE}; Bacillus; "), *OUTGROUPS[1:]],
    ),
    Case(
        "decorate-05b",
        "tax2tree leaves the root only its deepest name",
        "decorate",
        "((a1,a2),(s1,s2));",
        [("a1 a2", f"{BACILLACEAE}; Bacillus; "), ("s1 s2", STREPTOCOCCUS)],
    ),
    Case(
        "decorate-06a",
        "tax2tree clears the name of a node at an inverted rank",
        "decorate",
        # The root takes g__Bacillus; the archaeal pair's phylum is placed below it.
        "((a1,a2),g1,g2,g3,g4);",
        [("a1 a2", "Archaea; Halobacteriota; ; ; ; ; "), ("g1 g2 g3 g4", f"{BACILLACEAE}; Bacillus; ")],
    ),
    Case(
        "decorate-06b",
        "tax2tree keeps the name of a node at an inverted rank when the name is a domain",
        "decorate",
        # The root takes g__Bacillus; the archaeal pair, of two phyla, takes only its domain, below
        # it. (g1,g2)'s species keeps promotion from moving the domain to the root (decorate-07b).
        "((a1,a2),(g1,g2),g3,g4);",
        [
            ("a1", "Archaea; Halobacteriota; ; ; ; ; "),
            ("a2", "Archaea; Thermoproteota; ; ; ; ; "),
            ("g1 g2", f"{BACILLACEAE}; Bacillus; Bacillus subtilis"),
            ("g3 g4", f"{BACILLACEAE}; Bacillus; "),
        ],
    ),
    Case(
        "decorate-07a",
        "tax2tree's promotion matches names by substring: it merges Baci with Bacillus_A",
        "decorate",
        two_domains("(((a1,a2),(b1,b2)),(c1,c2))"),
        [
            ("a1 a2", f"{BACILLACEAE}; Baci; "),
            ("b1 b2", f"{BACILLACEAE}; Bacillus_A; "),
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
    ),
    Case(
        "decorate-07b",
        "tax2tree's promotion can write a label out of rank order",
        "decorate",
        # The root takes g__Bacillus, and the archaeal pair, its only labeled descendant,
        # d__Archaea, which promotion then appends to the root's label.
        "((a1,a2),g1,g2,g3,g4);",
        [
            ("a1", "Archaea; Halobacteriota; ; ; ; ; "),
            ("a2", "Archaea; Thermoproteota; ; ; ; ; "),
            ("g1 g2 g3 g4", f"{BACILLACEAE}; Bacillus; "),
        ],
    ),
    Case(
        "decorate-08a",
        "tax2tree's recovery fails on a root holding a name that has a polyphyletic form elsewhere",
        "decorate",
        # Decoration cannot leave a name on the root while its form is placed below: a rank is safe
        # at the root only when one name at it reaches min_count. A pin can: p1 hangs from the root,
        # so its injected g__Bacillus joins the root's label, while (x1,x2) holds g__Bacillus_A.
        "(p1:1,(x1:1,x2:1):1,(k1:1,k2:1):1);",
        [
            ("p1", f"{BACILLACEAE}; ; "),
            ("x1 x2", f"{BACILLACEAE}; Bacillus_A; "),
            KURTHIA,
        ],
        pins=[("p1", f"{BACILLACEAE}; Bacillus; Bacillus subtilis")],
        raises=True,
        recover_polyphyletic=True,
    ),
    Case(
        "decorate-08b",
        "tax2tree's recovery measures the path to a form that is the only candidate",
        "decorate",
        two_domains("(((b1:1,b2:1):1,(x1:1,x2:1):1,(k1:1,k2:1):1):1,(c1:1,c2:1):1)"),
        [
            ("b1 b2", f"{BACILLACEAE}; Bacillus; "),
            ("x1 x2", f"{BACILLACEAE}; Bacillus_A; "),
            KURTHIA,
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        recover_polyphyletic=True,
    ),
    Case(
        "decorate-08c",
        "tax2tree's recovery measures a missing length as 0",
        "decorate",
        two_domains("(((b1:1,b2:1):1,(x1:1,x2:1),(k1:1,k2:1):1):1,(c1:1,c2:1):1)"),
        [
            ("b1 b2", f"{BACILLACEAE}; Bacillus; "),
            ("x1 x2", f"{BACILLACEAE}; Bacillus_A; "),
            KURTHIA,
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        recover_polyphyletic=True,
    ),
    Case(
        "decorate-09a",
        "tax2tree's correction leaves the root's label out of each path and compares by position, "
        "so it removes a valid label on a path that does not start at the domain",
        "decorate",
        "((a1,a2),(s1,s2));",
        [("a1 a2", f"{BACILLACEAE}; Bacillus; "), ("s1 s2", STREPTOCOCCUS)],
    ),
    Case(
        "decorate-09b",
        "tax2tree's correction compares each node with the paths as they were before any removal, so a "
        "label can survive below a removed one and its tips get a lineage with a gap",
        "decorate",
        # (x1,x2)'s family, Bacillaceae_B, is a form of Bacillaceae but sits under
        # Lactobacillales. Its node, inside Bacillales' clade, is removed for that order.
        # (b1,b2)'s g__Bacillus, below it, is compared with the path that still holds
        # f__Bacillaceae_B, which matches its family as a form, so it stays. (b3,b4)'s genus keeps
        # promotion from moving g__Bacillus up.
        two_domains("((((b1,b2),(b3,b4),x1,x2),(k1,k2,k3),(m1,m2,m3,m4,m5)),(x3,x4,x5,x6))"),
        [
            ("b1 b2", f"{BACILLACEAE}; Bacillus; "),
            ("b3 b4", f"{BACILLACEAE}; Cytobacillus; "),
            ("x1 x2", f"{BACILLI}; Lactobacillales; Bacillaceae_B; ; "),
            ("k1 k2 k3", f"{PLANOCOCCACEAE}; Planococcus; "),
            ("m1 m2 m3 m4 m5", f"{BACILLACEAE}; Peribacillus; "),
            ("x3 x4 x5 x6", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
    ),
    Case(
        "decorate-10a",
        "tax2tree's correction cuts a name at its first underscore, so g__Candidatus_Foo and "
        "g__Candidatus_Bar compare equal",
        "decorate",
        # (f1,f2)'s species, of Candidatus_Foo, sits below Candidatus_Bar's node; most of
        # Candidatus_Foo's tips are elsewhere, so that node's genus is safe. (b1,b2)'s species keeps
        # promotion from moving (f1,f2)'s up.
        two_domains("(((f1,f2),(b1,b2),b3,b4),(f3,f4,f5))"),
        [
            ("f1 f2", f"{BACILLACEAE}; Candidatus_Foo; Candidatus_Foo vulgaris"),
            ("f3 f4 f5", f"{BACILLACEAE}; Candidatus_Foo; "),
            ("b1 b2", f"{BACILLACEAE}; Candidatus_Bar; Candidatus_Bar alpha"),
            ("b3 b4", f"{BACILLACEAE}; Candidatus_Bar; "),
            *OUTGROUPS,
        ],
    ),
    Case(
        "decorate-10b",
        "tax2tree's correction can fail on a name it cannot read, such as g__[Eubacterium]",
        "decorate",
        "((e1,e2),(o1,o2));",
        [
            ("e1 e2", f"{CLOSTRIDIA}; Eubacteriaceae; [Eubacterium]; "),
            ("o1 o2", f"{CLOSTRIDIA}; Eubacteriaceae; Ooo; "),
        ],
        raises=True,
    ),
    Case(
        "decorate-10c",
        "tax2tree's promotion reads g__Candidatus_Foo as a form of g__Candidatus",
        "decorate",
        two_domains("(((a1,a2),(b1,b2)),(c1,c2))"),
        [
            ("a1 a2", f"{BACILLACEAE}; Candidatus; "),
            ("b1 b2", f"{BACILLACEAE}; Candidatus_Foo; "),
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
    ),
    Case(
        "decorate-10d",
        "tax2tree's recovery reads g__Candidatus_Foo as a form of g__Candidatus",
        "decorate",
        two_domains("(((b1:1,b2:1):1,(x1:1,x2:1):1,(k1:1,k2:1):1):1,(c1:1,c2:1):1)"),
        [
            ("b1 b2", f"{BACILLACEAE}; Candidatus; "),
            ("x1 x2", f"{BACILLACEAE}; Candidatus_Foo; "),
            KURTHIA,
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        recover_polyphyletic=True,
    ),
    Case(
        "decorate-10e",
        "tax2tree's binomial correction reads g__Candidatus_Foo as a form of g__Candidatus",
        "decorate",
        two_domains("(((b1,b2),(b3,b4)),(c1,c2))"),
        [
            ("b1 b2", f"{BACILLACEAE}; Candidatus_Foo; Candidatus bar"),
            ("b3 b4", f"{BACILLACEAE}; Candidatus_Foo; Candidatus baz"),
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        raises=True,
        correct_binomials=True,
    ),
    Case(
        "decorate-11a",
        "tax2tree numbers names before binomial correction, so a number can land inside a binomial",
        "decorate",
        two_domains("((((b1:1,b2:1):1,(b3:1,b4:1):1):1,(x1:1,x2:1):1,(k1:1,k2:1):1):1,(c1:1,c2:1):1)"),
        [
            ("b1 b2", f"{BACILLACEAE}; Bacillus; Bacillus subtilis"),
            ("b3 b4", f"{BACILLACEAE}; Bacillus; Bacillus velezensis"),
            ("x1 x2", f"{BACILLACEAE}; Bacillus_A; Bacillus_A cereus"),
            KURTHIA,
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        recover_polyphyletic=True,
        correct_binomials=True,
    ),
    Case(
        "decorate-11b",
        "tax2tree's binomial correction reads the genus from a node's ancestors only, not its own label",
        "decorate",
        two_domains("(((b1,b2),(x1,x2),(k1,k2)),(c1,c2))"),
        [
            ("b1 b2", f"{BACILLACEAE}; Bacillus; Bacillus subtilis"),
            ("x1 x2", f"{BACILLACEAE}; Bacillus_A; Bacillus cereus"),
            KURTHIA,
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        correct_binomials=True,
    ),
    Case(
        "decorate-11c",
        "tax2tree's binomial correction matches a genus's base by substring: Baci_A rewrites Bacillus subtilis",
        "decorate",
        two_domains("(((b1,b2),(b3,b4)),(c1,c2))"),
        [
            ("b1 b2", f"{BACILLACEAE}; Baci_A; Bacillus subtilis"),
            ("b3 b4", f"{BACILLACEAE}; Baci_A; Bacillus velezensis"),
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        correct_binomials=True,
    ),
    Case(
        "decorate-11d",
        "tax2tree's binomial correction fails on a species with no space",
        "decorate",
        two_domains("(((b1,b2),(b3,b4)),(c1,c2))"),
        [
            ("b1 b2", f"{BACILLACEAE}; Bacillus; Bacillussubtilis"),
            ("b3 b4", f"{BACILLACEAE}; Bacillus; Bacillus velezensis"),
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        raises=True,
        correct_binomials=True,
    ),
    Case(
        "decorate-11e",
        "tax2tree's binomial correction fails on s__Candidatus bar below g__Candidatus_Foo",
        "decorate",
        two_domains("(((b1,b2),(b3,b4)),(c1,c2))"),
        [
            ("b1 b2", f"{BACILLACEAE}; Candidatus_Foo; Candidatus bar"),
            ("b3 b4", f"{BACILLACEAE}; Candidatus_Foo; Candidatus baz"),
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        raises=True,
        correct_binomials=True,
    ),
    Case(
        "decorate-12a",
        "tax2tree's uniquing appends each node's id, which depends on how the tree is numbered",
        "decorate",
        two_domains("(((b1:1,b2:1):1,(x1:1,x2:1):1,(k1:1,k2:1):1):1,(c1:1,c2:1):1)"),
        [
            ("b1 b2", f"{BACILLACEAE}; Bacillus; "),
            ("x1 x2", f"{BACILLACEAE}; Bacillus_A; "),
            KURTHIA,
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        recover_polyphyletic=True,
    ),
    Case(
        "decorate-12a-reordered",
        "decorate-12a's tree with the children of each node in the other order",
        "decorate",
        "(((w2:1,w1:1):1,(z2:1,z1:1):1):1,((e2:1,e1:1):1,((c2:1,c1:1):1,((k2:1,k1:1):1,(x2:1,x1:1):1,(b2:1,b1:1):1):1):1):1);",
        [
            ("b1 b2", f"{BACILLACEAE}; Bacillus; "),
            ("x1 x2", f"{BACILLACEAE}; Bacillus_A; "),
            KURTHIA,
            ("c1 c2", f"{PLANOCOCCACEAE}; Planococcus; "),
            *OUTGROUPS,
        ],
        recover_polyphyletic=True,
    ),
    Case(
        "decorate-13a",
        "tax2tree writes x__ (the rank's letter, then two underscores) where no label names a rank",
        "decorate",
        two_domains("((a1,a2),(s1,s2))"),
        [("a1 a2", f"{BACILLACEAE}; Bacillus; "), ("s1 s2", STREPTOCOCCUS), *OUTGROUPS],
    ),
    Case(
        "decorate-14a",
        "tax2tree injects a pin's ranks below the anchor without comparing those above it",
        "decorate",
        # p1 sits in Bacillaceae's clade, whose genera split it, so the anchor is the family; its
        # pin names Planococcaceae.
        # (b1,b2) and (b3,b4) are labeled, so promotion leaves the names injected below the
        # anchor where they are.
        two_domains("(((p1),(b1,b2),(b3,b4)),(s1,s2))"),
        [
            ("p1", f"{PLANOCOCCACEAE}; ; "),
            ("b1 b2", f"{BACILLACEAE}; Bacillus; "),
            ("b3 b4", f"{BACILLACEAE}; Kurthia; "),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
        pins=[("p1", f"{PLANOCOCCACEAE}; Planococcus; Planococcus citreus")],
    ),
    Case(
        "decorate-15a",
        "tax2tree accepts pins that are not compatible with the taxonomy",
        "decorate",
        two_domains("((p1),(b1,b2))"),
        [("p1", f"{PLANOCOCCACEAE}; ; "), ("b1 b2", f"{BACILLACEAE}; Bacillus; Bacillus subtilis"), *OUTGROUPS],
        pins=[("p1", f"{PLANOCOCCACEAE}; Bacillus; Bacillus subtilis")],
    ),
    Case(
        "decorate-16a",
        "tax2tree's correction skips a label whose deepest name only a pin gives",
        "decorate",
        # p1 sits in Bacillus's clade; its pin names Peribacillus and a species no taxonomy row has.
        # (b1,b2) and (b3,b4) are labeled, so promotion leaves the names injected below the
        # anchor where they are.
        two_domains("(((p1),(b1,b2),(b3,b4)),(s1,s2))"),
        [
            ("p1", f"{BACILLACEAE}; Peribacillus; "),
            ("b1 b2", f"{BACILLACEAE}; Bacillus; Bacillus cereus"),
            ("b3 b4", f"{BACILLACEAE}; Bacillus; Bacillus anthracis"),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
        pins=[("p1", f"{BACILLACEAE}; Peribacillus; Peribacillus simplex")],
    ),
    Case(
        "decorate-17a",
        "tax2tree's pins stop at the species: a pin with a strain fails to load",
        "decorate",
        two_domains("(((p1),b1,b2),(s1,s2))"),
        [("p1 b1 b2", f"{BACILLACEAE}; Bacillus; Bacillus subtilis"), ("s1 s2", STREPTOCOCCUS), *OUTGROUPS],
        pins=[("p1", f"{BACILLACEAE}; Bacillus; Bacillus subtilis; Bacillus subtilis 168")],
        raises=True,
    ),
    Case(
        "decorate-17b",
        "tax2tree's injection skips a tip whose path already ends in a species",
        "decorate",
        two_domains("(((p1),b1,b2),(s1,s2))"),
        [
            ("p1", f"{BACILLACEAE}; Bacillus; "),
            ("b1 b2", f"{BACILLACEAE}; Bacillus; Bacillus subtilis"),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
        pins=[("p1", f"{BACILLACEAE}; Bacillus; Bacillus velezensis")],
    ),
    Case(
        "decorate-18a",
        "tax2tree's injection skips a tip with no name on its path",
        "decorate",
        # p1's holder hangs from the unlabeled root.
        "((p1):1,(((b1:1,b2:1):1,(e1:1,e2:1):1):1,((z1:1,z2:1):1,(w1:1,w2:1):1):1):1);",
        [("b1 b2", f"{BACILLACEAE}; Bacillus; Bacillus subtilis"), *OUTGROUPS],
        pins=[("p1", f"{BACILLACEAE}; Bacillus; Bacillus subtilis")],
    ),
    Case(
        "decorate-19a",
        "tax2tree's injection refuses a parent whose pinned tips have more than one deepest name",
        "decorate",
        two_domains("(((p1,p2),b1,b2),(s1,s2))"),
        [("p1 p2 b1 b2", f"{BACILLACEAE}; Bacillus; "), ("s1 s2", STREPTOCOCCUS), *OUTGROUPS],
        pins=[
            ("p1", f"{BACILLACEAE}; Bacillus; Bacillus subtilis"),
            ("p2", f"{BACILLACEAE}; Bacillus; Bacillus velezensis"),
        ],
    ),
    Case(
        "decorate-19b",
        "tax2tree's injection reads no taxonomy row: it injects though an unpinned tip below the parent names another species",
        "decorate",
        # (b1,b2) and (b3,b4) are labeled, so promotion leaves the names injected below the
        # anchor where they are.
        two_domains("(((p1,u1),(b1,b2),(b3,b4)),(s1,s2))"),
        [
            ("p1", f"{BACILLACEAE}; Bacillus; "),
            ("u1", f"{BACILLACEAE}; Bacillus; Bacillus velezensis"),
            ("b1 b2", f"{BACILLACEAE}; Bacillus; Bacillus cereus"),
            ("b3 b4", f"{BACILLACEAE}; Bacillus; Bacillus anthracis"),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
        pins=[("p1", f"{BACILLACEAE}; Bacillus; Bacillus subtilis")],
    ),
    Case(
        "decorate-19c",
        "tax2tree's injection reads no label below the parent: it injects though a label below names another species",
        "decorate",
        # (b1,b2) and (b3,b4) are labeled, so promotion leaves the names injected below the
        # anchor where they are.
        # (v1,v2) keeps promotion from moving (u1,u2)'s species up into the injected label.
        two_domains("(((p1,(u1,u2),(v1,v2)),(b1,b2),(b3,b4)),(s1,s2))"),
        [
            ("p1", f"{BACILLACEAE}; Bacillus; "),
            ("u1 u2", f"{BACILLACEAE}; Bacillus; Bacillus velezensis"),
            ("v1 v2", f"{BACILLACEAE}; Bacillus; Bacillus mycoides"),
            ("b1 b2", f"{BACILLACEAE}; Bacillus; Bacillus cereus"),
            ("b3 b4", f"{BACILLACEAE}; Bacillus; Bacillus anthracis"),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
        pins=[("p1", f"{BACILLACEAE}; Bacillus; Bacillus subtilis")],
    ),
    Case(
        "decorate-20a",
        "tax2tree checks no pin: a pin its output does not hold raises nothing",
        "decorate",
        # p1 sits in Bacillus's clade; its pin names Peribacillus and a species no taxonomy row has.
        # (b1,b2) and (b3,b4) are labeled, so promotion leaves the names injected below the
        # anchor where they are.
        two_domains("(((p1),(b1,b2),(b3,b4)),(s1,s2))"),
        [
            ("p1", f"{BACILLACEAE}; Peribacillus; "),
            ("b1 b2", f"{BACILLACEAE}; Bacillus; Bacillus cereus"),
            ("b3 b4", f"{BACILLACEAE}; Bacillus; Bacillus anthracis"),
            ("s1 s2", STREPTOCOCCUS),
            *OUTGROUPS,
        ],
        pins=[("p1", f"{BACILLACEAE}; Peribacillus; Peribacillus simplex")],
    ),
    # docs/phylogeny.md, "Differences from tax2tree", for tree_reroot. Two of its claims have no
    # case: names moving with edges (1a) and --out-of-target (5b) are read from tax2tree's source.
    # What reroot does there depends on scikit-bio: with 0.7 (the one these fixtures use), root_at
    # keeps names on nodes, and on a root of more than two children calls tax2tree's patched
    # unrooted_copy with an argument it does not take.
    Case(
        "reroot-2a",
        "tax2tree reads a missing length as 0, so both halves of a split edge get 0",
        "reroot",
        "(((a:1,b:1)X,c:1)Y:1,(d:1,e:1)Z:1);",
        names=["a", "b"],
    ),
    Case(
        "reroot-3a",
        "tax2tree's reroot removes every node with one child, name-holders included",
        "reroot",
        "((((a:1)Ha:0,b:1)X:1,c:1)Y:1,(d:1,e:1)Z:1);",
        names=["d", "e"],
    ),
    Case(
        "reroot-4a",
        "tax2tree reads a missing edge id as 0, and its reroot numbers only the new root",
        "reroot",
        "(((a:1{0},b:1{1})X:1{2},c:1)Y:1{3},(d:1{4},e:1)Z:1{5});",
        names=["a", "b"],
    ),
    Case(
        "reroot-5a",
        "tax2tree's reroot fails when the tips' LCA is the root",
        "reroot",
        "((a:1,b:1)X:1,(c:1,d:1)Y:1);",
        names=["a", "b", "c"],
        raises=True,
    ),
    Case(
        "reroot-6a",
        "tax2tree's reroot roots on the tips' LCA, without saying so, when the tips would not be a clade",
        "reroot",
        "(((a:1,b:1)X:1,c:1)Y:1,(d:1,e:1)Z:1);",
        names=["a", "c"],
    ),
    Case(
        "reroot-6b",
        "tax2tree's reroot drops a name that is no tip's, without saying so",
        "reroot",
        "(((a:1,b:1)X:1,c:1)Y:1,(d:1,e:1)Z:1);",
        names=["a", "b", "nosuch"],
    ),
    # docs/phylogeny.md, tree_promote_to_multifurcation's "Differences from tax2tree" paragraph.
    Case(
        "promote-1a",
        "tax2tree's promote_to_multifurcation skips a name that does not start with a rank letter, such as a support value",
        "promote-multifurcation",
        "(((x1,x2)95,f1),(y1,y2));",
        names=["f1"],
    ),
    Case(
        "promote-1b",
        "tax2tree's promote_to_multifurcation moves a name that starts with a rank letter, such as gamma",
        "promote-multifurcation",
        "(((x1,x2)gamma,f1),(y1,y2));",
        names=["f1"],
    ),
    Case(
        "promote-2a",
        "tax2tree's promote_to_multifurcation ignores a fragment id that is no tip's name",
        "promote-multifurcation",
        "(((x1,x2)g__Foo,f1),(y1,y2));",
        names=["f1", "nosuch"],
    ),
]


# ---------------------------------------------------------------------------------------------
# tax2tree's commands, replayed
# ---------------------------------------------------------------------------------------------


def run_decorate(nl, skbio, case):
    """scripts/t2t's decorate, given --tree, --consensus-map, --min-count, and
    --secondary-taxonomy, --recover-polyphyletic, --correct-binomials and --no-suffix as the case
    says: (labels by node index, consensus strings)."""
    options = case.options
    secondary_taxonomy = consensus(case.pins) if case.pins else None
    if secondary_taxonomy:
        secondary_taxonomy = list(nl.load_consensus_map(secondary_taxonomy, False).items())  # noqa
        secondary_taxonomy = skbio.TreeNode.from_taxonomy(secondary_taxonomy)
        for n in secondary_taxonomy.non_tips(include_self=False):
            n.Rank = nl.RANK_ORDER.index(n.name[0])
    tree = build_tree(skbio, case.rows)
    append_rank = False
    consensus_map = consensus(case.taxonomy)
    seed_con = consensus_map[0].strip().split("\t")[1]
    nl.determine_rank_order(seed_con)
    tipname_map = nl.load_consensus_map(consensus_map, append_rank)
    tree_ = nl.load_tree(tree, tipname_map)
    counts = nl.collect_names_at_ranks_counts(tree_)
    nl.decorate_ntips(tree_)
    nl.decorate_name_relative_freqs(tree_, counts, options["min_count"])
    nl.set_ranksafe(tree_)
    nl.pick_names(tree_)
    nl.name_node_score_fold(tree_)
    nl.set_preliminary_name_and_rank(tree_)
    contree, contree_lookup = nl.make_consensus_tree(tipname_map.values())
    nl.backfill_names_gap(tree_, contree_lookup)
    if secondary_taxonomy:
        nl.backfill_from_secondary(tree_, secondary_taxonomy, verbose=True)
    nl.commonname_promotion(tree_)
    if options["recover_polyphyletic"]:
        tree_ = nl.recover_from_polyphyletic_sibling(tree_, verbose=True)
    nl.correct_decorated(tree_, contree, verbose=True)
    if options["unique_names"]:
        nl.make_names_unique(tree_, suffix_glue_char="_")
    if options["correct_binomials"]:
        tree_ = nl.correct_species_binomial(tree_)
    constrings = nl.pull_consensus_strings(tree_)
    labels = {n.idx: n.name for n in tree_.non_tips(include_self=True) if n.name is not None}
    return labels, [line.split("\t") for line in constrings]


def run_reroot(ut, skbio, case):
    """scripts/t2t's reroot, given --tree and --tips: the rerooted tree."""
    tree_ = build_tree(skbio, case.rows)
    tipnames = [line.strip() for line in case.names]
    tipnames_set = set(tipnames)
    tipnames = list(tipnames_set & {n.name for n in tree_.tips()})
    rerooted_1 = tree_
    return ut.reroot(rerooted_1, tipnames)


def run_promote(nl, skbio, case):
    """scripts/t2t's promote-multifurcation, given --tree and --fragments: names by node index."""
    fragments = {n.strip() for n in case.names}
    tree = build_tree(skbio, case.rows)
    result = nl.promote_to_multifurcation(tree, fragments, True)
    return {n.idx: n.name for n in result.non_tips(include_self=True) if n.name is not None}


def clade(node):
    return node.name if node.is_tip() else ",".join(sorted(t.name for t in node.tips()))


def run_case(nl, ut, skbio, case, out, rank_order):
    """Runs one case, adding its rows to `out`; returns a one-line outcome for provenance.txt.
    `rank_order` is nlevel.RANK_ORDER as a new process imports it: determine_rank_order rebinds
    it."""
    nl.RANK_ORDER = list(rank_order)
    printed = io.StringIO()
    try:
        with contextlib.redirect_stdout(printed):
            if case.command == "decorate":
                labels, lineages = run_decorate(nl, skbio, case)
            elif case.command == "reroot":
                rerooted = run_reroot(ut, skbio, case)
            else:
                labels = run_promote(nl, skbio, case)
    except Exception as e:  # noqa: BLE001 -- the record is whatever tax2tree raised
        if not case.raises:
            raise RuntimeError(f"{case.name}: tax2tree raised where the case expects it to finish") from e
        package = os.path.dirname(os.path.abspath(nl.__file__)) + os.sep
        frames = [f for f in traceback.extract_tb(e.__traceback__) if os.path.abspath(f.filename).startswith(package)]
        if not frames:
            raise RuntimeError(f"{case.name}: raised outside tax2tree's t2t package") from e
        out["errors"].append((case.name, type(e).__name__, frames[-1].name, str(e)))
        outcome = f"raised {type(e).__name__}"
    else:
        if case.raises:
            sys.exit(f"{case.name}: tax2tree finished where the case expects an exception")
        if case.command == "reroot":
            for n in rerooted.preorder(include_self=True):
                out["rerooted"].append(
                    (
                        case.name,
                        clade(n),
                        None if n.parent is None else clade(n.parent),
                        n.name,
                        n.length,
                        getattr(n, "edge_num", None),
                    )
                )
        else:
            out["labels"].extend((case.name, idx, label) for idx, label in sorted(labels.items()))
            if case.command == "decorate":
                out["lineages"].extend((case.name, tip, lineage) for tip, lineage in lineages)
        outcome = "finished"
    lines = printed.getvalue().splitlines()
    out["printed"].extend((case.name, i + 1, line) for i, line in enumerate(lines))
    return f"{case.name}: {outcome}, printed {len(lines)} line(s)"


def boolean(value):
    return "true" if value else "false"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tax2tree", required=True, help="a checkout of tax2tree")
    args = parser.parse_args()
    tax2tree = os.path.abspath(os.path.expanduser(args.tax2tree))
    base.require_generating_environment(tax2tree)
    names = [case.name for case in CASES]
    assert len(names) == len(set(names)), "case names repeat"
    sys.path.insert(0, tax2tree)
    import numpy
    import skbio
    import t2t.nlevel as nl
    import t2t.util as ut

    rank_order = list(nl.RANK_ORDER)
    out = {key: [] for key in ("labels", "lineages", "rerooted", "errors", "printed")}
    outcomes = [run_case(nl, ut, skbio, case, out, rank_order) for case in CASES]

    def padded(names):
        return [*names, *[None] * (len(base.COLUMNS) - len(names))]

    os.makedirs(OUTDIR, exist_ok=True)
    tables = {
        "cases": (
            ["case", "command", "claim", "raises", *CASES[0].options],
            [
                (
                    c.name,
                    c.command,
                    c.claim,
                    boolean(c.raises),
                    *(boolean(v) if isinstance(v, bool) else v for v in c.options.values()),
                )
                for c in CASES
            ],
        ),
        "trees": (
            ["case", "node_index", "parent_index", "name", "branch_length", "edge_id", "is_tip"],
            [(c.name, *row[:5], boolean(row[5])) for c in CASES for row in c.rows],
        ),
        "taxonomy": (
            ["case", "feature_id", *base.COLUMNS],
            [(c.name, tip, *padded([n or None for n in lineage])) for c in CASES for tip, lineage in c.taxonomy],
        ),
        "pins": (
            ["case", "feature_id", *base.COLUMNS],
            [(c.name, tip, *padded([n or None for n in lineage])) for c in CASES for tip, lineage in c.pins],
        ),
        "names": (["case", "name"], [(c.name, name) for c in CASES for name in c.names]),
        "t2t_labels": (["case", "node_index", "label"], out["labels"]),
        "t2t_lineages": (["case", "feature_id", "lineage"], out["lineages"]),
        "t2t_rerooted": (["case", "clade", "parent_clade", "name", "branch_length", "edge_id"], out["rerooted"]),
        "t2t_errors": (["case", "error", "raised_in", "message"], out["errors"]),
        "t2t_printed": (["case", "line", "text"], out["printed"]),
    }
    for table, (header, rows) in tables.items():
        base.write_tsv_gz(os.path.join(OUTDIR, f"{table}.tsv.gz"), header, rows)
    with open(os.path.join(OUTDIR, "provenance.txt"), "w") as f:
        base.write_provenance_header(f, tax2tree, skbio, numpy, SCRIPT)
        f.write(f"\n{len(CASES)} cases, each run as a new `t2t` process would run it:\n")
        for outcome in outcomes:
            f.write(f"  {outcome}\n")
        f.write(
            "\nCommand: conda run -n miint-beta-oracle python -I test/scripts/gen_tax2tree_differences.py "
            "--tax2tree <tax2tree checkout>\n"
        )
    print("\n".join(outcomes))


if __name__ == "__main__":
    main()
