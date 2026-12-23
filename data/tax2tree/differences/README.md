# tax2tree differences fixture

One case for each claim the user docs make about tax2tree in their "Differences from tax2tree"
lists: `docs/taxonomy.md`'s list for `tree_decorate`, `docs/phylogeny.md`'s list for `tree_reroot`,
and its paragraph for `tree_promote_to_multifurcation`. Each case records what tax2tree itself does
on the case's inputs: what its `t2t` command writes, or the exception it raises, and what it prints.
The tree reaches tax2tree as its Newick reader would give it: a missing length is 0 below the root,
and a missing edge id is 0.
`test/sql/tax2tree_differences.test` runs the documented miint function on the same inputs, checks
miint's result, then checks this record for the value the claim names.

A case is named by its list, bullet and claim: `decorate-11c` is the third claim about tax2tree in
the decorate list's eleventh bullet, `reroot-6b` the second in the reroot list's sixth, and
`promote-1a` the first in the promote paragraph's first sentence. `decorate-02a-reordered` and
`decorate-12a-reordered` rerun `decorate-02a` and `decorate-12a` on reordered input, since their
claims are about what changes with the order. `decorate-01b`, bullet 1's second claim, is
`decorate-01a`'s input with another row first.

Two claims have no case and are read from tax2tree's source: the reroot list's names moving with
edges (1a) and `--out-of-target` (5b), which depend on the scikit-bio version (see the generator).

## Files

Each table is gzip-compressed tab-separated text with a header line, and every row starts with its
case. Empty fields are NULL; booleans are `true` and `false`.

| File | Contents |
|---|---|
| `cases.tsv.gz` | `case, command, claim, raises, min_count, recover_polyphyletic, correct_binomials, unique_names`: the `t2t` command (`decorate`, `reroot`, `promote-multifurcation`), the claim, whether tax2tree raises on it, and the options, named as miint names them, that both run with |
| `trees.tsv.gz` | `case, node_index, parent_index, name, branch_length, edge_id, is_tip`: each case's tree, numbered in postorder, children left to right, as `read_newick` numbers a tree |
| `taxonomy.tsv.gz` | `case, feature_id`, then the eight rank columns, in the order tax2tree reads them |
| `pins.tsv.gz` | the pins (tax2tree's secondary taxonomy), in the same form |
| `names.tsv.gz` | `case, name`: `reroot`'s tips, or `promote-multifurcation`'s fragments |
| `t2t_labels.tsv.gz` | `case, node_index, label`: each named internal node's name as tax2tree leaves it, after `decorate` (numbers kept) or `promote-multifurcation` |
| `t2t_lineages.tsv.gz` | `case, feature_id, lineage`: each tip's consensus string as `decorate` writes it (`d__X; p__Y; c__; ...`) |
| `t2t_rerooted.tsv.gz` | `case, clade, parent_clade, name, branch_length, edge_id`: each node of the tree `reroot` writes, in preorder; a node's clade is its tips' names, sorted and joined by commas (a tip's is its name) |
| `t2t_errors.tsv.gz` | `case, error, raised_in, message`: the exception's type, the innermost function of tax2tree's `t2t` package it passed through, and its text, for a case that raises |
| `t2t_printed.tsv.gz` | `case, line, text`: what the command prints, such as correction's `AFFECTED ... OBSERVED ... EXPECTED` lines, which show a label's path before correction removes it. `text` keeps the tabs tax2tree prints, so read each line whole and split it after the case and the line number |
| `provenance.txt` | the tax2tree commit, the scikit-bio, numpy and Python versions, each case's outcome, and the command |

## Regenerating

```
conda run -n miint-beta-oracle python -I test/scripts/gen_tax2tree_differences.py --tax2tree ~/dev/tax2tree
```

It replays each case's `t2t` command from a clean tax2tree checkout and stops, writing nothing, when
a case raises where it should finish, finishes where it should raise, or raises outside tax2tree's
`t2t` package. With the versions `provenance.txt` records, the same inputs give the same bytes.
