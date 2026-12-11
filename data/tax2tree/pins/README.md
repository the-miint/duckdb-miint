# tax2tree pins parity fixture

Fixtures for `test/cpp/test_TaxonomyDecoratorParity.cpp`, which checks that `Decorate`
(`src/TaxonomyDecorator.cpp`), given pins, injects them as tax2tree's `backfill_from_secondary` injects
a secondary taxonomy, between `backfill_names_gap` and `commonname_promotion`, and that
`CorrectDecoration`, run after it with recovery on, then labels every internal node and gives every
tip the lineage tax2tree's stages after promotion do. As in `data/tax2tree/correct/`, the labels and
lineages here have tax2tree's numbers taken off, and the test takes miint's off. That test's header
numbers the differences between miint and tax2tree, those pins bring among them; a pin that hits
one is left out of its case, a draw that hits one is drawn again, and `provenance.txt` counts both
by those numbers.

## Files

Each table is gzip-compressed tab-separated text with a header line, and every row but those of
`cases.tsv.gz` starts with its case.

| File | Contents |
|---|---|
| `cases.tsv.gz` | `case, min_count`: 20 random cases, `pin00` to `pin19`, and `gtdb` |
| `trees.tsv.gz` | `case, node_index, parent_index, name, branch_length`: each case's tree, a name-holder above every tip, its nodes in index order; the root's parent and length and internal nodes' names are empty. Siblings ascend left to right |
| `taxonomy.tsv.gz` | `case, feature_id`, then the eight rank columns, empty for NULL |
| `pins.tsv.gz` | `case, feature_id`, then the eight rank columns: the pins, each a tip's |
| `expected_labels.tsv.gz` | `case, node_index, label`: each labeled internal node's final label, as tax2tree writes it, numbers taken off |
| `expected_lineages.tsv.gz` | `case, feature_id`, then the eight rank columns: every tip's lineage, bare names, numbers taken off, empty where tax2tree writes `x__` |
| `numbered.tsv.gz` | `case, node_index, rank, name`: each name `make_names_unique` numbered, as the final label holds it without its number, by node, then rank |
| `provenance.txt` | the tax2tree commit, the scikit-bio, numpy and Python versions, what each stage did, the pins left out and the draws rejected with the difference each hit, and the command |

The random cases are drawn as `data/tax2tree/correct/`'s are, then a name-holder is spliced above
every tip, as tax2tree's `--add-nameholder` does: a node with a zero-length edge, so that each pin
goes on a parent of its tip's own. About a third of the tips with a lineage are pinned to it,
extended to the species where it stops short with names the taxonomy lacks (`L5p0`, `L5x3_A p0`),
each under one parent, so the pins are compatible with the taxonomy. A pin is left out when its path
disagrees with it, which tax2tree's injection does not check (difference 19), or has no label,
where tax2tree injects nothing (difference 23).

`gtdb` is the hand-built correction case with a clade of two Bacillus genomes whose taxonomy stops
at the genus. They are pinned to Bacillus pumilus, which the taxonomy lacks: it is put on each
genome's name-holder, below Bacillaceae's genus, and promotion moves it up to their clade. A
B. subtilis genome and a Methanobrevibacter one are pinned to lineages their paths already hold.

## Regenerating

From the repository root, with a clean tax2tree checkout:

```bash
conda run -n miint-beta-oracle python -I test/scripts/gen_tax2tree_assign_names_oracle.py \
    --tax2tree PATH_TO_TAX2TREE_CHECKOUT
```

The same script writes `data/tax2tree/assign_names/`, `data/tax2tree/decorate/` and
`data/tax2tree/correct/`. The output is deterministic for the tax2tree commit and the scikit-bio,
numpy and Python versions `provenance.txt` records: running it again with those leaves
`git diff data/tax2tree` empty. tax2tree is never a build- or test-time dependency.
