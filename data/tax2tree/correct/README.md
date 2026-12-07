# tax2tree correction parity fixture

Fixtures for `test/cpp/test_TaxonomyDecoratorParity.cpp`, which checks that `CorrectDecoration`
(`src/TaxonomyDecorator.cpp`), run after `Decorate` with recovery on, labels every internal node
as tax2tree's stages after promotion do (`recover_from_polyphyletic_sibling`, `correct_decorated`,
`make_names_unique`, `correct_species_binomial`), that `EmitLineages` then gives every tip
tax2tree's lineage (`pull_consensus_strings`), and that the same names are numbered. tax2tree
numbers a name with the node's id and miint with 1, 2, ... in preorder, so the labels and lineages
here have tax2tree's numbers taken off, and the test takes miint's off. That test's header numbers
the differences between miint and tax2tree; a draw that hits one is left out, and
`provenance.txt` counts them by those numbers.

## Files

Each table is gzip-compressed tab-separated text with a header line, and every row but those of
`cases.tsv.gz` starts with its case.

| File | Contents |
|---|---|
| `cases.tsv.gz` | `case, min_count`: 20 random cases, `cor00` to `cor19`, and `gtdb` |
| `trees.tsv.gz` | `case, node_index, parent_index, name, branch_length`: each case's tree, its nodes in index order; the root's parent and length and internal nodes' names are empty. Siblings ascend left to right |
| `taxonomy.tsv.gz` | `case, feature_id`, then the eight rank columns, empty for NULL |
| `expected_labels.tsv.gz` | `case, node_index, label`: each labeled internal node's final label, as tax2tree writes it, numbers taken off |
| `expected_lineages.tsv.gz` | `case, feature_id`, then the eight rank columns: every tip's lineage, bare names, numbers taken off, empty where tax2tree writes `x__` |
| `numbered.tsv.gz` | `case, node_index, rank, name`: each name `make_names_unique` numbered, as the final label holds it without its number, by node, then rank |
| `provenance.txt` | the tax2tree commit, the scikit-bio, numpy and Python versions, what each stage did, the draws rejected and the differences each hit, and the command |

Each random tree joins two random halves under an unlabeled root, each half with its own domain
and names (`L...` and `R...`). The names have no underscore, except that families and genera come in
threes, a base and its `_A` and `_B` forms, so that recovery and binomial correction act; each
species is a binomial of its genus. Every edge has a length.

`gtdb` is GTDB-shaped: Bacillaceae's clade recovers the nearer of two polyphyletic forms of its
family, Bacillaceae_G, which is then numbered on both nodes that hold it; a B. cereus clade inside
Bacillus_A's becomes `Bacillus_A cereus`; and a Lactobacillus clade placed under Bacillales loses its
label to correction. One genome carries no taxonomy.

## Regenerating

From the repository root, with a clean tax2tree checkout:

```bash
conda run -n miint-beta-oracle python -I test/scripts/gen_tax2tree_assign_names_oracle.py \
    --tax2tree PATH_TO_TAX2TREE_CHECKOUT
```

The same script writes `data/tax2tree/assign_names/` and `data/tax2tree/decorate/`. The output is
deterministic for the tax2tree commit and the scikit-bio, numpy and Python versions
`provenance.txt` records: running it again with those leaves `git diff data/tax2tree` empty. The
Python version matters here: since 3.12, Python's `sum` of floats is compensated, which is how
scikit-bio's path lengths, and so recovery's ties, are summed. tax2tree is never a build- or
test-time dependency.
