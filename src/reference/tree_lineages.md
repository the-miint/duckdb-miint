### Lineages from a labeled tree

<!-- manual:url /taxonomy/#lineages-from-a-labeled-tree -->
<!-- manual:description -->
Each tip's lineage, in the shared lineage schema's eight rank columns, read from the taxonomy labels on the internal nodes above it.

A decorated tree carries its taxonomy as labels on internal nodes (`f__Bacillaceae; g__Bacillus`), and each tip's lineage is every name on its path from the root. This function reads those labels and returns one lineage per tip, in the [shared lineage schema](#look-up-lineages-online-read_ncbi_lineage), so it can be joined, written or checked as any taxonomy can. It reads any labeled tree, such as [`tree_decorate`](#decorate-with-a-taxonomy)'s output, a tree after [`tree_resolve_placement`](phylogeny.md#resolve-placements) and [`tree_promote_to_multifurcation`](phylogeny.md#promote-to-multifurcation), and a tree labeled by another tool, such as tax2tree, read with [`read_newick`](reading.md#newick). It takes no taxonomy: a lineage has only the names its path's labels give.

**Function signature**:

`tree_lineages(tree_table, allow_repeated_ranks := false)`

<!-- manual:example -->
```sql
CREATE TABLE decorated AS SELECT * FROM tree_decorate('backbone', 'taxonomy');
SELECT * FROM tree_lineages('decorated');
```

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema (requires `node_index`, `parent_index` and `name`), with `name` VARCHAR, BIGINT or UUID and an optional `label` (VARCHAR) column (see "Tree tables" under [Newick](reading.md#newick)). A tip's name is its id. An internal node's label is read from `label` when the tree has that column, and otherwise from a VARCHAR tree's `name`, which is where `read_newick` puts it; a BIGINT or UUID tree without `label` has no labels. A tip's label is never read.
- `allow_repeated_ranks` (BOOLEAN, default `false`): When a rank is named twice on a tip's path, take the shallower name, as tax2tree does, instead of failing. NULL is the default.

**Output schema:** One row per tip, by ascending `node_index`: `feature_id` (the tree's `name` type, the tip's name), then `domain`, `phylum`, `class`, `"order"`, `family`, `genus`, `species` and `strain` (VARCHAR): the bare name some label on the tip's path gives at that rank, NULL where none does.

**Labels.** A label is components separated by `;`, each trimmed of whitespace and written as a rank's letter, two underscores and a name: `d`, `p`, `c`, `o`, `f`, `g`, `s` and `t`, or `k` for the domain, as trees labeled with kingdoms have it. Components are read by their letter, so their order does not matter. The ranks a label names are contiguous, as decoration writes them: a component with an empty name (`s__`) is no name when the label names no deeper rank, as in Greengenes' `g__; s__`, and a gap otherwise. An empty or NULL label is no label.

**A rank named twice.** Decoration never names a rank twice on a path, but another tool's labels can, and which name the tips below belong to is then a guess. So it is an error, even when the two names are equal, unless `allow_repeated_ranks := true`.

**Examples:**
```sql
-- A tree labeled by tax2tree, read from its Newick file.
CREATE TABLE labeled AS SELECT * FROM read_newick('tax2tree_decorated.nwk');
SELECT * FROM tree_lineages('labeled');

-- Keep the lineages as a taxonomy, which tree_decorate and taxonomy_violations take.
COPY (SELECT * FROM tree_lineages('decorated')) TO 'lineages.parquet';
```

**Error conditions:**

- `tree_table` is NULL, does not exist, or names a common table expression.
- `tree_table` is missing the required `node_index`, `parent_index` or `name` column; its `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR; or either has changed type since the query was planned (a view under a prepared statement), when the tree is read.
- The tree has no rows, or its rows are not one rooted tree (two roots, a parent that is no row's `node_index`, a cycle, a NULL `node_index`).
- A tip has a NULL or empty name, or a tip name is on two tips.
- An internal node's label cannot be read: a component that is not a rank letter, two underscores and a name (a support value such as `95`), an unknown letter, a name starting with whitespace or with a rank prefix of its own (`c__c__A`), a rank given twice in one label, or a gap (`p__P; o__O`, `p__P; c__; o__O`). The error names the node and the label.
- A rank is named twice on a tip's path, unless `allow_repeated_ranks := true`. The error names the tip, the rank, and both names and their nodes.
