### Promote to multifurcation

<!-- manual:url /phylogeny/#promote-to-multifurcation -->
<!-- manual:description -->
Move a node's taxonomy label up past the fragments placed on its edge, so they take its name (tax2tree's promote_to_multifurcation).

Placements are resolved into a tree after it is decorated (see [Name-holders](#name-holders), "Where it fits"). The fragments placed on the edge above a named node then sit beside it, under the unnamed nodes [`tree_resolve_placement`](#resolve-placements) creates, and their lineages miss its name. This function moves the name up to them.

**Function signature**:

`tree_promote_to_multifurcation(tree_table, fragments_table, ignore_missing := false)`

<!-- manual:example -->
```sql
CREATE TABLE placed AS SELECT * FROM tree_resolve_placement('decorated', 'placements');
SELECT * FROM tree_promote_to_multifurcation('placed', 'placements');
```

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema, with `node_index`, `parent_index` and `name` (VARCHAR, BIGINT or UUID: a tip's name is its id), and optional `branch_length`, `edge_id` and `label` (VARCHAR) columns (see "Tree tables" under [Newick](reading.md#newick)).
- `fragments_table` (VARCHAR): Name of a table or view with a `fragment_id` column (VARCHAR, BIGINT or UUID) naming the tips that are fragments, so the placements relation can be passed as it is. Ids match tip names by their text, whatever the two types: a BIGINT `101` names the VARCHAR tip `'101'`. NULL ids are skipped, and an id on several rows counts once.
- `ignore_missing` (BOOLEAN, default `false`): Skip fragment ids that are no tip's name instead of failing.

**Output schema:** Every row of the tree, with its own `node_index`: `node_index`, `name` (in the tree's type), `branch_length`, `edge_id`, `parent_index`, `is_tip`, and `label` last when the tree has one. Only labels move; a VARCHAR tree's NULL names and a NaN `branch_length` come back as "Tree tables" under [Newick](reading.md#newick) says.

**Behavior / semantics:**

- Labels are read from the `label` column when the tree has one, and otherwise from a VARCHAR tree's internal names, where `read_newick` puts a Newick file's internal labels. A BIGINT or UUID tree without `label` has no labels and comes back as it was. A tip's label is never read or moved.
- Nodes are visited in postorder, a node's children by ascending `node_index`. A node's label moves to its parent when the node is internal and labeled, the parent has no label (NULL or `''`) and exactly two children, and the other child holds only fragments: it is a fragment, or every tip below it is one.
- The node a label leaves has none: NULL in `label`, `''` in a VARCHAR tree's names.
- A moved label can move again when its new node is visited, so it climbs a chain of placements on one edge, and every fragment placed on the edge above a named node takes the name. It stops at a node whose other child holds a tip of the backbone, so no backbone tip takes a name it was not decorated with.
- The walk moves labels as it goes: of two labeled siblings that could each move into their unlabeled parent, the one with the lower `node_index` moves, and blocks the other. tax2tree's walk depends on order in the same way, but takes children in its own tree's child order, which need not be `node_index` order.

**Differences from tax2tree.** Every internal label is read strictly, as [`tree_lineages`](taxonomy.md#lineages-from-a-labeled-tree) reads it, before any label moves: one it cannot read (a support value such as `95`, a word such as `gamma`, a rank left out between two named ones) is an error naming the node, where tax2tree skips a name that does not start with a rank letter and moves one that does. A fragment id that is no tip's name is an error unless `ignore_missing := true`, where tax2tree ignores it.

**Examples:**
```sql
-- Placements made on the backbone, resolved into its decorated tree, then promoted.
CREATE TABLE decorated AS SELECT * FROM tree_decorate('backbone', 'taxonomy');
CREATE TABLE placed AS SELECT * FROM tree_resolve_placement('decorated', 'placements');
CREATE TABLE promoted AS SELECT * FROM tree_promote_to_multifurcation('placed', 'placements');

-- Each fragment's lineage, now with the names of the node it was placed above.
SELECT * FROM tree_lineages('promoted');

-- Resolved from a filtered view but promoted with every placement: the fragments the filter
-- dropped are no tips, and ignore_missing skips them.
CREATE VIEW confident_placements AS SELECT * FROM placements WHERE like_weight_ratio > 0.8;
CREATE TABLE placed_confident AS SELECT * FROM tree_resolve_placement('decorated', 'confident_placements');
SELECT * FROM tree_promote_to_multifurcation('placed_confident', 'placements', ignore_missing := true);
```

**Error conditions:**

- `tree_table` or `fragments_table` is NULL, does not exist, or names a common table expression; `fragments_table` is the tree.
- The tree is missing `node_index`, `parent_index` or `name`, its `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR; or a column has changed type since the query was planned (a view under a prepared statement), when the tree is read.
- `fragments_table` has no `fragment_id` column, or it is not VARCHAR, BIGINT or UUID; or it has changed type since the query was planned, when the fragments are read.
- A tip has a NULL or empty name, or a name on more than one tip.
- A fragment id is no tip's name, unless `ignore_missing := true`; the error names the first few.
- An internal node's label cannot be read (see "Differences from tax2tree").
- The tree's rows are not one rooted tree (no rows, a NULL or repeated `node_index`, a parent that is no row's `node_index`, two roots, a cycle).
