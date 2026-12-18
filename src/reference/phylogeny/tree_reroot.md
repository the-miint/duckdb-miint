### Reroot

<!-- manual:summary -->
Root a tree on the edge a set of tips chooses: above their lowest common ancestor, or, when that is the root, above the other tips'.

[Taxonomy decoration](taxonomy.md#decorate-with-a-taxonomy) names a tree's clades, and which groups of tips are clades depends on where the tree is rooted. A tree inferred without a root is written with an arbitrary one. This function roots it where you choose, on the edge above a set of tips, such as an outgroup or one domain's genomes. It is tax2tree's `reroot` step, as a function you apply to the tree before decorating it.

**Function signature**:

`tree_reroot(tree_table, tips_table, allow_nonmonophyletic := false, ignore_missing := false)`

<!-- manual:example -->
```sql
CREATE TABLE backbone AS SELECT * FROM read_newick('backbone.nwk');
CREATE TABLE archaea AS SELECT feature_id AS name FROM taxonomy WHERE domain = 'Archaea';
SELECT * FROM tree_reroot('backbone', 'archaea');
```

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema (requires `node_index` and `parent_index`; `name`, `branch_length`, `edge_id` optional), with `name` VARCHAR, BIGINT or UUID and an optional `label` (VARCHAR) column (see "Tree tables" under [Newick](reading.md#newick)).
- `tips_table` (VARCHAR): Name of a table or view with a `name` column (VARCHAR, BIGINT or UUID) naming the tips that choose the edge. Names match tip names by their text, whatever the two types: a BIGINT `101` names the VARCHAR tip `'101'`. NULL names are skipped, and a name on several rows counts once.
- `allow_nonmonophyletic` (BOOLEAN, default `false`): Root on the chosen edge even when the tips will not be one clade of the rerooted tree, instead of failing.
- `ignore_missing` (BOOLEAN, default `false`): Skip names that are no tip's name instead of failing.

**Output schema:** Same as [`read_newick`](reading.md#newick) (without filepath), reindexed 0-based: `node_index`, `name` (in the tree's type), `branch_length`, `edge_id`, `parent_index`, `is_tip`, and `label` last when the tree has one. A VARCHAR tree's NULL names and a NaN `branch_length` come back as "Tree tables" under [Newick](reading.md#newick) says.

**Behavior / semantics:**

- **The edge.** The new root goes on the edge above the tips' lowest common ancestor (LCA). When that LCA is the root, it goes on the edge above the LCA of every other tip instead. That is the same edge whenever the tips are a clade of the unrooted tree, such as an outgroup the current root happens to split. "The root" here is the LCA of every tip: a node with one child above it, which no path between tips crosses, is dropped.
- **Monophyly.** The tips on the chosen side of the edge must be exactly the named tips. If they are not, the function fails and names the foreign tips (tips on that side that `tips_table` does not name) and the stray tips (named tips on the other side). With `allow_nonmonophyletic := true` it roots on the edge anyway.
- **The new root** halves the edge. It has no name (`''` in a VARCHAR tree, NULL in a BIGINT or UUID tree), a NULL `branch_length` and a NULL `label`. The lower half keeps the edge's `edge_id`; a NULL length stays NULL on both halves.
- **The path** from the edge's upper end up to the old root is reversed. Each edge on it keeps its length and `edge_id`, which move to the node at its new child end. Names and labels stay on nodes, and each node on the path now spans other tips, so it loses its name and its `label`. That includes a node with one child directly above the tips' LCA, such as a name-holder above a named tip, so reroot before inserting name-holders. No node off the path loses its name or `label`.
- **The old root**, left with one child, is spliced out: that child keeps its `edge_id` and takes the two lengths summed, a NULL one counted as 0 unless both are NULL. An old root with three or more children stays. Every other node with one child stays, name-holders included.
- **Edge ids.** When every node from the root down has an `edge_id` (the dropped nodes above it do not count), the upper half of the split edge gets the largest `edge_id` plus 1 and the new root the largest plus 2, so a backbone numbered on every node stays so, as krepp needs: it takes `{N}` on every node or on none. The number of an edge the splice or the drop removes is not used again. When any other node has no `edge_id`, the new ones are NULL.
- **What stays the same.** The tree's unrooted splits are unchanged, and so is the length of every path between two tips, unless exactly one of the old root's two edges has no length: the splice counts that one as 0, so a path across it, which had no length, can get one.
- **Numbering.** The input's nodes keep their order, renumbered densely without the removed ones, and the new root is last. On an input numbered in postorder, as `read_newick` numbers it, each node on the reversed path is numbered before the node now below it, so the output is not.

**Reroot before placing.** A placement names an edge by its `edge_id` and a position along it, and rerooting changes edges: it halves one, and joins the old root's two edges into one, which keeps only one of their `edge_id`s. Build the krepp index and place reads on the rerooted tree.

**Where it fits.** Rerooting is the first, optional, step of decorating a tree with placements (see [Name-holders](#name-holders), "Where it fits").

**Differences from tax2tree.**

- Names stay on nodes, and the nodes on the reversed path lose theirs; tax2tree's source moves names with edges.
- A split edge with no length has none on either half; tax2tree reads a missing length as 0, so both halves get 0.
- Only the old root is spliced out; tax2tree removes every node with one child, name-holders included.
- New edge ids only on a tree numbered on every node; tax2tree reads a missing edge id as 0 and numbers only the new root.
- When the tips' LCA is the root, the other tips' LCA chooses the edge; tax2tree fails. Its command line's `--out-of-target`, as its source reads, first roots on up to ten tips of the root's largest clade.
- Tips that would not be a clade are an error unless `allow_nonmonophyletic := true`, and a name that is no tip's is an error unless `ignore_missing := true`; tax2tree roots there, and drops the name, without saying so.

**Examples:**
```sql
-- Root the backbone on its archaea, then decorate it.
CREATE TABLE rooted AS SELECT * FROM tree_reroot('backbone', 'archaea');
SELECT * FROM tree_decorate('rooted', 'taxonomy');

-- Index the rerooted backbone with krepp; reads placed on it address its edges.
SELECT * FROM krepp_index_create('references', 'rooted.krepp', tree_table := 'rooted');

-- An outgroup given by name. Names the tree does not have are skipped.
CREATE TABLE outgroup AS SELECT * FROM (VALUES ('G000005825'), ('G000006155'), ('G999999999')) AS t(name);
SELECT * FROM tree_reroot('backbone', 'outgroup', ignore_missing := true);
```

**Error conditions:**

- `tree_table` or `tips_table` is NULL, does not exist, or names a common table expression; `tips_table` is the tree.
- `tree_table` is missing the required `node_index` or `parent_index` column; its `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR; or either has changed type since the query was planned (a view under a prepared statement), when the tree is read.
- `tips_table` has no `name` column, or it is not VARCHAR, BIGINT or UUID; or it has changed type since the query was planned, when the tips are read.
- The tree has no rows, or its rows are not one rooted tree (two roots, a parent that is no row's `node_index`, a cycle).
- A name in `tips_table` is no tip's name, unless `ignore_missing := true`; the error names the first few. No name matches a tip.
- A tip has a NULL or empty name, or a tip name is on two tips.
- Every tip is named, or the named tips and the other tips both have the root as their LCA: no edge divides them.
- The named tips would not be a clade of the rerooted tree, unless `allow_nonmonophyletic := true`.
- The tree is numbered on every node and its largest `edge_id` is within 2 of BIGINT's maximum, leaving no room for the two new ids.
