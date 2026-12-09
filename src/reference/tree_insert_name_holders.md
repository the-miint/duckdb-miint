### Name-holders

<!-- manual:url /phylogeny/#name-holders -->
<!-- manual:description -->
Put an unnamed, zero-length node above every tip of a tree, so a taxon that one tip holds has a node to be named on.

[Taxonomy decoration](taxonomy.md#decorate-with-a-taxonomy) names internal nodes only, since a tip's name is its id. A taxon that one tip holds, such as a strain or a species of one genome, then has no node of its own. A name-holder is that node. This is tax2tree's `--add-nameholder` step, as a function you apply to the tree before decorating it.

**Function signature**:

`tree_insert_name_holders(tree_table)`

<!-- manual:example -->
```sql
CREATE TABLE backbone AS SELECT * FROM read_newick('backbone.nwk');
SELECT * FROM tree_insert_name_holders('backbone');
```

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema (requires `node_index` and `parent_index`; `name`, `branch_length`, `edge_id` optional), with `name` VARCHAR, BIGINT or UUID and an optional `label` (VARCHAR) column (see "Tree tables" under [Newick](reading.md#newick)).

**Output schema:** Same as [`read_newick`](reading.md#newick) (without filepath), reindexed 0-based: `node_index`, `name` (in the tree's type), `branch_length`, `edge_id`, `parent_index`, `is_tip`, and `label` last when the tree has one. A VARCHAR tree's NULL names and a NaN `branch_length` come back as "Tree tables" under [Newick](reading.md#newick) says.

**Behavior / semantics:**

- Every tip gets a holder: a new internal node with branch length `0`, a NULL `edge_id`, no name (`''` in a VARCHAR tree, NULL in a BIGINT or UUID tree) and a NULL `label`, whose one child is the tip.
- The holder takes the tip's place among its parent's children, so sibling order is unchanged. tax2tree appends the holder after the parent's other children, which reorders them, and with them decoration's tie-breaks and the Newick child order.
- The tip keeps its name, branch length, `edge_id` and `label`, so every path length is unchanged. A placement on the tip's edge, made on the tree before holders were added, still finds the edge by its `edge_id` and lands below the holder, where it takes the holder's name.
- The input's nodes keep their order and each holder is numbered right after its tip, so a tree numbered in postorder, as `read_newick` numbers it, stays numbered in postorder.
- Every tip gets a holder, whatever is above it: calling the function twice gives each tip two. A one-node tree gets a holder as its root.

**Where it fits.** Decorating a tree with placements takes these steps, each a function over a tree table:

1. [Reroot](#reroot) the tree (optional).
2. Insert name-holders (optional).
3. [Decorate](taxonomy.md#decorate-with-a-taxonomy) the tree with `tree_decorate`.
4. Resolve the placements into the decorated tree with [`tree_resolve_placement`](#resolve-placements).
5. [Promote to multifurcation](#promote-to-multifurcation), so the fragments placed on a named node's edge take its name.
6. Read each tip's lineage with [`tree_lineages`](taxonomy.md#lineages-from-a-labeled-tree).

**A tree with name-holders has single-child nodes and NULL edge ids.** Some functions refuse a node with one child, such as [`phylo_independent_contrasts`](#independent-contrasts-pic), [`phylo_ancestral_states`](#ancestral-states-brownian-motion) and krepp's index build and placement, and each says so in its error. krepp also refuses `{N}` edge numbers on only some nodes. Build the krepp index and place reads on the tree without holders; the placements still address the tree's edges once it has name-holders.

**Examples:**
```sql
-- Decorate down to strains: each strain is named on its tip's holder.
CREATE TABLE held AS SELECT * FROM tree_insert_name_holders('backbone');
SELECT * FROM tree_decorate('held', 'taxonomy');

-- Write the tree with name-holders out.
COPY (SELECT * FROM tree_insert_name_holders('backbone')) TO 'held.nwk' (FORMAT NEWICK);
```

**Error conditions:**

- `tree_table` is NULL, does not exist, or names a common table expression.
- `tree_table` is missing the required `node_index` or `parent_index` column.
- The tree's `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR; or either has changed type since the query was planned (a view under a prepared statement), when the tree is read.
- The tree has no rows, or its rows are not one rooted tree (two roots, a parent that is no row's `node_index`, a cycle).
