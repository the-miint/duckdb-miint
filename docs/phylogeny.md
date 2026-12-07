# Phylogeny

Methods for estimating and operating on phylogenies.

## Table of Contents

- [Shear (subset to tips)](#shear-subset-to-tips) - Prune a tree down to a set of tips.
- [Resolve multifurcations](#resolve-multifurcations) - Resolve polytomies into a strictly bifurcating tree.
- [Reroot](#reroot) - Root a tree on the edge above a set of tips, for taxonomy decoration.
- [Name-holders](#name-holders) - Put an unnamed, zero-length node above every tip, for taxonomy decoration.
- [Decorate with a taxonomy](#decorate-with-a-taxonomy) - Label a tree's internal nodes with the taxonomy names of the tips below them (tax2tree's decorate).
- [Decoration diagnostics](#decoration-diagnostics) - What decorating a tree passed over or changed, one row per event.
- [Decoration scores](#decoration-scores) - The node each name was placed on, with its F-measure.
- [Lineages from a labeled tree](#lineages-from-a-labeled-tree) - Each tip's lineage from the taxonomy labels above it.
- [Nearest target tip](#nearest-target-tip) - For each query tip, the nearest of a set of target tips by path length, per group, with exact ties.
- [Node depths](#node-depths) - Every node's depth and distance from the root.
- [Lowest common ancestor](#lowest-common-ancestor) - For pairs of tips, the lowest common ancestor and the path length between them.
- [Ancestors](#ancestors) - Every node's ancestors as rows, with edges and distance, for lineage questions as joins.
- [Phylogenetic placement (krepp)](#phylogenetic-placement-krepp) - Place query sequences onto a backbone phylogeny with krepp.
- [Build a krepp index](#build-a-krepp-index) - Build the index `place_krepp` reads, from relations.
- [Resolve placements](#resolve-placements) - Fully resolve sequence placements against a backbone.
- [Promote to multifurcation](#promote-to-multifurcation) - Move a node's taxonomy label up past the fragments placed on its edge.
- [FastTree](#fasttree) - Estimate a phylogeny from a MSA with FastTree.
- [Independent contrasts (PIC)](#independent-contrasts-pic) - Felsenstein (1985) phylogenetic independent contrasts.
- [Ancestral states (Brownian motion)](#ancestral-states-brownian-motion) - Continuous ancestral state reconstruction under Brownian motion.
- [Ancestral parsimony (Sankoff)](#ancestral-parsimony-sankoff) - Discrete ancestral states by Fitch/Sankoff parsimony.
- [Ancestral maximum likelihood (Mk)](#ancestral-maximum-likelihood-mk) - Discrete ancestral states by Mk maximum likelihood.

### Shear (subset to tips)

Subset ("shear" / prune) a tree down to a specified set of tips. This is the operation you want when a large reference phylogeny is persisted (e.g. in Parquet via `COPY ... (FORMAT NEWICK)`) and you need to restrict it to the tips relevant to one analysis.

**Function signature**:

`shear_tree(tree_table, tips_table, collapse := true, ignore_missing := false)`

```sql
-- Persisted reference tree in Parquet, and the tips this analysis cares about.
CREATE TABLE ref_tree AS SELECT * FROM 'reference_tree.parquet';
CREATE TABLE keep AS SELECT feature_id AS name FROM my_feature_table;

-- Standard shear: collapse single-child ancestors, preserve distances.
SELECT * FROM shear_tree('ref_tree', 'keep');
```

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema (`node_index`, `parent_index`, `name`, `branch_length`, `edge_id`), with `name` VARCHAR, BIGINT or UUID and an optional `label` (VARCHAR) column (see "Tree tables" under [Newick](reading.md#newick)).
- `tips_table` (VARCHAR): Name of a table or view with a `name` column listing the tip names to keep. Passing the tips as a table (rather than a list literal) keeps the call practical when the kept set is large. Duplicate and `NULL` names are ignored. Tips are matched to the tree's names by their text, so `name` may have any type, whatever the tree's: BIGINT tips `1, 2` match a VARCHAR tree's `'1', '2'`, with no cast.
- `collapse` (BOOLEAN, default `true`): How to treat internal nodes left with a single child after pruning.
    - `true` — standard phylogenetic shear: remove single-descendant ancestors and **sum their branch lengths onto the surviving descendant edge**, so tip-to-tip distances are preserved. The lowest common ancestor (LCA) of the kept tips becomes the new root; nodes above it are dropped.
    - `false` — preserve every internal node that lies on a path to a kept tip, with original parent links and branch lengths unchanged (unifurcations retained).
- `ignore_missing` (BOOLEAN, default `false`): When `false`, a requested tip name not present as a tip in the tree is an error (the message lists the missing names). When `true`, absent names are skipped. Either way, if *no* requested tip matches, the call errors (a tree cannot be sheared to nothing).

**Output schema:** Same as [`read_newick`](reading.md#newick) (without filepath), reindexed 0-based:

- `node_index` (BIGINT), `name` (the tree's type: VARCHAR, BIGINT or UUID), `branch_length` (DOUBLE, nullable), `edge_id` (BIGINT, nullable), `parent_index` (BIGINT, nullable, NULL for root), `is_tip` (BOOLEAN), and `label` (VARCHAR, nullable) last when the tree has one.

The kept nodes keep their relative `node_index` order, so a tree in `read_newick`'s postorder numbering (see [Newick](reading.md#newick), "Node numbering") is sheared into a tree in postorder numbering.

For a VARCHAR tree without `label`, the schema is `UNION ALL`-compatible with `read_newick`. The result can be written straight back out with `COPY ... (FORMAT NEWICK)`, which writes a node's `label` where it has no `name` and refuses a node with both.

**Behavior / semantics:**

- Only **tip** names are matched — an internal node's name in `tips_table` is treated as missing.
- Every kept node keeps its `name` and `label`. A node that `collapse := true` removes takes its label with it, as it does its name; `collapse := false` keeps every label on the kept paths. An unnamed node's `name` is `''` in a VARCHAR tree and NULL in a BIGINT or UUID tree.
- Branch-length summation (collapse mode) treats an unspecified length (NaN → `NULL`) as `0`, but a collapsed chain that is *entirely* unspecified stays `NULL`, so topology-only trees (cladograms) round-trip as cladograms.
- A collapsed edge keeps the surviving (lower) node's `edge_id`; the `edge_id`s of merged intermediate nodes are dropped.
- The new root has no incoming edge, so its `branch_length` is `NULL`.
- Reads both `tree_table` and `tips_table` via a fresh connection (works with tables and views); single-threaded build.

**Examples:**
```sql
-- Keep every internal node on the retained paths instead.
SELECT * FROM shear_tree('ref_tree', 'keep', collapse := false);

-- Shear many trees against one shared tip list, tolerating tips absent from a
-- given tree.
SELECT * FROM shear_tree('ref_tree', 'keep', ignore_missing := true);

-- Write the sheared tree back out to Newick.
COPY (
    SELECT node_index, name, branch_length, edge_id, parent_index
    FROM shear_tree('ref_tree', 'keep')
) TO 'sheared.nwk' (FORMAT NEWICK);
```

**Error conditions:**

- `tree_table` or `tips_table` does not exist.
- `tree_table` missing required `node_index` / `parent_index` columns; `tips_table` missing required `name` column.
- The tree's `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR; or either has changed type since the query was planned (a view under a prepared statement), when the tree is read.
- A requested tip is not a tip in the tree and `ignore_missing := false`.
- No requested tip matches any tip in the tree.

**Performance note (large trees):** building and shearing a large tree is
allocation-bound — profiling a multi-million-node shear shows ~40% of the time
in the system allocator (many small allocations for node names, child lists, and
index maps). glibc's allocator is comparatively slow for this pattern. Because
miint runs inside a host process, the safe way to switch allocators is a
whole-process launch option rather than anything baked into the extension:
preload jemalloc so *every* allocation in the process uses it uniformly.

```bash
# Linux: ~30% faster on large tree build/shear in our benchmarks.
LD_PRELOAD=/usr/lib/x86_64-linux-gnu/libjemalloc.so.2 duckdb   # or python, etc.
```

This applies to any allocation-heavy miint workload (large `read_newick`
builds, `tree_resolve_placement`, QC), not just `shear_tree`. It does not reduce
peak memory materially — it is a speed optimization.

### Resolve multifurcations

Resolve every multifurcation (a node with more than two children — a "polytomy") in a tree into a series of bifurcations, producing a strictly bifurcating tree. This is the operation you want before running a method that requires a binary tree — notably [`phylo_independent_contrasts`](#independent-contrasts-pic) — on a tree that contains polytomies (e.g. an unrooted tree whose root is a trifurcation, as `phylogeny_fasttree` emits, or a tree flattened from a taxonomy).

**Function signature**:

`tree_resolve_multifurcations(tree_table)`

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema (requires `node_index` and `parent_index`; `name`, `branch_length`, `edge_id` optional), with `name` VARCHAR, BIGINT or UUID and an optional `label` (VARCHAR) column (see "Tree tables" under [Newick](reading.md#newick)).

**Output schema:** Same as [`read_newick`](reading.md#newick) (without filepath), reindexed 0-based: `node_index`, `name` (in the tree's type), `branch_length`, `edge_id`, `parent_index`, `is_tip`, and `label` last when the tree has one. For a VARCHAR tree without `label`, the schema is `UNION ALL`-compatible with `read_newick`. The result can be written back out with `COPY ... (FORMAT NEWICK)` (which writes a node's `label` where it has no `name` and refuses a node with both) and feeds directly into `phylo_independent_contrasts`. Original nodes keep their relative order and the new connector nodes are numbered after all of them, so when anything was resolved the output is **not** in `read_newick`'s postorder numbering.

**Behavior / semantics:**

- A node with `m ≥ 3` children `c0, c1, …, c(m-1)` (in `node_index` order) is resolved into a **deterministic left-comb**: the node keeps `c0` and a new internal node `N1`; `N1` keeps `c1` and `N2`; … ; `N(m-2)` keeps `c(m-2)` and `c(m-1)`. This inserts `m-2` new internal nodes.
- New connector nodes are **unnamed** (`''` in a VARCHAR tree, NULL in a BIGINT or UUID tree), have **branch length `0`**, no `edge_id` and no `label`. Because the connectors are zero-length, the original edge lengths and all root-to-tip distances are unchanged. Every original node keeps its `name` and `label`.
- Nodes with two or fewer children are left untouched. **Single-child unifurcations are not collapsed** — that is a different operation; use [`shear_tree`](#shear-subset-to-tips) with `collapse := true` for that.
- A multifurcating root is resolved as well.
- Child order follows `node_index` (the canonical order `read_newick` assigns, encoding the original Newick left-to-right order); the reader sorts input rows by `node_index`, so the result is reproducible regardless of how the tree relation is physically stored.

**Important — the resolution is statistically arbitrary.** A polytomy carries no information about the order in which its lineages diverged, so any bifurcating resolution is as valid as any other. When the resolved tree feeds a downstream analysis such as independent contrasts, each artificially-created dichotomy contributes a contrast that is not real independent information; the effective degrees of freedom should be reduced accordingly. Resolving is a pragmatic step to satisfy a binary-tree requirement, not a reconstruction of unknown branching order.

**Examples:**
```sql
-- A tree with a trifurcating (unrooted) root, e.g. from phylogeny_fasttree.
CREATE TABLE ref_tree AS SELECT * FROM read_newick('unrooted.nwk');

-- Resolve polytomies into bifurcations (zero-length connectors).
SELECT * FROM tree_resolve_multifurcations('ref_tree');

-- Prep a tree for PIC: resolve, persist, then run independent contrasts.
CREATE TABLE binary_tree AS SELECT * FROM tree_resolve_multifurcations('ref_tree');
SELECT * FROM phylo_independent_contrasts('binary_tree', 'traits');

-- Write the resolved tree back out.
COPY (
    SELECT node_index, name, branch_length, edge_id, parent_index
    FROM tree_resolve_multifurcations('ref_tree')
) TO 'binary.nwk' (FORMAT NEWICK);
```

**Error conditions:**

- `tree_table` does not exist.
- `tree_table` missing required `node_index` / `parent_index` columns.
- The tree's `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR; or either has changed type since the query was planned (a view under a prepared statement), when the tree is read.

<!-- BEGIN REFERENCE: tree_reroot -->
### Reroot

Root a tree on the edge a set of tips chooses: above their lowest common ancestor, or, when that is the root, above the other tips'.

[Taxonomy decoration](#decorate-with-a-taxonomy) names a tree's clades, and which groups of tips are clades depends on where the tree is rooted. A tree inferred without a root is written with an arbitrary one. This function roots it where you choose, on the edge above a set of tips, such as an outgroup or one domain's genomes. It is tax2tree's `reroot` step, as a function you apply to the tree before decorating it.

**Function signature**:

`tree_reroot(tree_table, tips_table, allow_nonmonophyletic := false, ignore_missing := false)`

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

- Names stay on nodes, and the nodes on the reversed path lose theirs; tax2tree moves names with edges.
- A split edge with no length has none on either half; tax2tree gives the upper half 0.
- Only the old root is spliced out; tax2tree removes every node with one child, name-holders included.
- New edge ids only on a tree numbered on every node; tax2tree numbers every node without one.
- When the tips' LCA is the root, the other tips' LCA chooses the edge; tax2tree fails. Its command line's `--out-of-target` first roots on up to ten tips of the root's largest clade.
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
<!-- END REFERENCE: tree_reroot -->

<!-- BEGIN REFERENCE: tree_insert_name_holders -->
### Name-holders

Put an unnamed, zero-length node above every tip of a tree, so a taxon that one tip holds has a node to be named on.

[Taxonomy decoration](#decorate-with-a-taxonomy) names internal nodes only, since a tip's name is its id. A taxon that one tip holds, such as a strain or a species of one genome, then has no node of its own. A name-holder is that node. This is tax2tree's `--add-nameholder` step, as a function you apply to the tree before decorating it.

**Function signature**:

`tree_insert_name_holders(tree_table)`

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
3. [Decorate](#decorate-with-a-taxonomy) the tree with `tree_decorate`.
4. Resolve the placements into the decorated tree with [`tree_resolve_placement`](#resolve-placements).
5. [Promote to multifurcation](#promote-to-multifurcation), so the fragments placed on a named node's edge take its name.
6. Read each tip's lineage with [`tree_lineages`](#lineages-from-a-labeled-tree).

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
<!-- END REFERENCE: tree_insert_name_holders -->

<!-- BEGIN REFERENCE: tree_decorate -->
### Decorate with a taxonomy

Label a tree's internal nodes with the taxonomy names of the tips below them, as tax2tree's decorate does, and return the tree.

Taxonomy decoration names a tree's clades from its tips' lineages. Each name goes on the node that best holds the tips carrying it, the ranks between a node's names and its named ancestor's are filled from the taxonomy, and the labels are then checked and corrected against the taxonomy. It is tax2tree's `decorate`, with the differences listed below. Read each tip's lineage from the result with [`tree_lineages`](#lineages-from-a-labeled-tree), see what the run passed over or changed with [`tree_decorate_diagnostics`](#decoration-diagnostics), and see the score each name was placed with using [`tree_decorate_scores`](#decoration-scores).

**Function signature**:

`tree_decorate(tree_table, taxonomy_table, min_count := 2, bad_name_tokens := NULL, recover_polyphyletic := false, correct_binomials := true, unique_names := true)`

```sql
CREATE TABLE backbone AS SELECT * FROM read_newick('backbone.nwk');
CREATE TABLE taxonomy AS
SELECT column0 AS feature_id, unnest(parse_lineage(column1))
FROM read_csv('taxonomy.tsv', delim = '\t', header = false);
SELECT node_index, label FROM tree_decorate('backbone', 'taxonomy') WHERE label IS NOT NULL;
```

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema (requires `node_index`, `parent_index` and `name`; `branch_length`, `edge_id` optional), with `name` VARCHAR, BIGINT or UUID and an optional `label` (VARCHAR) column (see "Tree tables" under [Newick](reading.md#newick)). A tip's name is its id, matched against the taxonomy's `feature_id`. Internal nodes' names and labels are discarded, and reported.
- `taxonomy_table` (VARCHAR): Name of a table or view with `feature_id` and the [shared lineage schema](insdc_ncbi.md#look-up-lineages-online-read_ncbi_lineage)'s eight rank columns (`domain`, `phylum`, `class`, `"order"`, `family`, `genus`, `species`, `strain`), in any order and any case; other columns are ignored. The rank columns are VARCHAR, bare names (`Bacillus`, not `g__Bacillus`), NULL where the lineage stops. [`parse_lineage`](insdc_ncbi.md#parse-lineage-strings-parse_lineage) turns lineage strings into these columns, as the example does. A VARCHAR tree takes a `feature_id` of VARCHAR, BIGINT or UUID, matched by its text; a BIGINT or UUID tree takes only its own type. A CTE cannot be named: use a view or a TEMP table (see [passing relations by name](table_of_contents.md#passing-relations-by-name)).
- `min_count` (INTEGER, default `2`, at least `1`): The fewest of a name's tips a node must hold to be named with it, as tax2tree's `--min-count`. The strain rank always uses 1, so a strain can be named on its tip's [name-holder](#name-holders).
- `bad_name_tokens` (VARCHAR[], default NULL): A name containing one of these, ignoring ASCII case, is no name: it and every rank below it are dropped from its lineage. NULL gives the default list, tax2tree's eight (`environmental sample`, `uncultured`, `UNNAMEABLE`, `unclassified`, `unidentified`, `cluster`, `isolate`, `environmental samples`), then `incertae sedis` and `incertae_sedis`. A list replaces the defaults, and `[]` turns the rule off. The list is yours to choose: `cluster` and `isolate` also match real names, such as RDP's `Clostridium cluster XIVa`, and drop every rank below them.
- `recover_polyphyletic` (BOOLEAN, default `false`): Let a name take a polyphyletic form of itself (its `_A`, `_B` forms) that a nearby label holds, before correction; see "Recovery". tax2tree's `--recover-polyphyletic`, off there too. It measures paths by `branch_length` only when a name has two or more forms to choose between.
- `correct_binomials` (BOOLEAN, default `true`): Rewrite a species named after another polyphyletic form of its genus to the form its path holds; see "Binomial correction". tax2tree's `--correct-binomials`, which is off by default there.
- `unique_names` (BOOLEAN, default `true`): Number a name that labels several nodes at one rank, so each label names one clade; see "Uniquing". tax2tree numbers names unless given `--no-suffix`.

A NULL parameter takes its default.

**Output schema:** The tree, every row, by ascending `node_index`: `node_index`, `name` (in the tree's type), `branch_length`, `edge_id` and `parent_index` as they were, `is_tip`, and `label` (VARCHAR) last. A tip keeps its name and has a NULL `label`. An internal node's `name` is `''` in a VARCHAR tree and NULL in a BIGINT or UUID tree, whatever the input held, and its `label` is its decoration, or NULL: its names in rank order, each after its rank's letter and two underscores, joined by `; ` (`c__Bacilli; o__Bacillales; f__Bacillaceae`). The result is a tree like any other, for functions such as [`tree_lineages`](#lineages-from-a-labeled-tree), [`tree_resolve_placement`](#resolve-placements), [`tree_promote_to_multifurcation`](#promote-to-multifurcation) and `COPY ... (FORMAT NEWICK)`, which writes each label as its node's name.

**The stages, in order:**

1. **Cleaning.** Each lineage's names are checked (see "Error conditions"). A name containing a bad-name token is dropped with every rank below it, and a lineage left without a domain or a phylum is dropped whole. A tip whose lineage is dropped, or that has none, is uninformative: it counts toward no name, but still gets the names of the clades it sits in.
2. **Placement.** A node is eligible for a name when it holds at least `min_count` of the name's tips and at least half of them. At each rank, a node picks the one name eligible there, and none when two are (it is not rank-safe at that rank); its picks are a run of ranks without a gap, from its shallowest pick down to the first rank it is not rank-safe at. Each name then goes to the node, among those that picked it, with the best F-measure, F1 = 2c / (total + m): c is the node's informative tips carrying the name, m the node's informative tips and total the tree's informative tips carrying the name. A tie goes to the node with fewer tips, then to the later one in postorder (children by ascending `node_index`). A name placed nowhere is reported (`name_not_placed`).
3. **Backfill.** Each node keeps its deepest placed name and takes the ranks from there up to its nearest named ancestor's rank from the taxonomy: a node named at genus below one named at order gets the family too. A node with no named ancestor, the root included, takes every rank up to the domain. A node placed at a rank its named ancestor already reaches past (an inversion) keeps its name, and is reported (`inverted_rank_backfill`).
4. **Promotion.** A name moves up to the highest node whose named descendants all agree on it: when every nearest named descendant of a node holds the same shallowest name, the node takes it and they lose it. A name and its own polyphyletic form count as agreeing, and the form is kept: `g__Bacillus` and `g__Bacillus_A` give `g__Bacillus_A`. A node takes a name only when it is deeper than every rank the node's path from the root already holds, so a label never names a rank twice or out of order.
5. **Recovery** (with `recover_polyphyletic := true`). A name takes a polyphyletic form of itself that a nearby label holds: `f__Bacillaceae` beside a clade labeled `f__Bacillaceae_G` becomes `f__Bacillaceae_G`. The labels looked at are the nearest labeled descendants of the node's nearest labeled ancestor (of the root when it has none), outside the node's own clade. With two or more different forms there, the name takes the one on the nearest node by path length (the sum of `branch_length` on the path), then the first by name. The root never changes. Each change is reported (`name_recovered`).
6. **Correction.** Each label is checked against the taxonomy, from the root down, the root included: at each rank from the domain to the label's deepest, the node's path from the root (its own label included, labels removed above it left out) must hold the name the taxonomy's lineage of the label's deepest name holds, polyphyletic suffixes aside. A label that fails is removed whole, its agreeing names too, since the conflict usually means a name was paired with the wrong ones. A conflict is a different name, no name, or the rank held twice. A removal can leave a label below it without a name its path needs, and that label goes too. Each removal is reported (`label_removed`).
7. **Binomial correction** (with `correct_binomials := true`). A species named after another polyphyletic form of its genus takes the form its path holds: `s__Bacillus cereus` below `g__Bacillus_A` becomes `s__Bacillus_A cereus`. The genus is the nearest on the node's path, its own label included. It must have a letters suffix, and its base must equal the base of the species' genus part exactly, so `s__Bacillus_B cereus` becomes `s__Bacillus_A cereus` too, and `s__Priestia megaterium` is left alone. A species with no space is left alone. Each rewrite is reported (`binomial_corrected`).
8. **Uniquing** (with `unique_names := true`). A name a label holds at one rank on two or more nodes is numbered on each, `_1`, `_2`, ..., in preorder (children by ascending `node_index`), skipping a number whose name the taxonomy or a label already holds at that rank. Each numbered name is reported (`name_made_unique`).

**Why recovery is off by default.** A polyphyletic form is often a different taxon. In GTDB, `Bacillus_A` is a genus of its own, and recovery would rename a clade of *Bacillus* genomes beside it as `g__Bacillus_A`. A form in another order or class then fails correction, and its label is removed, with every label below that relied on its ranks. Turn it on for a taxonomy whose suffixed forms are parts of one taxon.

**Polyphyletic suffixes.** Decoration reads one suffix at the end of a name. Promotion, recovery and binomial correction read `_` and capital letters (`_A`, `_AB`); correction reads capitals and digits (`_A`, `_7`), as tax2tree does, so SILVA's `Prevotella_7` and `Prevotella_9` are one taxon to correction. `g__Candidatus_Foo` has no suffix. [`gtdb_label`](insdc_ncbi.md#split-gtdb-labels-gtdb_label-gtdb_species_label) reads GTDB's suffix from the first underscore instead: it splits `Foo_A_1` into `Foo` and `A_1`, where correction takes one suffix off and compares `Foo_A`.

**A genus merged with its own form.** Promotion's merge (stage 4) is tax2tree's, and it can put `g__Bacillus_A` over *B. subtilis* genomes whose genus is `Bacillus`; binomial correction then names them `s__Bacillus_A subtilis`. `tree_decorate_diagnostics` reports each rewrite.

**Strains.** A name-holder is the only node whose clade is one genome, so decorating down to strains needs them: insert name-holders first with [`tree_insert_name_holders`](#name-holders). Without them almost no strain is placed, and `tree_decorate_diagnostics` reports each one (`name_not_placed`).

**Where it fits.** Decoration is the third step of decorating a tree with placements (see [Name-holders](#name-holders), "Where it fits"). Run on its own, it needs only the tree and the taxonomy.

**Differences from tax2tree.**

- A name with a bad-name token drops every rank below it too, so a lineage never has a gap; tax2tree drops only that rank. `incertae sedis` is a bad name by default, and the list is a parameter.
- A taxonomy with a gap, a name under two parents, a repeated `feature_id` or a value that is not a bare name is an error naming [`taxonomy_violations`](insdc_ncbi.md#check-a-taxonomy-taxonomy_violations), which lists every problem; tax2tree backfills such a name with one of its parents, which one depending on the order of the rows.
- F-measures are compared exactly; tax2tree compares floating-point values, which can split an exact tie.
- The strain rank uses `min_count` 1; tax2tree has no strain rank of its own.
- A node with no named ancestor, the root included, takes every rank up to the domain; tax2tree leaves it only its deepest name.
- A node at an inverted rank keeps its name; tax2tree clears it, unless the name is a domain.
- Promotion merges a name only with its own forms (`Baci` and `Bacillus_A` are two names), and never puts a name above a deeper one on the path; tax2tree matches names by substring, and can write a label out of rank order (`s__Z; g__Y`).
- Recovery never changes the root, measures paths only to choose between two or more different forms, and a missing length on such a path is an error; tax2tree fails on a root holding a name with a form elsewhere, measures every candidate, and fails on any missing length.
- Correction compares rank by rank, the root's label included, against the path as corrected above the node, and counts a missing name or a rank held twice as a conflict; tax2tree compares by position and leaves out the root's label, which deletes valid labels on any path that does not start at the domain, and compares every node with the paths as they were before any removal, so a label can survive below a removed one and its tips get a lineage with a gap.
- A suffix is read at the end of a name only, and every name parses: `g__Candidatus_Foo` has none, and `g__[Eubacterium]` is a name; tax2tree's correction cuts a name at its first underscore and fails on one it cannot read, and its promotion, recovery and binomial correction read a suffix wherever an underscore is followed by a capital, so to them `g__Candidatus_Foo` is a form of `g__Candidatus`.
- Binomial correction runs before uniquing, reads the genus on the node's own label too, compares bases exactly, skips a species with no space and includes the root; tax2tree numbers first (so a number can land inside a binomial, `s__Bacillus_A_12 subtilis`), reads ancestors only, matches bases by substring, fails on a species with no space, and on one such as `s__Candidatus bar` below `g__Candidatus_Foo`, and skips the root. It is on by default here.
- Uniquing numbers 1, 2, ... in preorder and skips a number that would make a name already used; tax2tree appends each node's id, which depends on how the tree is numbered.
- Each tip's lineage has NULL where no label names a rank; tax2tree writes `x__`. See [`tree_lineages`](#lineages-from-a-labeled-tree).

**Examples:**
```sql
-- Decorate, then read each tip's lineage.
CREATE TABLE decorated AS SELECT * FROM tree_decorate('backbone', 'taxonomy');
SELECT * FROM tree_lineages('decorated');

-- A taxonomy whose suffixed forms are parts of one taxon: recover them.
SELECT * FROM tree_decorate('backbone', 'taxonomy', recover_polyphyletic := true);

-- Keep the names as the taxonomy gives them: no binomial rewrite, no numbers.
SELECT * FROM tree_decorate('backbone', 'taxonomy', correct_binomials := false, unique_names := false);

-- Write the decorated tree out; each label becomes its node's name.
COPY (SELECT * FROM tree_decorate('backbone', 'taxonomy')) TO 'decorated.nwk' (FORMAT NEWICK);
```

**Error conditions:**

- `tree_table` or `taxonomy_table` is NULL, does not exist, or names a common table expression; `taxonomy_table` is the tree.
- `tree_table` is missing the required `node_index`, `parent_index` or `name` column; its `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR.
- `taxonomy_table` is missing `feature_id` or a rank column; `feature_id` is not VARCHAR, BIGINT or UUID, or a rank column is not VARCHAR; a BIGINT or UUID tree's `feature_id` is of another type.
- A column of either has changed type since the query was planned (a view under a prepared statement), when it is read.
- The tree has no rows, or its rows are not one rooted tree (two roots, a parent that is no row's `node_index`, a cycle, a NULL `node_index`).
- A tip has a NULL or empty name, or a tip name is on two tips.
- A taxonomy row has a NULL `feature_id`. The taxonomy has problems: an empty `feature_id` or one on two rows, a value that is empty, has whitespace at either end, starts with a rank prefix such as `p__` or contains `;`, a NULL rank above a set one, or a name under two parents. The error lists the first 10 and names `taxonomy_violations`, which returns every one.
- `min_count` is below 1; a bad-name token is NULL or empty; a parameter is not of its type.
- With `recover_polyphyletic := true`, a path recovery measures to choose between two or more forms has an edge whose `branch_length` is NULL, NaN or infinite, or the tree has no `branch_length` column to measure it with. The error names the node, the name, its forms and the node whose edge has no length.
<!-- END REFERENCE: tree_decorate -->

<!-- BEGIN REFERENCE: tree_decorate_diagnostics -->
### Decoration diagnostics

What decorating a tree with a taxonomy passed over or changed, one row per event: lineages cut, ids on one side only, names placed nowhere, labels removed, names renamed.

Decoration passes over parts of its inputs without an error: a lineage cut short by a bad name, a tip with no taxonomy, a name no clade holds. Its later stages change names: a label the taxonomy contradicts is removed, and names are recovered, rewritten or numbered. This function runs the same decoration as [`tree_decorate`](#decorate-with-a-taxonomy), with the same parameters, and returns each such event as a row instead of the tree. Given the same relations and parameters, it reports the run `tree_decorate` makes, and fails where decorating fails. It reads the tree's `branch_length` and `edge_id` only with `recover_polyphyletic := true`, so without it a value in either that `tree_decorate` cannot read is an error there alone.

**Function signature**:

`tree_decorate_diagnostics(tree_table, taxonomy_table, min_count := 2, bad_name_tokens := NULL, recover_polyphyletic := false, correct_binomials := true, unique_names := true)`

```sql
SELECT kind, count(*) FROM tree_decorate_diagnostics('backbone', 'taxonomy') GROUP BY kind;
```

**Parameters:** As [`tree_decorate`](#decorate-with-a-taxonomy)'s.

**Output schema:** One row per event: `kind` (VARCHAR), `rank` (VARCHAR), `name` (VARCHAR), `node_index` (BIGINT), `feature_id` (the tree's `name` type) and `detail` (VARCHAR). A column a kind does not use is NULL. `rank` holds the rank's column name in the shared lineage schema (`genus`), and `name` a bare name (`Bacillus`). Rows come by kind, in the table's order, and within a kind in the order the events arise, by node for the kinds that name one.

| `kind` | One row per | Columns used | `detail` |
|---|---|---|---|
| `lineage_truncated` | lineage a bad-name token cut short | `feature_id`, `rank` (the first rank dropped) | the token, as given in the list |
| `lineage_wiped` | lineage left without a domain or a phylum, so its tip is uninformative | `feature_id` | |
| `taxonomy_without_tip` | taxonomy row whose `feature_id` is no tip's name | `feature_id` | |
| `tip_without_taxonomy` | tip with no taxonomy row | `feature_id` | |
| `internal_label_discarded` | non-empty internal `name`, and non-empty `label`, the input held | `node_index` | the text |
| `name_not_placed` | name no node was given | `rank`, `name` | `never eligible` (no node holds enough of its tips), `never rank-safe` (wherever it is eligible, another name of its rank is too), or `blocked by contiguity` (rank-safe where eligible, but the node's run of ranks ended above it) |
| `inverted_rank_backfill` | node placed at a rank its named ancestor already reaches past | `node_index`, `rank`, `name` (the node's own) | the ancestor's node and deepest rank: `its nearest named ancestor, node 6, is named at order` |
| `name_recovered` | name recovery replaced | `node_index`, `rank`, `name` (the new name) | the old name |
| `label_removed` | label correction removed | `node_index`, `rank` (the first rank the path disagrees at), `name` (the label's deepest name) | the label, then the conflict: `c__C2: P2 expected, P1 at node 6` (a different name), `g__G1: O1 expected, none on the path` (no name), or `c__C2: already held, C1 at node 6` (the rank held twice) |
| `binomial_corrected` | species binomial correction rewrote | `node_index`, `rank` (`species`), `name` (the new name) | the old name |
| `name_made_unique` | name uniquing numbered | `node_index`, `rank`, `name` (the numbered name, `Bacillaceae_G_1`) | the name it came from |

Every node is named by its `node_index`, in `node_index` and in `detail`.

**Examples:**
```sql
-- The labels correction removed, and why.
SELECT node_index, rank, name, detail
FROM tree_decorate_diagnostics('backbone', 'taxonomy')
WHERE kind = 'label_removed';

-- What recovery would change on this taxonomy, before turning it on.
SELECT node_index, rank, detail AS old_name, name AS new_name
FROM tree_decorate_diagnostics('backbone', 'taxonomy', recover_polyphyletic := true)
WHERE kind = 'name_recovered';

-- The tips without a taxonomy row, as their ids.
SELECT feature_id FROM tree_decorate_diagnostics('backbone', 'taxonomy') WHERE kind = 'tip_without_taxonomy';
```

**Error conditions:** As [`tree_decorate`](#decorate-with-a-taxonomy)'s. A taxonomy with problems is an error here too: [`taxonomy_violations`](insdc_ncbi.md#check-a-taxonomy-taxonomy_violations) returns them as rows.
<!-- END REFERENCE: tree_decorate_diagnostics -->

<!-- BEGIN REFERENCE: tree_decorate_scores -->
### Decoration scores

The node each taxonomy name was placed on when decorating a tree, with its F-measure and the counts behind it.

Placement puts each name on the node with the best F-measure among those that can take it (see "The stages" under [Decorate with a taxonomy](#decorate-with-a-taxonomy)). This function runs the same decoration as [`tree_decorate`](#decorate-with-a-taxonomy), with the same parameters, and returns each placed name with its score and the counts behind it: what tax2tree writes to its `-fmeasures` file, which holds each name's score alone. A score near 1 means the node holds nearly all of the name's tips and few others.

**Function signature**:

`tree_decorate_scores(tree_table, taxonomy_table, min_count := 2, bad_name_tokens := NULL, recover_polyphyletic := false, correct_binomials := true, unique_names := true)`

```sql
SELECT rank, name, node_index, f1 FROM tree_decorate_scores('backbone', 'taxonomy') WHERE f1 < 0.9;
```

**Parameters:** As [`tree_decorate`](#decorate-with-a-taxonomy)'s. Only the parameters that act before placement, `min_count` and `bad_name_tokens`, change the scores; those that act after it leave them as they are, but are taken, and checked, as `tree_decorate` takes them.

**Output schema:** One row per placed name, by rank, then in the order the taxonomy first gives each name:

- `rank` (VARCHAR): the rank's column name in the shared lineage schema (`genus`).
- `name` (VARCHAR): the bare name.
- `node_index` (BIGINT): the node the name was placed on.
- `f1` (DOUBLE): 2 · `clade_count` / (`total` + `informative_tip_count`).
- `clade_count` (BIGINT): the node's informative tips carrying the name.
- `informative_tip_count` (BIGINT): the node's informative tips.
- `total` (BIGINT): the tree's informative tips carrying the name.

The node is placement's. The later stages can move a name (promotion takes it up to an ancestor), remove it (correction) or rename it (recovery, binomial correction, uniquing), so read the final labels from `tree_decorate`, and the changes from [`tree_decorate_diagnostics`](#decoration-diagnostics). A name placed nowhere has no row; `tree_decorate_diagnostics` reports it.

**Examples:**
```sql
-- The genera placed on a node that holds other genomes too.
SELECT name, node_index, clade_count, informative_tip_count
FROM tree_decorate_scores('backbone', 'taxonomy')
WHERE rank = 'genus' AND clade_count < informative_tip_count;
```

**Error conditions:** As [`tree_decorate`](#decorate-with-a-taxonomy)'s.
<!-- END REFERENCE: tree_decorate_scores -->

<!-- BEGIN REFERENCE: tree_lineages -->
### Lineages from a labeled tree

Each tip's lineage, in the shared lineage schema's eight rank columns, read from the taxonomy labels on the internal nodes above it.

A decorated tree carries its taxonomy as labels on internal nodes (`f__Bacillaceae; g__Bacillus`), and each tip's lineage is every name on its path from the root. This function reads those labels and returns one lineage per tip, in the [shared lineage schema](insdc_ncbi.md#look-up-lineages-online-read_ncbi_lineage), so it can be joined, written or checked as any taxonomy can. It reads any labeled tree, such as [`tree_decorate`](#decorate-with-a-taxonomy)'s output, a tree after [`tree_resolve_placement`](#resolve-placements) and [`tree_promote_to_multifurcation`](#promote-to-multifurcation), and a tree labeled by another tool, such as tax2tree, read with [`read_newick`](reading.md#newick). It takes no taxonomy: a lineage has only the names its path's labels give.

**Function signature**:

`tree_lineages(tree_table, allow_repeated_ranks := false)`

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
<!-- END REFERENCE: tree_lineages -->

### Nearest target tip

For each query tip, find the nearest tip among a set of target tips, measured along the tree, and how many targets tie for nearest. With groups, each query searches only the targets in its own group, in one call for every group. A typical use is a record whose taxon label is split across clades (the label is not monophyletic): it takes the lineage of the nearest tip that carries the same label. The same search gives the closest reference genome to a placed sequence, or nearest-neighbour taxonomy on a tree.

**Function signature**:

`tree_nearest_tip(tree_table, targets_table, queries_table, scope := 'path', exclude_self := true, ignore_missing := false)`

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema. `node_index`, `parent_index`, `name` and `branch_length` are required. The rows may be stored in any order and numbered with any distinct `node_index` values. It cannot also be `targets_table` or `queries_table`: pass the tip names as a relation of their own, such as a view `CREATE VIEW tips AS SELECT name FROM tree WHERE is_tip`.
- `targets_table` (VARCHAR): Name of a table or view with a `name` column of target tip names, and optionally a `grp` column.
- `queries_table` (VARCHAR): Name of a table or view with a `name` column of query tip names, and optionally a `grp` column.
- `scope` (VARCHAR, default `'path'`): `'path'` picks the nearest target by path length. `'clade'` picks the lowest ancestor of the query that has an eligible target below it, then the nearest target below that ancestor; this can be farther than the path-nearest target (see the examples). Clades depend on where the tree is rooted, so on an unrooted tree (a trifurcating root, as `phylogeny_fasttree` writes) `'clade'` answers for an arbitrary root; `'path'` does not depend on the root.
- `exclude_self` (BOOLEAN, default `true`): A query that is also a target ignores itself. With `false`, such a query finds itself at distance 0.
- `ignore_missing` (BOOLEAN, default `false`): When `false`, a query or target name that is not a tip in the tree is an error (the message lists the names). When `true`, a missing query gets no row and a missing target is skipped.

A query's **eligible targets** are the target tips in its group (every target, without groups), less the query itself under `exclude_self`. The `name` columns of all three tables must have the same type: `VARCHAR`, `BIGINT` or `UUID`. Use a cast when they differ. `grp` must be in both `targets_table` and `queries_table` or in neither, with the same type in both.

**Output schema:** One row per distinct (query name, `grp`):

| Column | Type | Description |
|--------|------|-------------|
| `query` | the name type | The query tip |
| `grp` | the `grp` type | The query's group; only when groups are used |
| `target` | the name type | The nearest eligible target tip, or `NULL` when there is none |
| `distance` | DOUBLE | The path length from query to target, or `NULL` |
| `n_tied` | BIGINT | How many eligible targets share that distance: 1 without a tie, 0 when there is no eligible target |
| `lca_index` | BIGINT | The `node_index` (in `tree_table`'s numbering) of the query–target lowest common ancestor, or `NULL` |

**Behavior / semantics:**

- **Distance.** The path length is `(D(q) - D(lca)) + (D(t) - D(lca))`, where `D` is the sum of branch lengths from the root down to a node. It depends only on the two tips: not on child order, and not on the other targets in the group. Because it is a difference of root distances, each summed edge by edge from the root, its rounding error grows with the root distances involved (about `1e-16` of them for each edge on the way down): where root distances are far larger than the branches near the tips, two nearby distances can round to the same double (a tie) or swap.
- **Ties.** A tie means exactly equal `DOUBLE` distances. The tie goes to the smallest target name: by bytes for `VARCHAR`, whatever its collation; by value for `BIGINT` (so `9` before `10`); in DuckDB's own order for `UUID`. `n_tied` counts every tied target. Zero-length branches tie exactly, but two paths of mathematically equal length can round to different doubles and then do not tie.
- **Groups.** A query competes only with targets that have the same `grp` value. A query in two groups gives two rows. A `NULL` `grp` matches nothing: a target with `NULL` `grp` is in no group, and a query with `NULL` `grp` gets a row with no target.
- **Names.** Only tips are matched, and a name matches byte for byte, whatever its collation; an internal node's label is a missing name. A name that labels two or more tips is an error, but only when a query or target uses it. Repeated rows and `NULL` names in `targets_table` and `queries_table` are ignored.
- **Branch lengths.** A `NULL`, NaN, infinite or negative branch length below the root is an error naming the node. The search prunes by distance, which needs distances that only grow away from the root: a negative length breaks that, and an unknown one cannot promise it. The functions from [Node depths](#node-depths) to [Ancestors](#ancestors) only add lengths up, and accept both. The root's own length is ignored. A tree with a few tiny negative lengths (rounding left by a placement tool, for example) can be read through a view that reads them as 0; see the examples.
- **Row order** is not promised; use `ORDER BY`. Queries are answered in parallel.
- Each relation is read once, at execution; one relation passed as both `targets_table` and `queries_table` is read once for both.

**Examples:**
```sql
-- Tree (((A:0.1,B:0.2)C:0.3,(D:0.4)E:0.5)x:0.1,(F:0.6,G:0.7)H:0.8)root;
CREATE TABLE tree AS SELECT * FROM read_newick('ex.nwk');
CREATE TABLE targets AS SELECT * FROM (VALUES ('A'), ('D')) AS v(name);
CREATE TABLE queries AS SELECT * FROM (VALUES ('B'), ('F'), ('G')) AS v(name);

SELECT r.query, r.target, round(r.distance, 12) AS distance, r.n_tied, l.name AS lca
FROM tree_nearest_tip('tree', 'targets', 'queries') r
JOIN tree l ON l.node_index = r.lca_index
ORDER BY r.query;
-- B  A  0.3  1  C
-- F  A  1.9  1  root
-- G  A  2.0  1  root

-- Groups: with A in g1, D in g2 and query B in g2, B gets D at 1.4 (LCA x),
-- although A is nearer.

-- Scope. Tree ((Q:0.1,T1:5.0)n1:0.1,T2:0.1)r; with targets T1 and T2, query Q:
--   scope := 'path'  gives T2 at 0.3, LCA r;
--   scope := 'clade' gives T1 at 5.1, LCA n1, the smallest clade around Q that holds a target.

-- A label split across clades: tips(name, label, in_main_clade). Members outside the
-- label's main clade take the lineage of the nearest member inside it, one search per
-- label, all in one call.
CREATE TABLE label_targets AS SELECT name, label AS grp FROM tips WHERE in_main_clade;
CREATE TABLE label_queries AS SELECT name, label AS grp FROM tips WHERE NOT in_main_clade;
SELECT r.query, r.grp, r.target, r.distance, r.n_tied, lin.lineage
FROM tree_nearest_tip('tree', 'label_targets', 'label_queries') r
LEFT JOIN lineages lin ON lin.name = r.target;

-- A tree with tiny negative branch lengths: read them as 0.
CREATE VIEW tree_clamped AS
SELECT * REPLACE (CASE WHEN branch_length < 0 THEN 0 ELSE branch_length END AS branch_length)
FROM read_parquet('big_tree.parquet');
SELECT * FROM tree_nearest_tip('tree_clamped', 'label_targets', 'label_queries');
```

**Error conditions:**

- A table does not exist, or lacks its `name` column; `tree_table` lacks `node_index`, `parent_index` or `branch_length`, or is also passed as `targets_table` or `queries_table`.
- The three `name` columns differ in type, or are not `VARCHAR`, `BIGINT` or `UUID`.
- `grp` is in only one of `targets_table` and `queries_table`, or has different types in them.
- `scope` is not `'path'` or `'clade'`.
- A query or target name is not a tip and `ignore_missing := false`, or names two or more tips.
- The tree cannot be searched: a `NULL` or repeated `node_index`, a `parent_index` that is no row's `node_index`, no rows, not exactly one root, a cycle, a `NULL`, NaN, infinite or negative branch length below the root, or a root distance (the sum of the branch lengths above a node) outside `DOUBLE`'s range.
- A `name` or `grp` column is read with a type other than the one the statement was bound with: a view over a file that was rewritten after `PREPARE`, for example. Run or prepare the statement again.
- The path from a query to its nearest target is outside `DOUBLE`'s range. Each root distance is in range, but a path adds two of them.

**Performance note:** of the tree's names, only those the queries and targets use are kept, so memory grows with the number of nodes and with the number of distinct query and target names. On the full Greengenes2 2024.09 tree (24.5M nodes, 23.4M tips), read from Parquet at 8 threads, loading took about 2.4 s at a peak of 2.6 GB (the process's peak resident memory), and 20,000 queries against 50,000 targets in 5,000 groups took about 3 s in all. Making every tip of a tree of tens of millions of tips both a query and a target holds every name several times over: an estimated tens of GB for that tree, not measured. Measured on a 16-core AMD Ryzen 9 9950X3D with no other load.

### Node depths

Every node's depth (the number of edges from the root) and its distance from the root (the sum of the branch lengths on the way down). These are the starting point for tree logic in SQL: the nodes at a given depth, the clades within some distance of the root, or a node's height above its descendants.

**Function signature**:

`tree_node_depths(tree_table)`

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema. `node_index` and `parent_index` are required; `branch_length` is optional, and without it every distance is `NULL` except the root's (0). The rows may be stored in any order and numbered with any distinct `node_index` values. Names are not read.

**Output schema:** One row per node:

| Column | Type | Description |
|--------|------|-------------|
| `node_index` | BIGINT | The node, in `tree_table`'s numbering |
| `depth` | BIGINT | Edges between the node and the root; 0 for the root |
| `distance_to_root` | DOUBLE | The sum of the branch lengths from the root down to the node, or `NULL` when one of them is unknown |

**Behavior / semantics:**

- **Branch lengths.** A `NULL` (or NaN) length is unknown: every node below it has a `NULL` distance, and its depth is unchanged. A negative length is summed like any other. An infinite length, or a distance outside `DOUBLE`'s range, is an error: not an unknown, but a value no distance can use. The root's own length is ignored. [`tree_nearest_tip`](#nearest-target-tip) refuses `NULL` and negative lengths as well as infinite ones (see "Branch lengths" there). This function and the ones after it, to [Ancestors](#ancestors), only add lengths up, so an unknown length leaves only the distances across it unknown.
- **Distance.** The distance is summed edge by edge from the root. The functions from [Nearest target tip](#nearest-target-tip) to [Ancestors](#ancestors) all measure along the tree from this root distance, so their distances agree to the bit.
- **Row order** is not promised; use `ORDER BY`. Rows are produced in parallel.
- The tree is read once, at execution.

**Examples:**
```sql
-- Tree (((A:0.1,B:0.2)C:0.3,(D:0.4)E:0.5)x:0.1,(F:0.6,G:0.7)H:0.8)root;
CREATE TABLE tree AS SELECT * FROM read_newick('ex.nwk');

SELECT t.name, d.depth, round(d.distance_to_root, 12) AS distance_to_root
FROM tree_node_depths('tree') d JOIN tree t USING (node_index)
ORDER BY d.depth, t.name;
-- root  0  0.0
-- H     1  0.8
-- x     1  0.1
-- C     2  0.4
-- E     2  0.6
-- F     2  1.4
-- G     2  1.5
-- A     3  0.5
-- B     3  0.6
-- D     3  1.0

-- With x's length NULL, A, B, C, D, E and x have a NULL distance; F, G and H keep theirs.
```

**Error conditions:**

- `tree_table` does not exist, or lacks `node_index` or `parent_index`.
- The tree cannot be read: a `NULL` or repeated `node_index`, a `parent_index` that is no row's `node_index`, no rows, not exactly one root, a cycle, an infinite branch length below the root, or a root distance outside `DOUBLE`'s range.

**Performance note:** on the full Greengenes2 2024.09 tree (24.5M nodes), read from Parquet at 8 threads, `tree_node_depths` took 0.8 s at a peak of 1.8 GB (the process's peak resident memory). Measured on a 16-core AMD Ryzen 9 9950X3D with no other load.

### Lowest common ancestor

For each pair of tips, their lowest common ancestor (the smallest clade holding both) and the length of the path between them. The path runs up from one tip to the ancestor and down to the other.

**Function signature**:

`tree_lca(tree_table, pairs_table, ignore_missing := false)`

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema. `node_index`, `parent_index` and `name` are required; `branch_length` is optional, and without it every distance is `NULL` except a tip's distance to itself (0). The rows may be stored in any order and numbered with any distinct `node_index` values. It cannot also be `pairs_table`.
- `pairs_table` (VARCHAR): Name of a table or view with columns `a` and `b`, the tip names of each pair. Both must have the type of the tree's `name` column: `VARCHAR`, `BIGINT` or `UUID`. Use a cast when they differ.
- `ignore_missing` (BOOLEAN, default `false`): When `false`, a name in `pairs_table` that is not a tip in the tree is an error (the message lists the names). When `true`, a pair with such a name gets no row.

**Output schema:** One row per distinct pair `(a, b)`:

| Column | Type | Description |
|--------|------|-------------|
| `a` | the name type | The first tip |
| `b` | the name type | The second tip |
| `lca_index` | BIGINT | The `node_index` (in `tree_table`'s numbering) of the lowest common ancestor |
| `distance` | DOUBLE | The path length between the two tips, or `NULL` when a branch length on the path is unknown |

**Behavior / semantics:**

- **Distance.** The path length is `(D(a) - D(lca)) + (D(b) - D(lca))`, where `D` is the [distance from the root](#node-depths). It is the same double [`tree_nearest_tip`](#nearest-target-tip) reports for the same two tips, so the two can be joined on distance, and either order of a pair gives the same double. It is also exactly the sum of the two tips' [`tree_ancestors`](#ancestors) distances to the LCA. Its rounding is the same as `tree_nearest_tip`'s (see "Distance" there).
- **Branch lengths.** A `NULL` (or NaN) length is unknown: a path that crosses it has a `NULL` distance, while a path that avoids it, even between tips below it, has a distance. The LCA does not depend on lengths. A negative length is summed like any other. An infinite length, or a root distance or path length outside `DOUBLE`'s range, is an error. See [Node depths](#node-depths) for how these rules relate to `tree_nearest_tip`'s.
- **Pairs.** `(a, b)` and `(b, a)` are different pairs, and a repeated pair gives one row. A pair with a `NULL` name gets no row. A tip paired with itself has itself as LCA, at distance 0.
- **Names.** Only tips are matched, and a name matches byte for byte, whatever its collation; an internal node's label is a missing name. A name that labels two or more tips is an error, but only when a pair uses it, and even with `ignore_missing := true`.
- **Row order** is not promised; use `ORDER BY`. Pairs are answered in parallel.
- Each relation is read once, at execution: the pairs first, then the tree, keeping only the names the pairs use.

**Examples:**
```sql
-- Tree (((A:0.1,B:0.2)C:0.3,(D:0.4)E:0.5)x:0.1,(F:0.6,G:0.7)H:0.8)root;
CREATE TABLE tree AS SELECT * FROM read_newick('ex.nwk');
CREATE TABLE pairs AS SELECT * FROM (VALUES ('A', 'B'), ('A', 'D'), ('A', 'F'), ('A', 'A')) AS v(a, b);

SELECT r.a, r.b, l.name AS lca, round(r.distance, 12) AS distance
FROM tree_lca('tree', 'pairs') r JOIN tree l ON l.node_index = r.lca_index
ORDER BY r.a, r.b;
-- A  A  A     0.0
-- A  B  C     0.3
-- A  D  x     1.3
-- A  F  root  1.9

-- With x's length NULL: A-B and A-D keep their distances (their paths stay below x);
-- A-F's distance is NULL (its path crosses x's edge).

-- The pairwise distances among a set of tips.
CREATE TABLE some_tips AS SELECT name FROM tree WHERE is_tip AND name IN ('A', 'D', 'G');
CREATE TABLE all_pairs AS SELECT s.name AS a, t.name AS b FROM some_tips s, some_tips t WHERE s.name < t.name;
SELECT a, b, distance FROM tree_lca('tree', 'all_pairs');
```

**Error conditions:**

- A table does not exist; `tree_table` lacks `node_index`, `parent_index` or `name`, or is also passed as `pairs_table`; `pairs_table` lacks `a` or `b`.
- `a`, `b` and the tree's `name` differ in type, or are not `VARCHAR`, `BIGINT` or `UUID`.
- A name is not a tip and `ignore_missing := false`, or names two or more tips.
- `a`, `b` or the tree's `name` is read with a type other than the one the statement was bound with: a view over a file that was rewritten after `PREPARE`, for example. Run or prepare the statement again.
- The tree cannot be read: as for [`tree_node_depths`](#node-depths).
- A pair's path length is outside `DOUBLE`'s range (the message names the pair).

**Performance note:** of the tree's names, only those the pairs use are kept, so memory grows with the number of nodes and the number of distinct names in the pairs. On the full Greengenes2 2024.09 tree (24.5M nodes, 23.4M tips), read from Parquet at 8 threads, 1,000,000 pairs took about 10 s at a peak of 3.6 GB (the process's peak resident memory), most of it on one thread: at 8 threads, the call's CPU time (11.6 to 11.9 s) was 1.2 times its wall time. Measured on a 16-core AMD Ryzen 9 9950X3D with no other load.

### Ancestors

Every node's ancestors as rows: the node itself, its parent, and so on up to the root, with the number of edges and the path length between them. This turns questions about lineages into joins. "The first ancestor with property P" is these rows joined to P, taking the ancestor with the fewest edges; "the common ancestors of two nodes" is a join of their rows on `ancestor_index`.

**Function signature**:

`tree_ancestors(tree_table, nodes_table := NULL)`

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema. `node_index` and `parent_index` are required; `branch_length` is optional, and without it every distance is `NULL` except a node's distance to itself (0). The rows may be stored in any order and numbered with any distinct `node_index` values. Names are not read.
- `nodes_table` (VARCHAR, default `NULL`): Name of a table or view with a `node_index` column, of any integer type, listing the nodes whose ancestors are wanted, in `tree_table`'s numbering. `NULL` ids and repeats are ignored. Without it (or with `NULL`), every node's ancestors are listed. It cannot be `tree_table` itself: leave it out for every node.

**Output schema:** One row per node and ancestor-or-self:

| Column | Type | Description |
|--------|------|-------------|
| `node_index` | BIGINT | The node |
| `ancestor_index` | BIGINT | The node itself or one of its ancestors |
| `edges` | BIGINT | Edges between them: 0 for the node itself, 1 for its parent |
| `distance` | DOUBLE | The path length between them, `D(node) - D(ancestor)`, or `NULL` when a branch length on the path is unknown |

A node has `depth + 1` rows, so every node of a tree gives `sum(depth + 1)` rows in all: use [`tree_node_depths`](#node-depths) to size a call before running it on a large tree. To leave the node itself out, filter `WHERE edges > 0`.

**Behavior / semantics:**

- **Branch lengths.** A `NULL` (or NaN) length is unknown: a distance across it is `NULL`, while a node's distances to the ancestors below that edge stay known. A negative length is summed like any other. An infinite length, or a root distance or distance outside `DOUBLE`'s range, is an error. See [Node depths](#node-depths) for how these rules relate to `tree_nearest_tip`'s.
- **Distance.** `D` is the [distance from the root](#node-depths), so a node's row for the root has its `distance_to_root`, and the distances of two tips to their LCA add up exactly to [`tree_lca`](#lowest-common-ancestor)'s distance.
- **Streaming.** Rows stream out as they are produced and are never all held at once, so a call can produce billions of rows, for an aggregate or a `COPY` to consume.
- **Row order** is not promised; use `ORDER BY`. Rows are produced in parallel.
- Each relation is read once, at execution: `nodes_table` first, then the tree.

**Examples:**
```sql
-- Tree (((A:0.1,B:0.2)C:0.3,(D:0.4)E:0.5)x:0.1,(F:0.6,G:0.7)H:0.8)root;
CREATE TABLE tree AS SELECT * FROM read_newick('ex.nwk');

-- D's lineage.
CREATE TABLE d_only AS SELECT node_index FROM tree WHERE name = 'D';
SELECT a.name, r.edges, round(r.distance, 12) AS distance
FROM tree_ancestors('tree', nodes_table := 'd_only') r JOIN tree a ON a.node_index = r.ancestor_index
ORDER BY r.edges;
-- D     0  0.0
-- E     1  0.4
-- x     2  0.9
-- root  3  1.0

-- The first ancestor (not the node itself) with a property: here, the clades in `labelled`.
CREATE TABLE labelled AS SELECT * FROM (VALUES ('x'), ('H')) AS v(name);
SELECT n.name, f.name AS first_labelled
FROM (
    SELECT r.node_index, arg_min(r.ancestor_index, r.edges) AS first_p
    FROM tree_ancestors('tree') r
    JOIN tree a ON a.node_index = r.ancestor_index
    JOIN labelled USING (name)
    WHERE r.edges > 0
    GROUP BY r.node_index) q
JOIN tree n ON n.node_index = q.node_index
JOIN tree f ON f.node_index = q.first_p;
-- A, B, C, D and E give x; F and G give H; x, H and root have no row.

-- The tips under each internal node (a node's descendants are the rows where it is the ancestor).
SELECT a.name AS clade, count(*) AS n_tips
FROM tree_ancestors('tree') r
JOIN tree t ON t.node_index = r.node_index AND t.is_tip
JOIN tree a ON a.node_index = r.ancestor_index AND NOT a.is_tip
GROUP BY a.name;
```

**Error conditions:**

- A table does not exist; `tree_table` lacks `node_index` or `parent_index`; `nodes_table` lacks `node_index`, has a `node_index` that is not an integer type, or is `tree_table`.
- A `node_index` in `nodes_table` is not a node of the tree (the message lists them), or is outside `BIGINT`'s range.
- `nodes_table`'s `node_index` is read with a type other than the one the statement was bound with, as for [`tree_lca`](#lowest-common-ancestor).
- The tree cannot be read: as for [`tree_node_depths`](#node-depths).
- A distance between a node and an ancestor is outside `DOUBLE`'s range (negative lengths can put them at opposite ends of it).

**Performance note:** on the full Greengenes2 2024.09 tree (24.5M nodes; deepest node 977 edges down), read from Parquet at 8 threads, all 1.94 billion rows took 2.1 s into `SELECT count(*), sum(edges)`, at a peak of 1.8 GB (the process's peak resident memory). The rows for 20,000 tips of a 2M-node tree whose deepest node is 143,597 edges down, 210 million rows, took 0.2 s. Measured on a 16-core AMD Ryzen 9 9950X3D with no other load.

### Phylogenetic placement (krepp)

Place query sequences onto a backbone phylogeny using [krepp](https://github.com/bo1929/krepp), which matches *k*-mers against a prebuilt LSH index and maximises a pseudo-likelihood over candidate edges. Column names follow [`read_jplace`](reading.md#jplace) where the two overlap, so downstream SQL written for one mostly reads the other — but the schemas are not union-compatible: `read_jplace` ends in `filepath` and reports only the best placement per fragment, while this ends in `distance` and, with `multi` on, reports every candidate edge.

Requires an index built beforehand, either by [`krepp_index_create`](#build-a-krepp-index) from relations already in the database, or by the krepp command-line tool (`krepp index -i <map.tsv> -o <index_dir> -t <tree.nwk>`).

**Function signature**:

`place_krepp(query_table, index_path [, newick_path, hdist_th, tau, chisq, multi, filter, batch_size, batch_bases])`

**Parameters:**

- `query_table` (VARCHAR, required): Name of a table or view holding the query sequences. Requires `read_id` and `sequence1` columns, the same contract as the aligners; `read_id` may be VARCHAR, BIGINT or UUID.
- `index_path` (VARCHAR, required): Path to a krepp index directory.
- `newick_path` (VARCHAR): Backbone tree in Newick format. Required only when the index was built without a guide tree (`krepp index` without `-t`); otherwise the tree stored in the index is used. When the Newick carries jplace-style `{N}` edge decorations those numbers are reported verbatim, which is what lets placements accumulate against a phylogeny whose edge IDs are assigned elsewhere. krepp requires the decoration on every node or none.

  **krepp's Newick reader is strict, and reports most violations by calling `error_exit` — `std::exit`, which would terminate the DuckDB process rather than raise a SQL error. One it does not report at all: it quietly folds stray whitespace into the following taxon name, and the renamed tip then fails to match the index and is dropped without a word.** `place_krepp` checks the tree itself first and raises in both cases. Trees it rejects, all of which many other tools accept — indented and pretty-printed Newick in particular, which is what several tools emit by default:

  | Rejected | Why it matters |
  |---|---|
  | Anything after the final `;` beyond one newline | A trailing blank line, or CRLF line endings |
  | An unquoted `[` or `]` | A `[&R]` rooted marker, or an inline `[comment]` |
  | A `;` before the end of the file | Concatenated trees, e.g. bootstrap replicates |
  | Unquoted whitespace | An indented or line-wrapped tree. Also the quiet one: krepp folds a space into the *following* name, so `(A:1, B:1)` yields a tip called `" B"` that silently fails to match the index |
  | A **unifurcation** (a node with exactly one child) | krepp requires every internal node to have two or more children |
  | **Two nodes sharing a name** | krepp reads an internal node's bootstrap support value as its name, so a backbone carrying support collides wherever two clades share a value. Strip support values first |

  Two more, both about jplace `{N}` edge decorations, which krepp also enforces by `error_exit`: a **partially** decorated tree (krepp wants all nodes or none), and the **same edge number on two nodes**. Both are pre-checked as well.

  A third is miint's own. An edge number outside `[0, 4294967295]` is rejected here even though the Newick is well formed, because krepp stores it as a 32-bit unsigned value: `{-5}` would come back as `4294967291`, which would break the "reported verbatim" promise above, and `{-1}` would collide with `{4294967295}` inside krepp while looking distinct to the uniqueness check.

  **The tip labels have to be the index's reference names.** This is the one failure krepp does not report *at all* — not even by exiting. A backbone leaf it cannot find in the index is skipped silently, and every skipped leaf makes its edges ineligible, so a tree whose labels don't match returns **zero rows with no error**: indistinguishable from "none of these reads placed". `place_krepp` compares the overlap itself and:

  | Overlap | Behavior |
  |---|---|
  | The tree has no labeled tips at all | Raises. Nothing can be matched by name |
  | No tip in common with the index | Raises. The query could not have returned anything |
  | Some tips in common | Warns, naming the counts, and places on the matched part of the tree. A backbone covering more than one index is legitimate |
  | All tips in common | Silent |

  Write the tree on one line, with no comments, no support values, and a single trailing newline.

  **One known limitation.** miint reads a `{N}` decoration only where the jplace specification puts it — after the branch length, `(A:1{0},B:1{1}):0{2};`. krepp additionally accepts it straight after the closing parenthesis, `((A:1,B:1){1}:1);`. A backbone in that second form is rejected here even though krepp would read it. The fix is to widen miint's Newick parser, which is shared with [`read_newick`](reading.md) and every other phylogeny function, so it is not this function's to make.
- `hdist_th` (UINTEGER, default 4): Maximum Hamming distance for a *k*-mer to count as a match. Must not exceed the index's *k*, and is rejected at bind time above 31 (the largest *k* krepp will build) and at scan start above the index's actual *k*. krepp's library path, which `place_krepp` uses, imposes no upper bound and reads past the end of an internal table when one is exceeded — at `hdist_th = 4294967295` that was measured to crash the process.
- `tau` (UINTEGER, default 2): Hamming distance threshold for the placement filter. Must not exceed `hdist_th`, and is rejected at bind time if it does. krepp's CLI refuses the same combination; the library path this function uses would instead read past the end of a `hdist_th + 1` element histogram.
- `chisq` (DOUBLE, default 2.706): Chi-square cutoff for distinguishing candidate edges. Must be positive, and is rejected at bind time if it is not (krepp's CLI applies the same constraint); a non-positive cutoff discards every candidate and returns nothing. The default is the 90th percentile of the chi-square distribution with 1 degree of freedom, i.e. a significance level of 0.10. (krepp's own help text calls this "alpha = 90%"; alpha conventionally names the significance level, so read it as the percentile.)
- `multi` (BOOLEAN, default true): Report every candidate edge rather than only the best one. How `multi=false` chooses between equally scored candidates is under **Reproducibility** below.
- `filter` (BOOLEAN, default true): Drop placements without enough *k*-mer support.
- `batch_size` (BIGINT, default 2048, the DuckDB vector size): Queries per unit of work. Each thread places one batch at a time, so a call whose queries fit in fewer batches than there are threads leaves the rest idle. Lower it for a few thousand long queries, such as assembled contigs. Must be at least 1. It changes how the work is split, not the placements. A batch, and its placements, are held in memory while it is placed, so a `batch_size` near the relation's row count holds the whole relation at once.
- `batch_bases` (BIGINT, default none): Also cap each batch at this many bases of `sequence1`: a query that would take a batch past the limit starts the next one, and a query longer than the limit is a batch of its own. Where query lengths vary widely, a row count alone can put most of the bases in a few batches; this caps them without shrinking batches of short reads. Must be at least 1. When both are given, a batch closes at whichever limit it reaches first.

  ```sql
  -- 3,000 contigs of 30,000 bases: 91 batches of up to 33 contigs, where batch_size alone gives 2.
  SELECT * FROM place_krepp(query_table := 'contigs', index_path := 'idx', batch_bases := 1000000);
  ```

**Output schema:**

- `fragment` (same type as the query relation's `read_id`: VARCHAR, BIGINT or UUID): The `read_id` of the placed query, so it joins back to `query_table` without a cast
- `edge_num` (BIGINT): Edge of the backbone tree the placement sits on
- `likelihood` (DOUBLE): Log likelihood of the placement
- `like_weight_ratio` (DOUBLE): Likelihood weight ratio. Sums to 1 across one fragment's rows **with `multi` on**; with `multi=false` the single row keeps its share of a total computed over all the candidates that were discarded, so it is below 1 whenever there was more than one. It is a distribution over the candidate edges of one read, so aggregate it per `fragment` (or per `edge_num` across reads) — a bare `sum(like_weight_ratio)` over the whole table is not a meaningful quantity.
- `distal_length` (DOUBLE): Distance from the distal (child) end of the edge to the attachment point, always within the edge. With `b` the edge's branch length (0 if it has none), `d_x` the read's Jukes-Cantor distance to the edge's child node, and `d_y` its distance to the parent node: `b·d_x/(d_x + d_y)`, or `b/2` when both distances are 0 (krepp's `compute_branch_lengths`, `ext/krepp/src/query.hpp`). krepp has a finite `d_y` when it estimated a distance for the parent node, which does not require the parent's own edge to be among the output rows; with a single matched node it has none, and 0.33 is used in its place. So `distal_length` depends only on `b`, `d_x` and `d_y`: reads on one edge get the same value when those agree, and on an edge whose length is 0 or missing it is 0.
- `pendant_length` (DOUBLE): Length of the branch joining the read to the attachment point, never negative: `max(d_x − distal, d_y − (b − distal))` when krepp has `d_y`, `d_x − distal` when it does not. When that comes out negative, krepp uses instead the read's smallest Jukes-Cantor distance to a matched leaf below the edge, or 0 if there is none.
- `distance` (DOUBLE): krepp's estimated distance to the placement. Not part of jplace; `read_jplace` has no equivalent column.

**Behavior:**

- One row per candidate edge, so rows are *not* one-to-one with reads. With `multi` off there is at most one row per read.
- Reads that krepp cannot support are absent from the output entirely, so `fragment` is a subset of the input `read_id`s.
- Sequences shorter than the index's *k* are skipped, with one warning per `place_krepp` call — not one per skipped sequence (see [`miint_warnings`](utilities.md)). A sequence containing anything outside the IUPAC nucleotide alphabet raises rather than being silently dropped.
- RNA input is accepted: `U`/`u` are rewritten to `T`/`t` before krepp sees them, because krepp treats uracil as an ambiguous base and an untouched RNA read would place nothing.
- Reads are placed on all of DuckDB's threads, and rows come out in no fixed order. Add an `ORDER BY` when the order matters.
- The index is loaded once **per call** and shared across that call's threads; indexes routinely run to tens of gigabytes. Its k-mer table, offset array and record file are memory-mapped rather than read into memory, krepp's default since v0.11.1, which miint keeps: pages come from the files as placement touches them, and two `place_krepp` calls map the same files instead of each reading a copy. With the earlier pin each call read its own copy, and a process placing 100 sequences against a 186 GiB index was killed at a 160 GB memory limit in 5 of 5 runs. The tree and the rest of the index are still built per call. Concurrent calls on the same index have run within the memory of one mapped copy. Two rules follow from the mapping:
  - Do not change, rewrite or truncate an index's files while a call is using them.
  - Do not place against an index on a network filesystem. Copy it to local disk first.

**Reproducibility:** repeated calls on the same reads and index return the same rows, identical in every column, `like_weight_ratio` included, with `multi` on or off, on one thread or eight. How krepp achieves this, with the code sites, is under "Placement output is reproducible" in [`docs/internals/embedded-tools.md`](internals/embedded-tools.md). Measured on krepp v0.12.3 (macOS arm64):
- The toy index that `run_tests.sh` builds with krepp's CLI: 5 processes, each placing twice with `multi` on and twice with it off. All 10 `multi` calls returned the same 403 rows, and all 10 `multi=false` calls the same 92.
- An index built with `krepp_index_create` from 1,000 tips of the Greengenes2 2024.09 backbone (959 marker-length sequences of about 1.5 kb and 41 genomes), placing 20,000 reads of 150 bp. With `multi=false`, 3 runs on one thread and 2 on eight returned the same 19,998 rows in every column, with each read on the same edge as krepp's own CLI. With `multi` on, runs on one thread and on eight returned the same 330,863 rows in every column.

A fixed tie-break makes the answer consistent, not more accurate. A read that matches several references equally well is placed on the same one every time, the one krepp's ordering picks: with `multi=false`, the candidate with the larger clade, then the lower `d_llh`, then the lower edge number.

**Examples:**
```sql
-- Place reads from a FASTQ against a prebuilt index
CREATE TABLE reads AS
SELECT read_id, sequence1 FROM read_fastx('queries.fq');

SELECT * FROM place_krepp(query_table='reads', index_path='index_toy');

-- One row per read: the highest like_weight_ratio, ties to the lower edge.
-- multi=false also returns one row per read, but by krepp's own ranking
-- (see Reproducibility above).
SELECT DISTINCT ON (fragment) fragment, edge_num, like_weight_ratio
FROM place_krepp(query_table='reads', index_path='index_toy')
ORDER BY fragment, like_weight_ratio DESC, edge_num;

-- An index built without a guide tree needs the backbone supplied
SELECT * FROM place_krepp(
    query_table='reads',
    index_path='index_notree',
    newick_path='backbone.nwk');

-- Feed placements into tree_resolve_placement, which names the same
-- quantities differently
CREATE TABLE placements AS
SELECT fragment AS fragment_id, edge_num AS edge_id,
       like_weight_ratio, distal_length, pendant_length
FROM place_krepp(query_table='reads', index_path='index_toy');

SELECT * FROM tree_resolve_placement('ref_tree', 'placements');
```

**Availability:** built when `MIINT_ENABLE_KREPP` is on, which excludes WASM and Windows. Check with `SELECT * FROM miint_versions() WHERE library = 'krepp';`, which reports the `git describe --tags --dirty --always` output that the build records for the submodule: `v0.12.3` for the current pin, which is that tag, `e6de5de` when the checkout lacks the tag, and `-dirty` appended when the submodule has local changes. krepp's own version string for this pin is also v0.12.3. That string is the `krepp-version` row, and it is what an index records as `krepp version:` in each partial's `metadata*.txt`, so a caller loading a prebuilt index can compare the two before placing:

```sql
SELECT regexp_extract(content, '(?m)^krepp version: ([^\r\n]*)', 1) AS index_version,
       (SELECT version FROM miint_versions() WHERE library = 'krepp-version') AS miint_krepp_version
FROM read_text('/path/to/index/metadata*.txt');
```

A mismatch means the index was written by a different krepp. A match is not proof of compatibility: krepp's `VERSION` does not change with every commit, and two commits reporting the same string have written incompatible indexes (see the krepp section of [`docs/internals/embedded-tools.md`](internals/embedded-tools.md)). The `.txt` is optional to krepp (it loads a partial without one), so a partial missing it has no recorded version and returns no row from the query above.

### Build a krepp index

Build the index [`place_krepp`](#phylogenetic-placement-krepp) reads, from relations already in the database. The same linked krepp writes it and reads it, so the writer's version and the reader's version cannot drift apart — which matters more here than it sounds: an index written by a different krepp is *misread* rather than rejected (v0.9.0 swapped the recursion branches in `Node::generate_tree`), and as of 2026-11-23 bioconda's newest krepp is 0.12.1, older than the v0.12.3 (`e6de5de`) this links.

**Function signature**:

`krepp_index_create(sequence_table, output_path [, tree_table | newick_path, k, w, h, m, r, frac, sdust_t, sdust_w, threads])`

**Parameters:**

- `sequence_table` (VARCHAR, required, positional): Name of a table or view holding the reference sequences. Requires `read_id` and `sequence1` columns, the same contract as the aligners and [`save_bowtie2_index`](alignment_reference.md); `read_id` may be VARCHAR, BIGINT or UUID, as it may for `place_krepp`'s `query_table`.

  **Every distinct `read_id` becomes one krepp reference, and every row carrying that `read_id` becomes one record inside it.** A multi-contig genome is therefore just several rows sharing a `read_id` — there is no separate mapping table. Reassemble chunked storage first, e.g. `SELECT feature_id AS read_id, string_agg(chunk_data ORDER BY chunk_index) AS sequence1 FROM chunks GROUP BY feature_id`.
- `output_path` (VARCHAR, required, positional): Directory to write the index into. It may be absent, empty, or already hold other residues of the **same** index built with `frac := false`, which is how one build is split across jobs (see `m`, `r` and `frac` below). A different index, the same residue again, a second `frac := true` partial, an incomplete partial, or files with no complete partial beside them are refused, because krepp writes files whose names encode the resolved config and never clears what is already there. Files that are not index files — anything with an extension, or a name that does not start with `cmer-`, `crecord-`, `inc-`, `metadata-`, `tree-` or `reflist-` — are not inspected, so beside a complete partial they stay where they are and the build goes ahead. Nothing is deleted.
- `tree_table` (VARCHAR): Name of a table or view holding the backbone tree in [`read_newick`](reading.md#newick)'s row shape (`node_index`, `parent_index`, `name`, `branch_length`, `edge_id`). **This is the form to prefer.** The tree never becomes a file the caller has to render, so the formatting hazards listed under `place_krepp`'s `newick_path` do not apply — there is no indentation, no CRLF, no `[&R]` marker to get wrong. Its shape is still krepp's to refuse: a node with one child, such as a [name-holder](#name-holders), is an error (see "Behavior"). An `edge_id` column is carried through the build and comes back verbatim as `place_krepp`'s `edge_num`.
- `newick_path` (VARCHAR): Backbone tree as a Newick file, for callers who already have one. Held to the same formatting strictness `place_krepp` applies to its own `newick_path`, and checked before krepp sees it. Its shape is left to krepp, as `tree_table`'s is.

  Exactly one of `tree_table` and `newick_path` is required. krepp will build without a backbone — it invents a tree from the reference names and then writes no tree file at all — but `place_krepp` cannot use that index without being handed a separate Newick, so the no-tree case is refused here rather than left as a trap.
- `k` (INTEGER, default 29): *k*-mer length. krepp requires 19 ≤ *k* ≤ 31.
- `w` (INTEGER, default *k* + 6): Minimizer window. Must be at least *k*.
- `h` (INTEGER, default *k* − 16): Number of LSH positions. krepp requires 9 ≤ *h* ≤ 15, and *h* ≥ *k* − 16.
- `m` (INTEGER, default 4), `r` (INTEGER, default 1), `frac` (BOOLEAN, default true): Partitioning of the *k*-mer space, exactly as krepp's `--m`, `--r` and `--frac`. `m` must be at least 1 and `r` less than `m`. These decide the index's filename suffix (`-m4r1-frac`).

  **`r` means different things depending on `frac`, and only one of them partitions.** With `frac := false`, a *k*-mer is indexed when `LSH(x) mod m == r`, so each `r` is a disjoint slice. With `frac := true` — the default, matching krepp's own — the test is `LSH(x) mod m <= r` (`ext/krepp/src/rqseq.cpp:126`), making `r` a cumulative **threshold**: `r := 2` contains everything `r := 1` contains and more, and the partial is registered under every residue from 0 to `r` (`ext/krepp/src/index.cpp:211-219`). Measured on the 25-genome corpus in `ext/krepp/test` at `m := 4` and the default `k`, `total_num_kmers` runs 8,675,085 / 13,491,823 / 17,366,632 for `r` = 1 / 2 / 3 — `r := 3` already spans the whole space. krepp refuses to load two `frac := true` partials that differ in `r` (`LSHF::check_compatible`, `ext/krepp/src/lshf.cpp:161-168`), so a `frac := true` index is a single partial: `krepp_index_create` refuses to add a second one to an `output_path`, and `place_krepp` refuses a directory holding two.

  Use `frac := true` to **downsample** a single index (`m := 32, r := 16` keeps roughly half the *k*-mers), and `frac := false` to **split one build across jobs**. Only the second indexes a corpus too large for one pass.
- `sdust_t` (INTEGER, default 0), `sdust_w` (INTEGER, default 0): SDUST low-complexity masking threshold and window. Both 0 disables masking; krepp warns that enabling it makes its subsampling model slightly inaccurate.
- `threads` (INTEGER, default 1, maximum 256): Threads krepp spreads the build over. Available only when the extension was built with an OpenMP runtime present — `SELECT * FROM miint_versions() WHERE library = 'krepp-openmp'` returns a row when it was. On a build without one, `threads := 1` is accepted and anything larger is **refused rather than clamped**, because a thread count that is quietly ignored is indistinguishable from a slow machine. The 256 ceiling is a guard rail, not a tuning limit: krepp passes the value to `omp_set_num_threads` unclamped, and when the runtime cannot create that many threads it aborts the process rather than failing the call.

  Which files a threaded build changes: krepp merges each node's children in whatever order their tasks finish, so the colour arrays (`cmer`'s subset column, and `crecord`) differ between a serial and a threaded build. The *k*-mers indexed and the bucket each lands in do not — `inc-m4r1-frac` was byte-identical across 1 and 4 threads, and `total_num_kmers` was unchanged. Note that no two builds are byte-identical across *every* file regardless of thread count, because `metadata-*.txt` records a build timestamp. Whether `place_krepp` returns the same rows from a serial and a threaded build of the same references has not been measured.

  Scaling is sublinear and flattens early. Measured through `krepp_index_create` on a ten-core Apple M1 Max over the 25-genome corpus in `ext/krepp/test`, one run per point: about 10.1 s at one thread, 5.0 s at four, 4.6 s at eight.

**Output schema:** one row.

- `output_path` (VARCHAR): The directory written.
- `k`, `w`, `h` (INTEGER): The resolved parameters, **read back from the index krepp wrote** rather than echoed from the request — so a `w` or `h` left to default reports what was actually derived.
- `num_references` (BIGINT): Distinct `read_id`s indexed.
- `status` (VARCHAR): `'ok'`. Failures raise.

**Name matching is the failure this function exists to catch.** krepp builds by walking the backbone tree and looking each tip up in its reference map, so the two name sets decide what ends up in the index:

| Case | krepp alone | `krepp_index_create` |
|---|---|---|
| A reference the tree does not name | Never visited. Absent from the index, with no message of any kind | **Raises**, naming up to five of them |
| A tree tip with no reference | Prints `Genome skipped:` to stderr, which nothing in a SQL session sees | Warns with the count (see [`miint_warnings`](utilities.md)) and continues — a backbone wider than the reference set is legitimate |

A reference name that Newick would have to quote (whitespace, or one of `()[]{},:;'"`) is also rejected: it would reach krepp quoted in the tree and bare in the map, and krepp matches the two by string equality, so the reference would silently contribute nothing. So is a name starting with `>` or `@`: krepp decides whether its input is a reference map or a FASTA from the first byte of the file, and the map's first line starts with a reference name.

**Building one index across several jobs.** Point every job at the same `output_path`, hold `k`, `w`, `h`, `m` and `frac` fixed, pass `frac := false`, and give each job a different `r`. `krepp_index_create` will add a partial to a directory that already holds others of the same index, and refuses to overwrite an `r` that is already there, to mix two hash configurations, or to add a partial whose `k`, `w` or `h` disagrees with what is on disk. `place_krepp` then reads the whole directory as one index. Jobs may run concurrently, but no two may be given the same `r` — the acceptance check is not atomic with krepp's write, so a duplicated residue is not caught.

**Example:**

```sql
-- References as rows: one row per contig, the genome id as read_id.
CREATE TABLE refs AS
SELECT regexp_extract(filepath, '([^/]+)\.fna$', 1) AS read_id, sequence1
FROM read_fastx('genomes/*.fna', include_filepath := true);

-- The backbone, with edge ids of our own that must survive to placement.
CREATE TABLE backbone AS SELECT * FROM read_newick('backbone.nwk');

SELECT * FROM krepp_index_create('refs', 'my_index', tree_table := 'backbone',
                                 k := 27, w := 35, h := 11);
-- my_index  27  35  11  25  ok

SELECT * FROM place_krepp(query_table := 'reads', index_path := 'my_index');
```

**Behavior:**

- **The build is single-threaded unless you ask otherwise.** krepp parallelises its index build with OpenMP; whether those regions are compiled in depends on an OpenMP runtime being present at build time. Where one was, `threads` (above) spreads the build; where one was not, the pragmas are off and `threads := 1` is the only accepted value. `SELECT * FROM miint_versions() WHERE library = 'krepp-openmp'` returns a row on a build that has them.
- **krepp writes progress to stderr** — one line per tree node — which appears in the terminal rather than in the query result.
- **The index depends on the order rows arrive in.** krepp's k-mer extraction for one reference is sensitive to the order of the records inside that reference's FASTA, and those records are written in the order `sequence_table` yields them — which SQL does not guarantee without an `ORDER BY`. Measured on a two-reference fixture, the same three rows grouped by `read_id` produce a k-mer table 8 bytes (one k-mer) larger than the same rows interleaved. The indexes are equally valid; they are not byte-identical. Add an `ORDER BY` to `sequence_table` if you need a reproducible artifact.
- The function materialises one FASTA per reference in a temporary directory (under `$TMPDIR`) and hands krepp a `name -> path` map, because that is the only shape krepp's builder accepts *with* a guide tree: handed a single FASTA it switches to per-sequence mode, where each record is its own reference and a guide tree is refused outright. The temporary directory is removed when the call finishes, successfully or not. One file is open at a time, so the descriptor cost does not grow with the reference count; rows sharing a `read_id` that are not adjacent cost an extra open apiece, so grouping them pays.
- **Reference sequences are held to the IUPAC nucleotide alphabet** (`ACGTURYKMSWBDHVN`, either case) — the same rule [`place_krepp`](#phylogenetic-placement-krepp) applies to queries, for two reasons rather than one. A byte above 127 is read as N by krepp (its nucleotide table maps every byte from 0x80 up to N), so it would be indexed as an ambiguous base rather than reported. And a newline followed by `>` inside a sequence would open a *second* FASTA record in that reference's file, which krepp neither rejects nor notices: it folds every record in a reference's file into the same tree leaf, so the reference would silently carry k-mers from content no row claimed. Offending rows raise, naming the byte and its offset.
- **A non-NULL `sequence2` raises.** A krepp reference is a single sequence; handed a paired-end relation, indexing only `sequence1` would build a plausible index from half the data and report `status = 'ok'`. The column may exist as long as every value is NULL — the same contract the aligners' subject tables use.
- Fatal errors inside krepp — an out-of-range `k`, a tree krepp refuses (a node with one child, two nodes sharing a name, `{N}` edge numbers on only some nodes), an unreadable input — are reported as SQL errors carrying krepp's own message. Without that, krepp's `error_exit` is a `std::exit` that would take the DuckDB process down with no error at all.

**Availability:** built when `MIINT_ENABLE_KREPP` is on, which excludes WASM and Windows. Check with `SELECT 1 FROM duckdb_functions() WHERE function_name = 'krepp_index_create';`.

### Resolve placements

Resolve phylogenetic placements into a reference tree, returning a fully resolved tree with placed fragments as new tips. This exposes the `insert_fully_resolved` algorithm as a SQL-accessible table function.

**Function signature**:

`tree_resolve_placement(tree_table, placements_table)`

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in `read_newick` schema (requires `node_index` and `parent_index` columns; `name`, `branch_length`, `edge_id` are optional), with `name` VARCHAR, BIGINT or UUID and an optional `label` (VARCHAR) column (see "Tree tables" under [Newick](reading.md#newick))
- `placements_table` (VARCHAR): Name of a table or view containing placement data: `fragment_id`, `edge_id` (BIGINT, INTEGER, UBIGINT or UINTEGER), and `like_weight_ratio`, `distal_length` and `pendant_length` (each DOUBLE or FLOAT). A fragment's id names the tip it becomes, so its type depends on the tree's `name`:
    - a VARCHAR tree takes a `fragment_id` of VARCHAR, BIGINT or UUID, as a `read_id`, so `place_krepp`'s `fragment` of any id type can be used; the placed tip is named with its text;
    - a BIGINT or UUID tree takes a `fragment_id` of its own type.

**Output schema:** Same as [`read_newick`](reading.md#newick) (without filepath):

- `node_index` (BIGINT): 0-based index of node in resolved tree. Original nodes keep their relative order and the nodes created for placements are numbered after all of them, so the output is **not** in `read_newick`'s postorder numbering.
- `name` (the tree's type: VARCHAR, BIGINT or UUID): Node name (placed fragments use their fragment_id as name; the internal node a placement creates is unnamed: `''` in a VARCHAR tree, NULL in a BIGINT or UUID tree)
- `branch_length` (DOUBLE, nullable): Branch length
- `edge_id` (BIGINT, nullable): Edge identifier (NULL for newly created nodes)
- `parent_index` (BIGINT, nullable): Parent node's node_index (NULL for root)
- `is_tip` (BOOLEAN): Whether node is a tip/leaf
- `label` (VARCHAR, nullable), last, when the tree has one: each original node keeps its label; the nodes a placement creates have none

**Behavior:**

- Reads tree data from the tree table and builds a `NewickTree`
- Reads placements and inserts each fragment as a new tip on the specified edge
- Each placement creates 2 new nodes: an internal node (splitting the edge) and a fragment tip
- Deduplicates placements by `fragment_id`, preferring the higher `like_weight_ratio` and, between ratios within 1e-9 of each other, the lower `pendant_length`; the kept placement is not always the one with the highest ratio (see Reproducibility below)
- Multiple placements on the same edge are sorted by `distal_length` and inserted as a chain
- Preserves original tip-to-tip distances in the tree
- Works with both tables and views for either parameter
- For a VARCHAR tree without `label`, the schema is UNION ALL-compatible with `read_newick`

**Reproducibility:** The resolved tree is a function of the placement rows, not
of the order they arrive in or of how they hash. Two things secure that.

The placements table is read in a pinned order (`fragment_id`,
`like_weight_ratio DESC`, `pendant_length`, `edge_id`), because deduplication
compares `like_weight_ratio` with a 1e-9 tolerance and "within tolerance" is not
transitive — `a ~ b` and `b ~ c` do not imply `a ~ c` — so a single greedy pass
over unordered rows can keep a different survivor each time. Note that this pins
which row survives without making it the highest `like_weight_ratio`: a chain of
rows each within tolerance of the next walks the pass down to the lowest
`pendant_length` in the chain, which may sit outside tolerance of the maximum.

Edge grouping and chain order are then keyed on the data itself — edges in
`edge_id` order, placements within an edge by `distal_length` then `fragment_id`'s text
— rather than on `std::unordered_map` iteration, whose order is unspecified and
varies with insertion order and standard-library implementation. The
`fragment_id` tiebreak matters because a placer reporting one position per edge
leaves `distal_length` tied across every fragment sharing that edge; measured on
`place_krepp` output, 735 of 735 edges had a single distinct `distal_length`.

**Examples:**
```sql
-- Basic workflow: load tree, load placements, resolve
CREATE TABLE ref_tree AS
SELECT * FROM read_newick('reference.nwk');

CREATE TABLE placements AS
SELECT * FROM (VALUES
    ('seq1', 0::BIGINT, 0.95::DOUBLE, 0.05::DOUBLE, 0.001::DOUBLE),
    ('seq2', 1::BIGINT, 0.80::DOUBLE, 0.10::DOUBLE, 0.002::DOUBLE)
) AS t(fragment_id, edge_id, like_weight_ratio, distal_length, pendant_length);

SELECT * FROM tree_resolve_placement('ref_tree', 'placements');

-- Full jplace workflow: extract tree and placements from jplace file
CREATE TABLE jplace_tree AS
SELECT * FROM read_jplace_newick('results.jplace');

CREATE TABLE jplace_placements AS
SELECT fragment AS fragment_id, edge_num::BIGINT AS edge_id,
       like_weight_ratio, distal_length, pendant_length
FROM read_jplace('results.jplace');

-- Resolve and inspect the result
SELECT name FROM tree_resolve_placement('jplace_tree', 'jplace_placements')
WHERE is_tip = true
ORDER BY name;

-- Write resolved tree to Newick format
COPY (
    SELECT node_index, name, branch_length, edge_id, parent_index
    FROM tree_resolve_placement('ref_tree', 'placements')
) TO 'resolved.nwk' (FORMAT NEWICK);

-- Use a view for filtered placements
CREATE VIEW confident_placements AS
SELECT * FROM jplace_placements WHERE like_weight_ratio > 0.8;

SELECT COUNT(*) FROM tree_resolve_placement('jplace_tree', 'confident_placements')
WHERE is_tip = true;
```

**Error conditions:**

- Tree table or placements table does not exist
- Tree table missing required `node_index` or `parent_index` columns
- The tree's `name` is not VARCHAR, BIGINT or UUID, or its `label` is not VARCHAR; or either has changed type since the query was planned (a view under a prepared statement), when the tree is read
- On a BIGINT or UUID tree, a `fragment_id` of another type, when the query is planned and again when the placements are read
- Placements table missing required columns (`fragment_id`, `edge_id`, `like_weight_ratio`, `distal_length`, `pendant_length`), or a column of another type than listed above, when the query is planned and again when the placements are read
- Placement references an `edge_id` not present in the tree
- `distal_length` exceeds the edge's branch length
- Negative `distal_length` or `pendant_length`

<!-- BEGIN REFERENCE: tree_promote_to_multifurcation -->
### Promote to multifurcation

Move a node's taxonomy label up past the fragments placed on its edge, so they take its name (tax2tree's promote_to_multifurcation).

Placements are resolved into a tree after it is decorated (see [Name-holders](#name-holders), "Where it fits"). The fragments placed on the edge above a named node then sit beside it, under the unnamed nodes [`tree_resolve_placement`](#resolve-placements) creates, and their lineages miss its name. This function moves the name up to them.

**Function signature**:

`tree_promote_to_multifurcation(tree_table, fragments_table, ignore_missing := false)`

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

**Differences from tax2tree.** Every internal label is read strictly, as [`tree_lineages`](#lineages-from-a-labeled-tree) reads it, before any label moves: one it cannot read (a support value such as `95`, a word such as `gamma`, a rank left out between two named ones) is an error naming the node, where tax2tree skips a name that does not start with a rank letter and moves one that does. A fragment id that is no tip's name is an error unless `ignore_missing := true`, where tax2tree ignores it.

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
<!-- END REFERENCE: tree_promote_to_multifurcation -->

### FastTree

Build an approximately-maximum-likelihood phylogenetic tree from a multiple sequence alignment using [FastTree 2](http://www.microbesonline.org/fasttree/) (Price, Dehal, and Arkin 2010, Mol. Biol. Evol. 27:1641-1650). Returns one row per node (tips and internal nodes) with parent links suitable for joining back to the input or rendering to Newick via `COPY ... (FORMAT 'newick')`.

**Function signature**:
`phylogeny_fasttree(table_name, [options])`

**Architecture:** FastTree is statically linked into a separate process (`gpl-boundary`) that miint launches per query. The daemon is GPL-licensed; miint stays BSD-clean by communicating with it over POSIX shared memory and Arrow IPC. See [`docs/internals/embedded-tools.md`](internals/embedded-tools.md) for the protocol details and process-lifecycle invariants.

**Requirements:**

- The `gpl-boundary` binary must be on `PATH`. Use [`phylogeny_fasttree_available()`](utilities.md#phylogeny_fasttree_available) to check at runtime.

**Parameters:**

- `table_name` (VARCHAR): Name of a table or view containing the input alignment. Must have columns `name` (VARCHAR) and `sequence` (VARCHAR), one row per tip. Minimum 3 sequences (FastTree cannot build a meaningful tree below that). All sequences should be the same length (a true MSA — pad with `-` if needed; see `align_mafft`).

The remaining parameters mirror the FastTree CLI flags. Defaults are the daemon's FastTree defaults; omitted parameters are not emitted into the wire config.

*Sequence type and model:*

- `seq_type` (VARCHAR, default `'auto'`): One of `'auto'`, `'nucleotide'`, `'protein'`. Drives which substitution models are valid.
- `model` (VARCHAR, default `'auto'`): Substitution model. One of `'auto'`, `'jtt'`, `'lg'`, `'wag'` (protein), `'jc'`, `'gtr'` (nucleotide).
- `gtrrates` (DOUBLE[], optional): GTR rate parameters (6 entries: AC, AG, AT, CG, CT, GT, all ≥ 0). Only valid with `model='gtr'`.
- `gtrfreq` (DOUBLE[], optional): GTR base frequencies (4 entries: A, C, G, T, all ≥ 0). Only valid with `model='gtr'`.
- `gamma` (BOOLEAN, optional): Use a discretized gamma distribution for among-site rate variation.
- `cat` (BIGINT, optional, ≥ 1): Number of rate categories for CAT approximation.

*Tree search:*

- `nni` (BIGINT, optional, ≥ 0): Number of NNI rounds. `0` disables NNI.
- `spr` (BIGINT, optional, ≥ 0): Number of SPR rounds (subtree prune-regraft). `0` disables SPR.
- `mlnni` (BIGINT, optional, ≥ 0): Number of ML NNI rounds.
- `mlacc` (BIGINT, optional, ≥ 1): ML accuracy iterations per branch.
- `noml` (BOOLEAN, optional): Skip the ML refinement phase entirely. Mutually exclusive with `mlnni > 0`.
- `slow` (BOOLEAN, optional): Use slower / more accurate neighbor-joining (disables top hits).
- `bionj` (BOOLEAN, optional): Use BIONJ joins. Mutually exclusive with `nj`.
- `nj` (BOOLEAN, optional): Use vanilla NJ joins. Mutually exclusive with `bionj`.

*Top-hits heuristics:*

- `top` (BOOLEAN, optional): Force top-hits heuristics on.
- `notop` (BOOLEAN, optional): Force top-hits heuristics off.
- `topm` (DOUBLE, optional, > 0): Top-hits multiplier (typical: `1.0`-`2.0`). Only meaningful when top hits are enabled (rejected if `notop=true` or `slow=true`).

*Bootstrap / support:*

- `bootstrap` (BIGINT, optional, ≥ 0): Number of resamples for SH-test branch support. `0` disables. Mutually exclusive with `nosupport=true`.
- `nosupport` (BOOLEAN, optional): Suppress branch support output. Mutually exclusive with `bootstrap > 0`.

*Pseudocounts (low-confidence trees):*

- `pseudo` (BOOLEAN, optional): Enable pseudocounts.
- `pseudo_weight` (DOUBLE, optional, ≥ 0): Pseudocount weight. Requires `pseudo=true`.

*Misc:*

- `seed` (BIGINT, optional): RNG seed. Pin for reproducibility (combine with `threads=1`).
- `threads` (BIGINT, optional, ≥ 1): Thread count. **Output is non-deterministic across thread counts** — FastTree's parallel NJ/NNI/SPR sections produce floating-point variation. Force `threads=1` for reproducibility.
- `verbose` (BOOLEAN, optional): Forward FastTree's diagnostic output to the daemon log.
- `quote` (BOOLEAN, optional): Quote tip names in the rendered Newick (when going through `COPY FORMAT 'newick'`).

**Cross-parameter validation rules** (raised at SQL bind time, before any process spawn):

| Constraint | Error |
|---|---|
| `bootstrap > 0` + `nosupport=true` | "bootstrap=N cannot be combined with nosupport=true" |
| `pseudo_weight` without `pseudo=true` | "pseudo_weight requires pseudo=true" |
| `mlnni > 0` + `noml=true` | "mlnni=N cannot be combined with noml=true" |
| Protein model + `seq_type='nucleotide'` | "model='X' is a protein model and cannot be combined with seq_type='nucleotide'" |
| Nucleotide model + `seq_type='protein'` | "model='X' is a nucleotide model and cannot be combined with seq_type='protein'" |
| `gtrrates` / `gtrfreq` without `model='gtr'` | "gtrrates/gtrfreq are only valid with model='gtr'" |
| `bionj=true` + `nj=true` | "bionj=true and nj=true are mutually exclusive" |
| `top=true` + `notop=true` | "top=true and notop=true are mutually exclusive" |
| `slow=true` + `top=true` | "slow=true disables top hits; cannot also set top=true" |
| `topm` + (`notop=true` or `slow=true`) | "topm is only meaningful when top hits are enabled" |
| `fastest=true` | Currently rejected — the embedded library API is a strict subset of the CLI's `-fastest`. Will be supported once the upstream surface catches up. |

**Output schema:**

| Column | Type | Description |
|--------|------|-------------|
| `node_index` | BIGINT | 0-based row index, also the node identifier within this tree |
| `parent_index` | BIGINT (nullable) | `node_index` of this node's parent; `NULL` for the root |
| `edge_id` | BIGINT (nullable) | Edge identifier (matches the `{N}` placement notation, when used with `read_jplace`) |
| `branch_length` | DOUBLE (nullable) | Length of the edge from this node to its parent (NULL on the root) |
| `support` | DOUBLE (nullable) | SH-like branch support in `[0,1]` when `bootstrap > 0`; NULL otherwise |
| `is_tip` | BOOLEAN | True if this is a leaf (tip) node |
| `name` | VARCHAR (nullable) | Tip name (matches the input `name` column) for tips; NULL or empty for internal nodes |
| `n_children` | BIGINT | Number of direct children (0 for tips, 2 for binary internals, 3 for the unrooted root) |

The schema is `UNION ALL`-compatible with `read_newick` if you select `node_index, parent_index, name, branch_length, edge_id, is_tip` (i.e., drop `support` and `n_children`).

**Behavior:**

- One `gpl-boundary` daemon per query call (no cross-query connection caching yet).
- Sequences are read from `table_name` via a fresh DuckDB connection (avoids re-entrant `context.Query()` deadlock — see [`docs/internals/reading-tables-views.md`](internals/reading-tables-views.md)).
- The full alignment is materialized in shared memory and submitted as a single Arrow IPC batch (FastTree is not a streaming algorithm).
- The daemon is sent SIGTERM in the function's destructor; SIGKILL after a 30 × 10ms grace period if it doesn't exit cleanly.
- FastTree's text output uses `%.9f` for branch lengths; miint's intermediate Arrow representation is full IEEE-754 double precision. Round-trip parity to the CLI binary is verified in `test/sql/phylogeny_fasttree_parity.test`.

**Examples:**

```sql
-- Basic workflow: align with MAFFT, then build a tree
CREATE TABLE seqs AS SELECT read_id AS name, sequence1 AS sequence FROM read_fastx('16s.fasta');

-- Default tree (auto-detected seq_type, FastTree defaults for everything else)
SELECT * FROM phylogeny_fasttree('seqs');

-- Reproducible run: pin seed and force threads=1
SELECT * FROM phylogeny_fasttree('seqs', seed := 42, threads := 1);

-- Nucleotide GTR with branch support from 100 bootstraps
SELECT * FROM phylogeny_fasttree(
    'seqs',
    seq_type := 'nucleotide',
    model := 'gtr',
    bootstrap := 100,
    seed := 42
);

-- GTR with explicit rate parameters
SELECT * FROM phylogeny_fasttree(
    'seqs',
    seq_type := 'nucleotide',
    model := 'gtr',
    gtrrates := [1.0, 2.5, 1.0, 1.0, 2.5, 1.0],
    gtrfreq  := [0.25, 0.25, 0.25, 0.25]
);

-- Render the tree to a Newick file
COPY (
    SELECT node_index, parent_index, name, branch_length, edge_id
    FROM phylogeny_fasttree('seqs', seed := 42, threads := 1)
) TO 'tree.nwk' (FORMAT 'newick');

-- Tip-only summary
SELECT name, branch_length AS terminal_branch_length
FROM phylogeny_fasttree('seqs', seed := 42)
WHERE is_tip
ORDER BY branch_length DESC;

-- Pipeline: align → tree → resolve placements (round-trip via read_newick)
COPY (
    SELECT node_index, parent_index, name, branch_length, edge_id
    FROM phylogeny_fasttree('seqs', seed := 42, threads := 1)
) TO 'ref.nwk' (FORMAT 'newick');

CREATE TABLE ref_tree AS SELECT * FROM read_newick('ref.nwk');
SELECT * FROM tree_resolve_placement('ref_tree', 'placements');
```

**Error conditions:**

- `gpl-boundary` not on PATH (use `phylogeny_fasttree_available()` to gate)
- Input table does not exist or is missing `name` / `sequence` columns
- Fewer than 3 input sequences
- Any of the cross-parameter rules above
- Daemon process exits non-zero or returns a non-OK protocol response (exit message includes the daemon's stderr)

**Reproducibility:** With `threads=1` and a fixed `seed`, the tree is bit-deterministic across runs of the same `gpl-boundary` build. With `threads>1`, FastTree's parallel sections produce floating-point variation in branch lengths and (rarely) topology — pin `threads=1` for deterministic output.

### Independent contrasts (PIC)

Compute Felsenstein's (1985) **phylogenetic independent contrasts** for one or more numeric per-tip traits over a tree. Per-tip traits are not statistically independent — related tips share evolutionary history — so naively correlating two traits across tips is biased. Independent contrasts is the standard correction: it transforms the correlated tip values into `n-1` contrasts that are independent and identically distributed under a Brownian-motion model, which can then be correlated or regressed (through the origin) in downstream SQL.

Reference: Felsenstein, J. (1985) "Phylogenies and the Comparative Method." *The American Naturalist* 125(1):1–15.

**Function signature**:

`phylo_independent_contrasts(tree_table, traits_table)`

**Parameters:**

- `tree_table` (VARCHAR): Name of a table or view containing tree data in [`read_newick`](reading.md#newick) schema (requires `node_index` and `parent_index`; `name` and `branch_length` are needed for a meaningful contrast; `edge_id` optional). The tree must be **strictly bifurcating** with **finite, non-negative branch lengths** (see requirements below).
- `traits_table` (VARCHAR): Name of a table or view in **long form** with columns `name`, `trait`, `value`:
    - `name`: the tip identifier, matched to the tree's tip labels. Type-flexible — `VARCHAR`, `UUID`, and `BIGINT` are all accepted and matched to tip labels by their canonical text form (the same posture as `read_id` elsewhere), so a numeric or UUID feature key works directly.
    - `trait` (VARCHAR): the trait name; one trait is computed per distinct value.
    - `value` (DOUBLE): the numeric trait value for that tip.

  Every trait must cover **exactly** the tree's tip set — no missing tips, no extra names, no `NULL` values. To analyze a subset of tips, [`shear_tree`](#shear-subset-to-tips) the tree to those tips first: pruning re-sums branch lengths, which changes the contrasts, so it cannot be skipped by simply omitting tips from the traits.

**Output schema:** long form, one row per (internal node, trait):

| Column | Type | Description |
|--------|------|-------------|
| `node_index` | BIGINT | The input tree's `node_index` for the internal node at which the contrast is computed |
| `trait` | VARCHAR | The trait name |
| `contrast` | DOUBLE | The standardized independent contrast `(X_i − X_j) / sqrt(v_i + v_j)` |
| `ancestral_estimate` | DOUBLE | The reconstructed (inverse-variance-weighted) trait value at the node |
| `contrast_variance` | DOUBLE | `v_i + v_j`, the contrast's expected variance (a property of the tree, identical across traits) |

For a rooted bifurcating tree with `n` tips there are `n-1` internal nodes and thus `n-1` contrasts per trait.

**Behavior / semantics:**

- Computed by Felsenstein's post-order pruning. At each internal node with children `i`, `j` and variance-extended branch lengths `v_i`, `v_j`: `contrast = (X_i − X_j)/sqrt(v_i+v_j)`; the ancestral estimate is the inverse-variance-weighted mean `(X_i·v_j + X_j·v_i)/(v_i+v_j)`; and the node's branch length is extended by `(v_i·v_j)/(v_i+v_j)` for use higher in the tree.
- **The sign of a contrast is arbitrary** — it depends on which child is `i` vs `j` (here, `node_index` order). This is why the standard two-trait analysis is a regression *through the origin* over the paired contrasts (or a correlation after fixing one axis's sign). Results are reproducible: child order follows `node_index`.
- `contrast_variance` is identical across traits for a given node, which is what makes multi-trait computation cheap (the tree is validated and its variances precomputed once).
- The two-trait correlation / regression is intentionally **not** built in — layer it in SQL over the per-node output (example below).

**Requirements and error conditions:**

- **Strictly bifurcating.** Every internal node must have exactly two children. A polytomy (`> 2` children) errors and points to [`tree_resolve_multifurcations`](#resolve-multifurcations); a unifurcation (`1` child) errors and points to [`shear_tree`](#shear-subset-to-tips). Common gotcha: an *unrooted* Newick tree has a trifurcating root and must be resolved (or rooted) first.
- **Finite, non-negative branch lengths on every non-root edge.** PIC divides by `v_i + v_j`, so an unspecified (`NULL`/NaN) or infinite length errors, and a negative length errors. The root's own branch length is unused. Zero-length internal edges are allowed (e.g. the connectors from `tree_resolve_multifurcations`); only a contrast whose variance `v_i + v_j` is exactly zero (both children zero-length) errors.
- **Trait coverage.** A tip with no trait value, a trait value for a name that is not a tip, a duplicate `(name, trait)` pair, or a `NULL` `value` all error.
- Tip names must be unique (they key the traits); `tree_table` / `traits_table` must exist and have the required columns.

**Examples:**
```sql
-- Tree (must be bifurcating) and per-tip traits in long form.
CREATE TABLE tree AS SELECT * FROM read_newick('tree.nwk');
CREATE TABLE traits AS SELECT * FROM (VALUES
    ('sp1', 'body_mass', 3.2), ('sp2', 'body_mass', 1.1), ('sp3', 'body_mass', 2.7),
    ('sp1', 'metabolic_rate', 0.9), ('sp2', 'metabolic_rate', 0.4), ('sp3', 'metabolic_rate', 0.7)
) AS v(name, trait, value);

-- Contrasts for every trait.
SELECT * FROM phylo_independent_contrasts('tree', 'traits') ORDER BY trait, node_index;

-- Two-trait association via regression THROUGH THE ORIGIN over paired contrasts
-- (through the origin because each contrast's sign is arbitrary).
WITH c AS (SELECT * FROM phylo_independent_contrasts('tree', 'traits'))
SELECT sum(x.contrast * y.contrast) / sum(x.contrast * x.contrast) AS pic_slope
FROM c AS x JOIN c AS y USING (node_index)
WHERE x.trait = 'body_mass' AND y.trait = 'metabolic_rate';

-- If the tree has polytomies, resolve first (see the arbitrariness caveat there).
CREATE TABLE binary_tree AS SELECT * FROM tree_resolve_multifurcations('tree');
SELECT * FROM phylo_independent_contrasts('binary_tree', 'traits');
```

**Cleanroom note:** this is a from-scratch implementation of the algorithm as published in Felsenstein (1985); it does not derive from any GPL comparative-methods package.

### Ancestral states (Brownian motion)

Reconstruct **continuous ancestral states** under a Brownian-motion (BM) model for one or more numeric per-tip traits — the maximum-likelihood estimate of each internal node's trait value, with a variance and 95% confidence interval. This is the sibling of [independent contrasts (PIC)](#independent-contrasts-pic): PIC's per-node `ancestral_estimate` is BM's post-order **down-pass**, which is the true ancestral value only at the root; full reconstruction adds a pre-order **up-pass** so every internal node conditions on the *whole* tree, not just the tips below it.

References: Felsenstein, J. (1985) *The American Naturalist* 125(1):1–15; Schluter, D. et al. (1997) "Likelihood of Ancestor States in Adaptive Radiation." *Evolution* 51(6):1699–1711.

**Function signature**:

`phylo_ancestral_states(tree_table, traits_table)`

**Parameters:**

- `tree_table` (VARCHAR): a table/view in [`read_newick`](reading.md#newick) schema. Unlike PIC, the tree **may be multifurcating** (polytomies are handled directly — no need to `tree_resolve_multifurcations`).
- `traits_table` (VARCHAR): long form `name`, `trait`, `value` — identical to PIC. `name` is type-flexible (`VARCHAR`/`UUID`/`BIGINT`, matched by canonical text); `value` is `DOUBLE`. Every trait must cover exactly the tree's tip set.

**Output schema:** long form, one row per (internal node, trait):

| Column | Type | Description |
|--------|------|-------------|
| `node_index` | BIGINT | The input tree's `node_index` for the internal node |
| `trait` | VARCHAR | The trait name |
| `estimate` | DOUBLE | The marginal ML ancestral estimate (mean) at the node |
| `variance` | DOUBLE | Variance of the estimate (`σ̂²` × the node's structural variance) |
| `ci_low` | DOUBLE | 95% CI lower bound: `estimate − 1.959964·sqrt(variance)` |
| `ci_high` | DOUBLE | 95% CI upper bound: `estimate + 1.959964·sqrt(variance)` |

**Behavior / semantics:**

- Computed by Gaussian belief propagation on the tree: a post-order down-pass (each internal node is the **precision-weighted** mean of its children's messages — this reduces to PIC at a bifurcation but is correct for any arity) plus a pre-order up-pass (an O(n) leave-one-out that folds in the rest of the tree). The result is exact on a tree.
- **The root estimate equals PIC's root `ancestral_estimate`** (a free cross-check); interior estimates generally differ from PIC's down-pass values because the up-pass adds information from outside each subtree.
- The BM rate `σ̂²` is estimated by **REML** (sum of squared standardized contrasts divided by `n_tips − 1`, the unbiased/PIC-consistent estimator). The alternative full-ML divisor `n_tips` would differ by a factor `(n_tips−1)/n_tips`. `variance` and the CI are `σ̂²` times each node's rate-independent structural variance; `z = 1.959964 = qnorm(0.975)`.

**Requirements and error conditions:**

- Multifurcations are supported; a **unifurcation** (internal node with a single child) errors and points to [`shear_tree`](#shear-subset-to-tips) (it carries no information).
- **Finite, non-negative branch lengths on every non-root edge, and a strictly positive length on every tip edge.** A zero-length *tip* edge would pin the estimate and break the leave-one-out, so it errors (a deliberate difference from PIC, which tolerates one zero-length tip per contrast). Zero-length *internal* edges are allowed.
- **Trait coverage** (missing tip, extra name, duplicate `(name, trait)`, `NULL` value) errors as in PIC. A **non-finite** (`NaN`/infinite) trait value also errors — it would silently poison the shared rate and the whole output, so it fails loud.

**Examples:**
```sql
CREATE TABLE tree AS SELECT * FROM read_newick('tree.nwk');   -- may be multifurcating
CREATE TABLE traits AS SELECT * FROM (VALUES
    ('sp1', 'body_mass', 3.2), ('sp2', 'body_mass', 1.1), ('sp3', 'body_mass', 2.7)
) AS v(name, trait, value);

-- Ancestral estimate + 95% CI at every internal node.
SELECT * FROM phylo_ancestral_states('tree', 'traits') ORDER BY trait, node_index;

-- Cross-check: the root estimate equals PIC's root ancestral_estimate.
SELECT a.estimate, p.ancestral_estimate
FROM phylo_ancestral_states('tree', 'traits') a
JOIN phylo_independent_contrasts('tree', 'traits') p USING (node_index, trait)
WHERE a.node_index = (SELECT node_index FROM tree WHERE parent_index IS NULL);
```

**Cleanroom note:** a from-scratch implementation of BM ancestral reconstruction from the published algorithm (Felsenstein 1985; Schluter et al. 1997). It does not derive from any GPL comparative-methods package. Correctness is validated against an independent generalized-least-squares (phylogenetic VCV) ground truth, which is exact on a tree. (We don't use `ape::ace(method="ML")` as the reference: its point estimates agree with this GLS truth, but it reports the BM rate `σ²` on a different scale, so its variances/CIs aren't directly comparable.)

### Ancestral parsimony (Sankoff)

Reconstruct **discrete ancestral states** by parsimony — the state assignments that minimize the total number (or cost) of state changes over the tree — for one or more categorical per-tip traits. The engine is **Sankoff's** dynamic program, which is correct for any tree shape and any substitution-cost matrix; with the default **unit cost** (0 for no change, 1 for any change) it is **Fitch** parsimony.

References: Sankoff, D. (1975) *SIAM J. Appl. Math.* 28(1):35–42; Fitch, W.M. (1971) *Systematic Zoology* 20(4):406–416.

**Function signature**:

`phylo_ancestral_parsimony(tree_table, traits_table [, cost_matrix_table])`

**Parameters:**

- `tree_table` (VARCHAR): a table/view in [`read_newick`](reading.md#newick) schema. **Branch lengths are ignored** — topology-only trees are fine. Multifurcations and unifurcations are both supported.
- `traits_table` (VARCHAR): long form `name`, `trait`, `value`. `name` is type-flexible as elsewhere; `value` is the categorical **state**, cast to `VARCHAR` (so integer- or text-coded states both work). Every trait must cover exactly the tree's tip set.
- `cost_matrix_table` (VARCHAR, optional): long form `from_state`, `to_state`, `cost` (a `DOUBLE ≥ 0`, the cost of a change from `from_state` to `to_state`). When supplied it **defines the state alphabet** (the sorted union of `from_state`/`to_state`), which may include states not observed at any tip (a Sankoff intermediate). Every off-diagonal ordered pair over that alphabet must be present (a missing transition cost errors — there is no sensible default); the diagonal defaults to `0`. Omit it for the unit-cost (Fitch) default, whose alphabet is that trait's sorted distinct observed states.

**Output schema:** long form, one row per (internal node, trait, **state**):

| Column | Type | Description |
|--------|------|-------------|
| `node_index` | BIGINT | The input tree's `node_index` for the internal node |
| `trait` | VARCHAR | The trait name |
| `state` | VARCHAR | A state from the trait's alphabet |
| `in_mpr` | BOOLEAN | Whether this state is in the node's most-parsimonious-reconstruction (MPR) set |
| `min_cost` | DOUBLE | The minimum total tree cost with this node fixed to this state |

**Behavior / semantics:**

- A post-order Sankoff down-pass computes, per node/state, the min cost of the subtree below it; a pre-order pass computes the rest-of-tree cost; their sum is `min_cost` (the min total cost with the node pinned to that state). The whole-tree parsimony **score** is `min(min_cost)`, and `in_mpr` is true exactly when `min_cost` equals that score.
- **Ties are first-class:** an ambiguous node simply has more than one `in_mpr = true` state. Filter with `WHERE in_mpr` for the MPR set; the non-MPR rows give the extra cost of each alternative state.
- Multifurcation and unifurcation are both handled by the same recurrence (arity-agnostic).

**Requirements and error conditions:**

- Tip names must be unique; **trait coverage** (missing tip, extra name, duplicate `(name, trait)`, `NULL`) errors.
- A `cost_matrix_table` with a missing off-diagonal entry, a non-zero diagonal, a duplicate pair, a negative/non-finite cost, or a tip whose observed state is absent from the matrix alphabet all error.

**Examples:**
```sql
CREATE TABLE tree AS SELECT * FROM read_newick('tree.nwk');
CREATE TABLE traits AS SELECT * FROM (VALUES
    ('sp1', 'habitat', 'marine'), ('sp2', 'habitat', 'marine'), ('sp3', 'habitat', 'terrestrial')
) AS v(name, trait, value);

-- Fitch (unit-cost) reconstruction; the MPR state(s) per node:
SELECT node_index, state, min_cost
FROM phylo_ancestral_parsimony('tree', 'traits') WHERE in_mpr ORDER BY node_index;

-- Weighted Sankoff: an ordered character 0 - 1 - 2 where a direct 0<->2 change is dear.
CREATE TABLE cost AS SELECT * FROM (VALUES
    ('0','1',1.0), ('1','0',1.0), ('1','2',1.0), ('2','1',1.0), ('0','2',3.0), ('2','0',3.0)
) AS v(from_state, to_state, cost);
SELECT * FROM phylo_ancestral_parsimony('tree', 'traits', 'cost') ORDER BY node_index, state;
```

**Cleanroom note:** a from-scratch implementation of Sankoff (1975) parsimony (Fitch 1971 for the unit-cost case). It does not derive from any GPL comparative-methods package. Correctness (including multifurcations and arbitrary cost matrices) is validated against an independent brute-force enumerator over all state assignments.

### Ancestral maximum likelihood (Mk)

Reconstruct **discrete ancestral states** by **maximum likelihood** under the Mk model (a `k`-state continuous-time Markov model), returning the marginal posterior probability distribution over states at each internal node. Unlike parsimony, this uses branch lengths and reports a full probability distribution and a model fit.

Three models are supported: **`ER`** (equal rates — all state changes share one rate), **`SYM`** (symmetric rates — `q_ij = q_ji`, with `k(k−1)/2` independent off-diagonal rates), and **`ARD`** (all rates different — every one of the `k(k−1)` off-diagonal rates is free). ER and SYM are reversible; ARD is **not** (its reconstruction depends on where the tree is rooted). All three use a uniform root prior `1/k`.

References: Lewis, P.O. (2001) *Systematic Biology* 50(6):913–925 (Mk model); Felsenstein, J. (1981) *J. Mol. Evol.* 17(6):368–376 (pruning likelihood); Yang, Z., Kumar, S. & Nei, M. (1995) *Genetics* 141(4):1641–1650 (marginal reconstruction); Nelder, J.A. & Mead, R. (1965) *Computer Journal* 7(4):308–313 (simplex optimizer, for the SYM/ARD fits); Higham, N.J. (2005) *SIAM J. Matrix Anal. Appl.* 26(4):1179–1193 (scaling-and-squaring matrix exponential, for the ARD `P(t)`).

**Function signature**:

`phylo_ancestral_ml(tree_table, traits_table, model := 'ER', rate := NULL)`

**Parameters:**

- `tree_table` (VARCHAR): a table/view in [`read_newick`](reading.md#newick) schema. **Branch lengths are used** (the transition probabilities depend on them). Multifurcations and unifurcations are supported.
- `traits_table` (VARCHAR): long form `name`, `trait`, `value` (state cast to `VARCHAR`), as for parsimony. The per-trait alphabet is its sorted distinct observed states.
- `model` (VARCHAR, named, default `'ER'`): the substitution model — `'ER'` (equal rates), `'SYM'` (symmetric rates), or `'ARD'` (all rates different). Any other value errors.
- `rate` (DOUBLE, named, optional): applies to **`ER` only**. If given (a finite positive number), the single rate is **fixed** to it; otherwise it is **fitted** by maximum likelihood. It has no meaning for `SYM`/`ARD` (which fit a whole rate matrix) — supplying `rate` with `model := 'SYM'` or `'ARD'` errors.

**Output schema:** long form, one row per (internal node, trait, **state**):

| Column | Type | Description |
|--------|------|-------------|
| `node_index` | BIGINT | The input tree's `node_index` for the internal node |
| `trait` | VARCHAR | The trait name |
| `state` | VARCHAR | A state from the trait's alphabet |
| `probability` | DOUBLE | Marginal posterior probability that the node is in this state given the data; the per-node probabilities sum to 1 |
| `rate` | DOUBLE | ER: the fitted (or fixed) scalar rate, the same value on every row of the trait. **SYM/ARD: `NULL`** (a rate matrix has no single scalar rate) |
| `log_likelihood` | DOUBLE | The model log-likelihood at the fitted/fixed parameters — the same value on every row of the trait |

**Behavior / semantics:**

- Computed by Felsenstein's pruning algorithm with per-node rescaling (numerically stable on deep trees), a uniform root prior (the stationary distribution `1/k`, shared by ER and SYM), and a marginal two-pass so every internal node conditions on the whole tree.
- **ER**: the transition matrix is closed-form (`P(t)[i][j] = 1/k + (δ_ij − 1/k)·e^{−k·rate·t}`), so no eigendecomposition is needed and it scales to large trees. The single rate is fitted by a grid-scan + golden-section search on the log-likelihood.
- **SYM**: the transition matrix `P(t) = exp(Q·t)` is built from a symmetric eigendecomposition of `Q` (`P(t) = U·diag(e^{λt})·Uᵀ`); the `k(k−1)/2` off-diagonal rates are fitted jointly by a Nelder–Mead simplex search (warm-started from the ER fit, so SYM's log-likelihood is always at least ER's). At `k = 2` SYM has one free rate and reduces exactly to ER.
- **ARD**: `Q` is a general (non-symmetric) generator, so `P(t) = exp(Q·t)` is built by a general matrix exponential (scaling-and-squaring). The `k(k−1)` rates are fitted by a **multi-start** Nelder–Mead search (the ER warm start plus several deterministic fixed-seed restarts, so the fit is reproducible). This is a **best-effort** optimizer: on ARD's high-dimensional, multimodal surface it may settle at a local optimum, and gradient-based tools can reach boundary (rate→0) solutions this log-space search does not. Because ARD is non-reversible, the reconstruction **depends on the root** (there is no pulley-principle invariance). ARD does not scale to large state counts (`k(k−1)` simplex parameters) or, as fast as ER, to very large trees.
- **State-count caps**: `SYM` rejects `k > 8` and `ARD` rejects `k > 6` (the simplex fit becomes unreliable) — use `ER` for high-state traits.
- Per-trait `rate` (ER only; `NULL` for SYM/ARD) and `log_likelihood` are surfaced (denormalized onto every row) so a `SELECT DISTINCT trait, rate, log_likelihood` recovers the fit.
- ER and SYM output match `ape::ace(type="discrete", model=...)` posteriors closely — to ~1e-8 (ER) and ~1e-6 (SYM), i.e. optimizer/iteration tolerance — and the ER rate to ~1e-8. For **ARD the reported fit is not guaranteed to be the global optimum**: the search is in log-rate space, so it cannot reach *boundary* solutions where a rate is exactly 0 (a common true MLE for sparse discrete data with rare or absent transitions) — a box- or gradient-constrained optimizer (e.g. `ape`) may find a higher-likelihood fit on the same data. ARD's *machinery* (pruning, `P(t)`, the marginal up-pass) is nonetheless validated exactly against an independent brute-force likelihood at whatever rates are fitted; only the optimizer, not the reconstruction math, is best-effort.

**Requirements and error conditions:**

- **Finite, non-negative branch lengths on every non-root edge, and a strictly positive length on every tip edge** (as in [ancestral states](#ancestral-states-brownian-motion)); zero-length internal edges are allowed. A branch so small that `e^{−k·rate·t}` rounds to exactly 1 (an *effectively-zero* edge) can make the likelihood degenerate and errors (rather than emitting a `NaN`/`−inf` silently).
- Tip names unique; **trait coverage** errors as elsewhere. An unsupported `model`, a non-positive / non-finite `rate`, a `rate` combined with `model := 'SYM'`/`'ARD'`, or a state count above a model's cap (`SYM` `k > 8`, `ARD` `k > 6`), errors.

**Examples:**
```sql
CREATE TABLE tree AS SELECT * FROM read_newick('tree.nwk');
CREATE TABLE traits AS SELECT * FROM (VALUES
    ('sp1', 'diet', 'carnivore'), ('sp2', 'diet', 'herbivore'), ('sp3', 'diet', 'herbivore')
) AS v(name, trait, value);

-- Fit the ER rate by ML; posterior distribution at each internal node.
SELECT node_index, state, probability FROM phylo_ancestral_ml('tree', 'traits') ORDER BY node_index, state;

-- The fitted rate and model fit per trait.
SELECT DISTINCT trait, rate, log_likelihood FROM phylo_ancestral_ml('tree', 'traits');

-- Reconstruct at a fixed (known) rate instead of fitting (ER only).
SELECT * FROM phylo_ancestral_ml('tree', 'traits', rate := 0.5);

-- Symmetric-rates (SYM) or all-rates-different (ARD): the full rate matrix is fitted; the
-- `rate` column is NULL. ARD additionally distinguishes gain vs loss (direction) of a state.
SELECT node_index, state, probability FROM phylo_ancestral_ml('tree', 'traits', model := 'SYM') ORDER BY node_index, state;
SELECT node_index, state, probability FROM phylo_ancestral_ml('tree', 'traits', model := 'ARD') ORDER BY node_index, state;
```

**Cleanroom note:** a from-scratch implementation of Mk maximum-likelihood reconstruction from the published algorithms (Lewis 2001; Felsenstein 1981; Yang, Kumar & Nei 1995; Nelder & Mead 1965 for the SYM/ARD optimizer; Higham 2005 for the ARD matrix exponential). It does not derive from any GPL comparative-methods package. The `P(t)` transition matrices use [Eigen](https://eigen.tuxfamily.org/) (MPL-2.0, a permissive license compatible with this project's Modified-BSD license; `EIGEN_MPL2_ONLY` is defined): a `SelfAdjointEigenSolver` for SYM and the `MatrixExponential` (scaling-and-squaring Padé) for ARD. Correctness is validated against an independent brute-force likelihood over all state assignments (with an independent matrix exponential for SYM/ARD). The ER and SYM conventions are confirmed to match `ape::ace(type="discrete", model=...)` numerically (that tool is used offline as an oracle only — its code is never read, linked, or distributed).
