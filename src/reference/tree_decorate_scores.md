### Decoration scores

<!-- manual:url /phylogeny/#decoration-scores -->
<!-- manual:description -->
The node each taxonomy name was placed on when decorating a tree, with its F-measure and the counts behind it.

Placement puts each name on the node with the best F-measure among those that can take it (see "The stages" under [Decorate with a taxonomy](#decorate-with-a-taxonomy)). This function runs the same decoration as [`tree_decorate`](#decorate-with-a-taxonomy), with the same parameters, and returns each placed name with its score and the counts behind it: what tax2tree writes to its `-fmeasures` file, which holds each name's score alone. A score near 1 means the node holds nearly all of the name's tips and few others.

**Function signature**:

`tree_decorate_scores(tree_table, taxonomy_table, min_count := 2, bad_name_tokens := NULL, recover_polyphyletic := false, correct_binomials := true, unique_names := true)`

<!-- manual:example -->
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
