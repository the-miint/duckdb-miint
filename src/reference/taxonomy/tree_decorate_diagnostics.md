### Decoration diagnostics

<!-- manual:summary -->
What decorating a tree with a taxonomy passed over or changed, one row per event: lineages cut, ids on one side only, names placed nowhere, labels removed, names renamed, pins not held.

Decoration passes over parts of its inputs without an error: a lineage cut short by a bad name, a tip with no taxonomy, a name no clade holds. Its later stages change names: a label the taxonomy contradicts is removed, and names are recovered, rewritten or numbered. With [pins](#pins), a pin can be held as a form of its names, or not held. This function runs the same decoration as [`tree_decorate`](#decorate-with-a-taxonomy), with the same parameters, and returns each such event as a row instead of the tree. Given the same relations and parameters, it reports the run `tree_decorate` makes, and fails where decorating fails, except on a pin not held, which it reports. It reads the tree's `branch_length` and `edge_id` only with `recover_polyphyletic := true`, so without it a value in either that `tree_decorate` cannot read is an error there alone.

**Function signature**:

`tree_decorate_diagnostics(tree_table, taxonomy_table, pins := NULL, min_count := 2, bad_name_tokens := NULL, recover_polyphyletic := false, correct_binomials := true, unique_names := true)`

<!-- manual:example -->
```sql
SELECT kind, count(*) FROM tree_decorate_diagnostics('backbone', 'taxonomy') GROUP BY kind;
```

**Parameters:** As [`tree_decorate`](#decorate-with-a-taxonomy)'s.

**Output schema:** One row per event: `kind` (VARCHAR), `rank` (VARCHAR), `name` (VARCHAR), `node_index` (BIGINT), `feature_id` (the tree's `name` type) and `detail` (VARCHAR). A column a kind does not use is NULL. `rank` holds the rank's column name in the shared lineage schema (`genus`), and `name` a bare name (`Bacillus`). Rows come by kind, in the table's order, and within a kind in the order the events arise, by node for the kinds that name one and by pin, in the pins' order, for the pin kinds.

| `kind` | One row per | Columns used | `detail` |
|---|---|---|---|
| `lineage_truncated` | lineage a bad-name token cut short | `feature_id`, `rank` (the first rank dropped) | the token, as given in the list |
| `lineage_wiped` | lineage left without a domain or a phylum, so its tip is uninformative | `feature_id` | |
| `taxonomy_without_tip` | taxonomy row whose `feature_id` is no tip's name | `feature_id` | |
| `tip_without_taxonomy` | tip with no taxonomy row | `feature_id` | |
| `internal_label_discarded` | non-empty internal `name`, and non-empty `label`, the input held | `node_index` | the text |
| `name_not_placed` | name no node was given | `rank`, `name` | `never eligible` (no node holds enough of its tips), `never rank-safe` (wherever it is eligible, another name of its rank is too), `blocked by contiguity` (rank-safe where eligible, but the node's run of ranks ended above it), or `no clade of its own` (a strain, and each node that picked it holds an informative tip without it) |
| `inverted_rank_backfill` | node placed at a rank its named ancestor already reaches past | `node_index`, `rank`, `name` (the node's own) | the ancestor's node and deepest rank: `its nearest named ancestor, node 6, is named at order` |
| `name_recovered` | name recovery replaced | `node_index`, `rank`, `name` (the new name) | the old name |
| `label_removed` | label correction removed | `node_index`, `rank` (the first rank the path disagrees at), `name` (the label's deepest name) | the label, then the conflict: `c__C2: P2 expected, P1 at node 6` (a different name), `g__G1: O1 expected, none on the path` (no name), or `c__C2: already held, C1 at node 6` (the rank held twice) |
| `binomial_corrected` | species binomial correction rewrote | `node_index`, `rank` (`species`), `name` (the new name) | the old name |
| `name_made_unique` | name uniquing numbered | `node_index`, `rank`, `name` (the numbered name, `Bacillaceae_G_1`) | the name it came from |
| `pin_truncated` | pin a bad-name token cut short | `feature_id`, `rank` (the first rank dropped) | the token, as given in the list |
| `pin_wiped` | pin left without a domain or a phylum, so it pins nothing | `feature_id` | |
| `pin_without_tip` | pin whose `feature_id` is no tip's name | `feature_id` | |
| `pin_not_held` | pin its tip's lineage does not hold | `feature_id`, `rank` (the first rank the pin and the lineage differ at), `name` (the pin's name there), `node_index` (as the reason says, or NULL) | the reason, then the pin and the lineage emitted: `not injected: the path names p__Bacillota at node 12; pin: d__Bacteria; p__Pseudomonadota; emitted: d__Bacteria; p__Bacillota; c__Clostridia; …` |
| `pin_held_as_form` | pin its tip's lineage holds, with a polyphyletic form of its name at one rank or more | `feature_id`, `rank` and `name` (the first form's rank, and the pin's name there), `node_index` (the node giving the form) | the forms, as the output names them (a number uniquing added included): `g__Bacillus_A; s__Bacillus_A cereus` |

Every node is named by its `node_index`, in `node_index` and in `detail`, and a tip in `detail` by its name. A pin held as written has no row. In `pin_not_held`'s `detail`, the pin is as cleaning left it, the lineage as `tree_decorate` emits it (numbers included, `none` for no name), and the reason is one of:

- `not injected: the path names g__Bar at node 6`: the path disagrees with the pin at or above its anchor; `node_index` is that node.
- `not injected: the parent holds tips of other names, first T5 at species; insert name-holders`: another tip below the parent names otherwise, at the strain rank a tip whose row names no strain included; `node_index` is the parent.
- `not injected: node 3 below the parent would lose g__Bacillus_A`: a label below the parent names otherwise; `node_index` is that node.
- `not injected: the tip is the root`; `node_index` is NULL.
- `correction removed node 6's label, ` then `label_removed`'s detail: a label on the path was removed; `node_index` is that node.
- `recovery renamed s__G1 bar to s__G1 bar_A at node 2`; `node_index` is that node.
- `the output names s__G1 bar_A where the pin names s__G1 bar`: no stage records the change, as when promotion merges a pinned species with a form of its epithet; `node_index` is the node the lineage takes the name from.

The reasons `the path names …` and `… below the parent would lose …` describe the labels when injection ran, after backfill and before promotion, which can move the name they give, so the output may not show it at that node.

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

-- The pin rows, as a TSV for a curator.
COPY (SELECT * FROM tree_decorate_diagnostics('backbone', 'taxonomy', pins := 'pins') WHERE kind LIKE 'pin_%')
TO 'pins.tsv' (FORMAT csv, DELIMITER E'\t', HEADER);
```

**Error conditions:** As [`tree_decorate`](#decoration-errors)'s, except a pin not held. A taxonomy with problems is an error here too: [`taxonomy_violations`](#check-a-taxonomy-taxonomy_violations) returns them as rows.
