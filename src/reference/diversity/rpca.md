<!-- manual:names rpca phylo_rpca rpca_distances -->
### Robust Aitchison PCA (RPCA)

<!-- manual:summary -->
Robust Aitchison PCA and phylogenetic RPCA of a feature table: a compositional biplot and the distances between samples, as gemelli computes them.

`rpca(feature_table, ...)` fits a low-rank model to the robust centered log-ratio (rclr) of a feature table, completing the cells a zero leaves missing, and returns the fit as one long relation: the biplot's sample scores and feature loadings, and the sample weights its distances come from. `phylo_rpca(feature_table, tree, ...)` does the same over the nodes of a tree, each node's count the sum of the counts below it, weighted by its branch length. `rpca_distances(fit)` reads a fit and returns the robust Aitchison distances between its samples, in the `(sample_a, sample_b, distance)` shape [`pcoa`](#pcoa-from-a-distance-table) and [`permanova`](#permanova-from-a-distance-table) take. `rpca` and `phylo_rpca` are ports of [gemelli](https://github.com/biocore/gemelli) 0.0.13 (BSD-3-Clause; Martino et al. 2019, 2022).

<!-- manual:example -->
```sql
CREATE TABLE fit AS SELECT * FROM rpca('ft');
SELECT * FROM rpca_distances('fit');
```

<!-- manual:examples -->
#### Biplot, distances and phylogenetic RPCA

```sql
-- the biplot: sample scores and feature loadings, with each axis's share
SELECT matrix, coalesce(sample_id, feature_id) AS id, axis, coordinate, proportion_explained
FROM fit WHERE matrix IN ('samples', 'features');

-- test a grouping on the RPCA distances
CREATE TABLE dm AS SELECT * FROM rpca_distances('fit');
SELECT * FROM permanova('dm', 'metadata', 'group');

-- phylogenetic RPCA: internal nodes are features too, named by node_index
CREATE TABLE tree AS SELECT * FROM read_newick('tree.nwk');
CREATE TABLE pfit AS SELECT * FROM phylo_rpca('ft', 'tree', n_components := 3);
SELECT t.name, f.axis, f.coordinate
FROM pfit f JOIN tree t USING (node_index) WHERE f.matrix = 'features';
```

<!-- manual:parameters -->
#### Parameters

| Parameter | Type | Default | Purpose |
| --- | --- | --- | --- |
| `feature_table` | `VARCHAR` | Required | A [feature table](#feature-table): `(sample_id, feature_id, value)`, values non-negative (counts or relative abundances; rclr is scale-free per sample). |
| `tree` | `VARCHAR` | Required (`phylo_rpca`) | A tree table in [`read_newick`](reading.md#newick) schema, with `name` VARCHAR, BIGINT or UUID; every feature must name exactly one of its tips. |
| `n_components` | `INTEGER` | `3` | The rank of the fit and the number of axes: at least 2, and at most 1 less than the number of samples and of features (tree nodes, for `phylo_rpca`). |
| `max_iterations` | `INTEGER` | `5` | The most gradient steps OptSpace takes (fewer once the fit's residual is below 1e-5), gemelli's default. |
| `fit` | `VARCHAR` | Required (`rpca_distances`) | A relation `rpca` or `phylo_rpca` returned. |

<!-- manual:columns -->
#### Output columns

`rpca` and `phylo_rpca`, one row per sample or feature and axis:

| Column | Type | Meaning |
| --- | --- | --- |
| `matrix` | `VARCHAR` | `'samples'` (biplot scores), `'features'` (loadings) or `'sample_weights'` (the fit's sample factors, rotated, which `rpca_distances` reads). |
| `sample_id` | the table's type | The sample; `NULL` on `'features'` rows. |
| `feature_id` | the table's type (the tree's name type for `phylo_rpca`) | The feature; `NULL` on sample rows, and on an internal node's rows in `phylo_rpca`. |
| `node_index` | `BIGINT` | `phylo_rpca` only: the feature's node in the tree; `NULL` on sample rows. |
| `axis` | `INTEGER` | 0-indexed axis. |
| `coordinate` | `DOUBLE` | The score, loading or weight. |
| `singular_value` | `DOUBLE` | The axis's singular value (gemelli reports it as the ordination's eigenvalue); `NULL` on `'sample_weights'` rows. |
| `proportion_explained` | `DOUBLE` | The axis's share of the variance of the `n_components` axes (not of the whole table, unlike `pcoa`'s); `NULL` on `'sample_weights'` rows. |

`rpca_distances`: `sample_a`, `sample_b` (the fit's sample type) and `distance` (`DOUBLE`), each pair of samples once.

<!-- manual:notes -->
#### The method, and where it differs from gemelli

- **rclr.** Each sample is closed to proportions, logged, and centered on the mean of its observed logs. A zero is missing, not small: no pseudocount is added. OptSpace also treats an rclr value of exactly 0 as missing, as gemelli does (a sample with one feature has no observed values).
- **Fit.** OptSpace matrix completion (Keshavan et al. 2010) of rank `n_components`, gemelli's constants throughout. The biplot is the SVD of the completed matrix, doubly centered; scores and loadings are unit vectors. The distances are the Euclidean distances between the fit's sample factors (`'sample_weights'`), as gemelli computes them, not distances between the biplot scores.
- **Phylogenetic features.** The tree is sheared to the table's tips and each single-child node collapsed into its child, whose branch length absorbs its parent's (the root's included, when the root has one child). A NULL branch length counts as zero.
- **Where results differ from gemelli's.** `phylo_rpca` drops nodes whose collapsed branch length is zero, which gemelli keeps as features with no observed value; on a tree with zero-length branches (Greengenes2's has many) its results therefore differ from gemelli's and q2-gemelli's. `rpca` matches gemelli to rounding, barring a tie between the `n_components`-th and the next singular value.
- **No seed.** A fit needs no seed and gives the same result every run, duplicate cells included. The table is held sparse, so memory grows with its nonzero cells.
- **Signs and axes.** An axis's sign is arbitrary in any SVD; each is set so its sample score (or weight) of largest magnitude is positive. `'sample_weights'` is gemelli's sample factor matrix rotated, which leaves its distances unchanged.
- **Rows.** Zero and NULL values are absent cells, so a sample or feature with none is not in the fit; rows with a NULL id are skipped. Duplicate cells are summed. In `phylo_rpca`, a sample whose counts all fall on dropped nodes stays in the fit with no observed value, as in gemelli. gemelli's minimum-count filters (all off by default) are a `WHERE` clause on the feature table.

<!-- manual:notes -->
#### Error conditions

- A relation is NULL, empty, does not exist, or names a common table expression; the feature table and the tree are the same relation.
- `n_components` or `max_iterations` is NULL; `n_components` is below 2 or too large for the table, or `max_iterations` is below 1.
- A value is negative, infinite or NaN, or a sample's values sum past a `DOUBLE`'s range.
- The fit fails: its initial SVD does not converge, or it diverges.
- `phylo_rpca`: a feature names no tip of the tree, or several; the tree is not one rooted tree; a branch length on the sheared tree is negative or infinite; or no node has a positive branch length.
- `rpca_distances`: the relation has no `matrix`, `sample_id`, `axis` or `coordinate` column, or holds fewer than 2 samples' `'sample_weights'` rows (or none), a sample is missing an axis, or a sample has an axis twice.
