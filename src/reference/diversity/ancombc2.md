<!-- manual:names ancombc2 -->
### ANCOM-BC2 differential abundance

<!-- manual:summary -->
Which features' abundances differ with sample covariates, with log fold changes corrected for sampling-fraction bias; scikit-bio's `ancombc2`, natively.

A plain per-feature fold change moves when sequencing depth differs, or when a few dominant features change and every other share shifts with them. ANCOM-BC2 (Lin and Peddada 2024) fits each feature's log abundance to the covariates and estimates, and removes, the bias each sample's sampling fraction and each covariate add to every feature at once. `ancombc2(counts, metadata)` is a port of scikit-bio 0.7.4's `ancombc2` (itself following the R package ANCOMBC 2.10) with no Python: it runs in every build, DuckDB-Wasm included. ANCOM-BC2's post-hoc tests (scikit-bio's `grouping`) are not ported. For global, pairwise and Dunnett's tests, [`skb_ancombc`](scikit_bio.md#skb_ancombc) runs ANCOM-BC (Lin and Peddada 2020), the earlier method, through scikit-bio; it has no trend test.

<!-- manual:example -->
```sql
SELECT feature_id, level, exp(log_fc) AS fold_change, q_value
FROM ancombc2('counts', 'metadata', covariates := ['site', 'age'])
WHERE term = 'site' AND significant
ORDER BY q_value;
```

<!-- manual:parameters -->
#### ANCOM-BC2 parameters

| Parameter | Type and default | Description |
| --- | --- | --- |
| `counts` | VARCHAR | A long-form count relation `(sample_id, feature_id, value)`, as [`read_biom`](reading.md#biom) returns: raw (unrarefied) counts, zero cells absent or 0. `sample_id` and `feature_id` are VARCHAR, BIGINT or UUID. |
| `metadata` | VARCHAR | One row per sample: `sample_id` (VARCHAR, BIGINT or UUID, matched to the counts' by its text) and the covariates. Every sample with counts needs a row, and every row needs counts. |
| `covariates` | VARCHAR[], default every column but `sample_id` | The model's terms, in order: `~ c1 + c2 + ...` with an intercept. |
| `pseudocount` | DOUBLE, default 0 | Added to every count before the log. 0 keeps zeros as missing values: each feature is fitted on the samples where it was observed. |
| `p_adjust` | VARCHAR, default `'holm'` | The correction across features, within each model coefficient (each `term` and `level`): `'holm'`, `'bh'`, `'bonferroni'` or `'by'`. A covariate with three or more levels is corrected per level. |
| `alpha` | DOUBLE, default 0.05 | `significant` is `q_value <= alpha`. |
| `var_quantile` | DOUBLE, default 0.05 | Adds this quantile of each model coefficient's variances across features (per `term` and `level`) to them all, so a tiny variance cannot make a rare feature significant (R's `s0_perc`); 0 turns it off. Between 0 and 1. |
| `max_iter`, `tol` | INTEGER 100, DOUBLE 1e-5 | The bias estimate's EM: at most `max_iter` iterations (at least 1), stopping once its parameters move less than `tol` (positive). |

A NULL argument or parameter is an error.

**Returns:** one row per feature and model coefficient: `feature_id` (the counts' type), `term`, `level`, `reference` VARCHAR, `log_fc`, `se`, `w`, `p_value`, `q_value` DOUBLE, `significant` BOOLEAN.

#### ANCOM-BC2 model

- **Covariates.** A VARCHAR, ENUM or BOOLEAN column is categorical and treatment-coded: its first level is the `reference`, and each other `level` gets a row. Levels are an ENUM's declared order (levels no sample has are left out), text in byte order, `false` before `true`. A numeric column is one slope (`level` and `reference` NULL). The intercept's row has `term` `'Intercept'`.
- **Estimates.** `log_fc` is the natural-log fold change of `level` against `reference` (per unit, for a slope), after the bias correction; `se` its standard error, `w = log_fc / se`, `p_value` two-sided from a t distribution with the feature's residual degrees of freedom.
- **Zeros (pseudocount 0).** A feature is fitted only on the samples where it was seen, as R's `lm()` drops NA responses. If those samples leave a categorical covariate with a single level, the fit fails: every estimate is NaN, `p_value` 1, never significant. A feature absent from a covariate's reference level is fitted against its first present level and mapped back. A feature absent from a whole level is worth reporting in its own right (a structural zero); count its nonzero samples per level to find them.
- **Pseudocount sensitivity.** R's ANCOMBC2 and scikit-bio recommend refitting at pseudocounts 0.1, 0.5 and 1 and trusting only calls that hold at all of them; join the calls to do that.

#### ANCOM-BC2 behavior

- **Agreement with scikit-bio.** The tests hold estimates (`log_fc`, `se`, `w`) to within 1e-6 of scikit-bio's, absolute below 1 and relative above, and p- and q-values to 1e-5 relative, with the same NaNs and the same calls. When the bias EM stops at `max_iter` without converging, and a feature is absent from a non-reference level, that level's log fold changes can differ by up to about 1e-3, and a call whose q-value is near `alpha` can differ.
- **Determinism.** Samples are ordered by their ids' text, and features by id in its type's order (VARCHAR and UUID by their text, BIGINT by value), before fitting, so the result does not depend on how the relations were scanned.
- **Differences.** scikit-bio 0.7.4 fails when every mixture component's density underflows for some coefficient (its issue #2631); here those responsibilities are computed from log densities instead. A model with at least as many coefficients as samples is refused; scikit-bio 0.7.4 fits it and returns NaN p-values.
- **Errors.** A value the model cannot use is an error that names the relation, column, sample or feature it is in; nothing is dropped to make the model fit. The one exception is the counts: a row with a NULL id or a NULL count is left out, as a zero cell is. The parameters, column types and id types are checked when the query is bound, the data when it runs.
- **Cost.** With a pseudocount, or no zero counts, one singular value decomposition of the samples x coefficients design serves every feature. With zeros left in, each feature is fitted on its observed samples, a decomposition per feature, and that fit alternates with the samples' bias up to 20 times over the table. Each model coefficient's bias estimate is an EM of up to `max_iter` iterations, each with a Nelder-Mead search for two variances. Single-threaded.
