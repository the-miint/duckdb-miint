<!-- manual:names ancombc2 -->
### ANCOM-BC2 differential abundance

<!-- manual:summary -->
Which features' abundances differ with sample covariates, with log fold changes corrected for sampling-fraction bias; scikit-bio's `ancombc2`, natively.

A plain per-feature fold change moves when sequencing depth differs, or when a few dominant features change and every other share shifts with them. ANCOM-BC2 (Lin and Peddada 2024) fits each feature's log abundance to the covariates and estimates, and removes, the bias each sample's sampling fraction and each covariate add to every feature at once. `ancombc2(counts, metadata)` is a port of scikit-bio 0.7.4's `ancombc2` (itself following the R package ANCOMBC 2.10) with no Python: it runs in every build, DuckDB-Wasm included. For its post-hoc tests (global, pairwise, Dunnett's, trend), use [`skb_ancombc`](scikit_bio.md#skb_ancombc).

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
| `counts` | VARCHAR | A long-form count relation `(sample_id, feature_id, value)`, as [`read_biom`](reading.md#biom) returns: raw (unrarefied) counts, zero cells absent or 0. |
| `metadata` | VARCHAR | One row per sample: `sample_id` and the covariates. Every sample with counts needs a row, and every row needs counts. |
| `covariates` | VARCHAR[], default every column but `sample_id` | The model's terms, in order: `~ c1 + c2 + ...` with an intercept. |
| `pseudocount` | DOUBLE, default 0 | Added to every count before the log. 0 keeps zeros as missing values: each feature is fitted on the samples where it was observed. |
| `p_adjust` | VARCHAR, default `'holm'` | The correction across features, within each term: `'holm'`, `'bh'`, `'bonferroni'` or `'by'`. |
| `alpha` | DOUBLE, default 0.05 | `significant` is `q_value <= alpha`. |
| `var_quantile` | DOUBLE, default 0.05 | Adds this quantile of each term's coefficient variances to them all, so a tiny variance cannot make a rare feature significant (R's `s0_perc`); 0 turns it off. |
| `max_iter`, `tol` | INTEGER 100, DOUBLE 1e-5 | The bias estimate's EM iterations and tolerance. |

**Returns:** one row per feature and model coefficient: `feature_id` (the counts' type), `term`, `level`, `reference` VARCHAR, `log_fc`, `se`, `w`, `p_value`, `q_value` DOUBLE, `significant` BOOLEAN.

#### ANCOM-BC2 model

- **Covariates.** A VARCHAR, ENUM or BOOLEAN column is categorical and treatment-coded: its first level is the `reference`, and each other `level` gets a row. Levels are an ENUM's declared order (levels no sample has are left out), text in byte order, `false` before `true`. A numeric column is one slope (`level` and `reference` NULL). The intercept's row has `term` `'Intercept'`.
- **Estimates.** `log_fc` is the natural-log fold change of `level` against `reference` (per unit, for a slope), after the bias correction; `se` its standard error, `w = log_fc / se`, `p_value` two-sided from a t distribution with the feature's residual degrees of freedom.
- **Zeros (pseudocount 0).** A feature is fitted only on the samples where it was seen, as R's `lm()` drops NA responses. If those samples leave a categorical covariate with a single level, the fit fails: every estimate is NaN, `p_value` 1, never significant. A feature absent from a covariate's reference level is fitted against its first present level and mapped back. A feature absent from a whole level is worth reporting in its own right (a structural zero); count its nonzero samples per level to find them.
- **Pseudocount sensitivity.** R's ANCOMBC2 and scikit-bio recommend refitting at pseudocounts 0.1, 0.5 and 1 and trusting only calls that hold at all of them; join the calls to do that.

#### ANCOM-BC2 behavior

- **Agreement with scikit-bio.** On the committed cases (test/sql/ancombc2_parity.test) every NaN, every call, and the estimates to 2e-8 and p-values to 2e-7 relative. The steps are scikit-bio's, but its sums and matrix products round in another order, and the iterative fits stop on tolerances, which carries last-bit differences that far. One case goes further: when a feature is absent from a non-reference level, its coefficient for that level is exactly 0 here and about 1e-17 in scikit-bio (LAPACK). If the bias EM then stops at `max_iter` without converging, that difference can sort features differently in its starting quantiles and end it elsewhere, moving that level's log fold changes by up to about 1e-3; calls can then differ when a q-value sits at `alpha`. Both answers are equally valid; the non-converged EM is the cause.
- **Determinism.** Samples are ordered by their ids' text, and features by id in its type's order (text by its bytes, BIGINT by value), before fitting, so the result does not depend on how the relations were scanned.
- **Differences.** scikit-bio 0.7.4 fails when every mixture component's density underflows for some coefficient (its issue #2631); here those responsibilities are computed from log densities instead.
- **Errors** name the problem: a sample in one relation and not the other, a NULL or non-finite covariate, a categorical covariate with fewer than two levels, duplicate or negative counts, and a model in which no feature is estimable for some term.
- **Cost.** One least-squares fit per feature on the observed samples (a singular value decomposition of the samples x terms design), and up to 20 passes over the table; single-threaded.
