<!-- manual:names mann_whitney_u wilcoxon_signed_rank ttest_ind -->
### Mann-Whitney U, Wilcoxon signed-rank and t-tests

<!-- manual:summary -->
Compare two samples, or paired measurements, with the p-values scipy.stats gives.

`mann_whitney_u(x, y, [alternative])`, `wilcoxon_signed_rank(x, y, [alternative])` and `ttest_ind(x, y, [alternative])` take two DOUBLE lists and return `STRUCT(statistic DOUBLE, pvalue DOUBLE)`, so they compose with `list()` aggregates. Each reproduces its scipy.stats namesake with scipy's defaults (1.17.1), including how it picks a method, to within rounding (about 1e-13 on the committed goldens).

<!-- manual:example -->
```sql
SELECT (mann_whitney_u(list(shannon) FILTER (WHERE arm = 'treated'),
                       list(shannon) FILTER (WHERE arm = 'control'))).pvalue
FROM alpha_diversity;
```

<!-- manual:parameters -->
#### Two-sample test parameters

| Parameter | Type and default | Description |
| --- | --- | --- |
| `x`, `y` | DOUBLE[] | The two samples; for `wilcoxon_signed_rank`, the paired measurements, the same length. |
| `alternative` | VARCHAR, default `'two-sided'` | `'two-sided'`, `'less'` (x tends below y) or `'greater'`. |

**Returns:** `STRUCT(statistic DOUBLE, pvalue DOUBLE)`.

#### Statistics and methods

- `mann_whitney_u`: the statistic is U for `x`. Exact when one sample has at most 8 values and no value ties; otherwise the normal approximation with tie and continuity corrections. The exact count runs in 128-bit integers and raises an error past its bounds (8 values against about 250,000, or one value against about 8 million).
- `wilcoxon_signed_rank`: tests the differences `x - y`. Zero differences are dropped and there is no continuity correction (scipy's `zero_method='wilcox'`, `correction=False`). The statistic is min(R+, R-) for two-sided and R+ otherwise. Exact for at most 50 pairs with no zero and no tied |difference|; for at most 13 pairs with zeros or ties, the exhaustive sign-flip permutation test scipy runs (deterministic); the tie-corrected normal approximation otherwise.
- `ttest_ind`: Student's t with pooled variance (scipy's `equal_var=True`).

#### Two-sample test behavior

- A NULL list or NULL `alternative` returns NULL, as does an empty sample (no pairs left, for `wilcoxon_signed_rank`).
- NULL elements are dropped; in `wilcoxon_signed_rank` a NULL drops its pair.
- NaN anywhere raises an error, as does an unknown `alternative` (checked even on a NULL row) or paired lists of different lengths.
- Where scipy returns NaN or an infinite statistic (constant samples in `ttest_ind`, every difference zero past 13 pairs), these do too.

#### Two-sample test examples

```sql
-- one test per feature: relative abundance in two groups
SELECT feature_id, (mann_whitney_u(list(rel) FILTER (WHERE grp = 'a'),
                                   list(rel) FILTER (WHERE grp = 'b'))).*
FROM abundance GROUP BY feature_id;

-- paired samples: before and after, matched by subject
SELECT wilcoxon_signed_rank(list(before ORDER BY subject), list(after ORDER BY subject), 'greater')
FROM measurements;
```
