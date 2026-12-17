<!-- manual:names mann_whitney_u wilcoxon_signed_rank ttest_ind -->
### Mann-Whitney U, Wilcoxon signed-rank and Student's t tests

<!-- manual:summary -->
Compare two samples, or paired measurements, with the p-values scipy.stats gives.

`mann_whitney_u(x, y, [alternative])`, `wilcoxon_signed_rank(x, y, [alternative])` and `ttest_ind(x, y, [alternative])` take two DOUBLE lists and return `STRUCT(statistic DOUBLE, pvalue DOUBLE)`, so they compose with `list()` aggregates. Each reproduces its scipy.stats namesake with scipy's defaults (1.17.1), including how it picks a method, to within rounding (1e-12 in miint's tests against scipy, most within 1e-13), except that NaN raises an error instead of propagating.

<!-- manual:example -->
```sql
SELECT (mann_whitney_u(list(shannon) FILTER (WHERE arm = 'treated'),
                       list(shannon) FILTER (WHERE arm = 'control'))).pvalue
FROM alpha_diversity;
```

<!-- manual:parameters -->
#### Two-sample and paired test parameters

| Parameter | Type and default | Description |
| --- | --- | --- |
| `x`, `y` | DOUBLE[] | The two samples; for `wilcoxon_signed_rank`, the paired measurements, the same length. |
| `alternative` | VARCHAR, default `'two-sided'` | `'two-sided'`, `'less'` (x tends below y) or `'greater'`. |

**Returns:** `STRUCT(statistic DOUBLE, pvalue DOUBLE)`.

#### Statistics and methods

- `mann_whitney_u`: the statistic is U for `x`. Exact when one sample has at most 8 values and no value ties; otherwise the normal approximation with tie and continuity corrections. The exact p-value raises an error where it cannot be counted: past 8 values against about 225,000, or, with a sample of millions, at a U far from both ends.
- `wilcoxon_signed_rank`: tests the differences `x - y`. Zero differences are dropped and there is no continuity correction (scipy's `zero_method='wilcox'`, `correction=False`). With R+ and R- the rank sums of the positive and negative differences, the statistic is min(R+, R-) for two-sided and R+ otherwise. Exact for at most 50 pairs with no zero and no tied |difference|; for at most 13 pairs with zeros or ties, the exhaustive sign-flip permutation test scipy runs (deterministic); the tie-corrected normal approximation otherwise.
- `ttest_ind`: Student's t with pooled variance (scipy's `equal_var=True`).

#### Two-sample and paired test behavior

- A NULL list or NULL `alternative` returns NULL, as does an empty sample (no pairs left, for `wilcoxon_signed_rank`), where scipy returns NaN.
- NULL elements are dropped; in `wilcoxon_signed_rank` a NULL drops its pair.
- NaN anywhere raises an error, as does an unknown `alternative` (checked on a row whose stored data is NULL too) or paired lists of different lengths.
- Infinite values rank like any others in `mann_whitney_u`; in `wilcoxon_signed_rank` a pair of equal infinities, whose difference is NaN, raises an error; in `ttest_ind` an infinity gives NaN, or an infinite t with p-value 0 when it is its sample's only value, as in scipy.
- Where scipy returns NaN or an infinite statistic, these do too: constant samples, or one value on each side, in `ttest_ind`; every difference zero past 13 pairs in `wilcoxon_signed_rank` (at 13 pairs or fewer the statistic is 0 and the p-value 1).

#### Two-sample and paired test examples

```sql
-- one test per feature: relative abundance in two groups
SELECT feature_id, (mann_whitney_u(list(rel) FILTER (WHERE grp = 'a'),
                                   list(rel) FILTER (WHERE grp = 'b'))).*
FROM abundance GROUP BY feature_id;

-- paired samples: before and after, matched by subject
SELECT wilcoxon_signed_rank(list(before ORDER BY subject), list(after ORDER BY subject), 'greater')
FROM measurements;
```
