<!-- manual:names normal_quantile student_t_quantile fdr_bh -->
### Quantiles and false discovery rate

<!-- manual:summary -->
Normal and Student's t quantiles for confidence intervals, and Benjamini-Hochberg adjusted p-values.

`normal_quantile(q)` and `student_t_quantile(q, df)` return the value below which a fraction `q` of the distribution lies, as scipy.stats.norm.ppf and scipy.stats.t.ppf do. `fdr_bh(p)` adjusts a list of p-values for multiple testing by Benjamini-Hochberg, as scipy.stats.false_discovery_control, and returns them in the input's order.

<!-- manual:example -->
```sql
-- a 95% confidence interval for a mean
SELECT avg(x) + student_t_quantile(0.975, count(x) - 1) * stddev_samp(x) / sqrt(count(x)) AS upper
FROM measurements;
```

<!-- manual:parameters -->
#### Quantile and FDR parameters

| Parameter | Type and default | Description |
| --- | --- | --- |
| `q` | DOUBLE | The probability, in [0, 1]. |
| `df` | DOUBLE | Degrees of freedom, above 0. |
| `p` | DOUBLE[] | P-values, each in [0, 1]. |

**Returns:** the quantiles return DOUBLE. `fdr_bh` returns DOUBLE[], one adjusted p-value per input.

#### Quantile and FDR behavior

- `q = 0` and `q = 1` give -inf and +inf; a `q` outside [0, 1], or `df <= 0`, gives NaN, as in scipy. NULL gives NULL.
- `student_t_quantile` matches scipy to about 1e-14 up to df = 1e4, and to about 1e-11 at df = 1e6.
- Where a quantile passes about 1e153 (df below 1 with `q` near 0 or 1), it stops there rather than reach inf, as scipy's does; beyond df = 1e12 it is the normal quantile.
- `fdr_bh` leaves NULL elements NULL and counts only the others; an empty list returns an empty list. A p-value outside [0, 1], or NaN, raises an error.

#### Quantile and FDR examples

```sql
-- adjust one test per feature, keeping each feature beside its q-value
WITH tests AS (
    SELECT feature_id, (mann_whitney_u(list(rel) FILTER (WHERE grp = 'a'),
                                       list(rel) FILTER (WHERE grp = 'b'))).pvalue AS p
    FROM abundance GROUP BY feature_id),
adjusted AS (SELECT list(feature_id ORDER BY feature_id) AS f, fdr_bh(list(p ORDER BY feature_id)) AS q FROM tests)
SELECT unnest(f) AS feature_id, unnest(q) AS q FROM adjusted;
```
