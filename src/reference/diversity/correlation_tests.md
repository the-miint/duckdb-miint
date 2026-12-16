<!-- manual:names pearson_r spearman_r linregress -->
### Correlation tests and linear regression

<!-- manual:summary -->
Pearson and Spearman correlations with their p-values, and least-squares regression, as scipy.stats gives them.

`pearson_r(x, y, [alternative])` and `spearman_r(x, y, [alternative])` take two paired DOUBLE lists and return `STRUCT(statistic DOUBLE, pvalue DOUBLE)`: the correlation and the p-value for no association. `linregress(x, y)` returns scipy.stats.linregress's six fields. DuckDB's `corr()` and `regr_*` aggregates give the coefficients; these add the p-values, which need distributions DuckDB lacks. They reproduce scipy 1.17.1 to within rounding, except `linregress`'s `stderr` on near-perfect fits (below).

<!-- manual:example -->
```sql
SELECT (spearman_r(list(depth), list(richness))).* FROM samples;
```

<!-- manual:parameters -->
#### Correlation parameters

| Parameter | Type and default | Description |
| --- | --- | --- |
| `x`, `y` | DOUBLE[] | Paired values, the same length. |
| `alternative` | VARCHAR, default `'two-sided'` | `'two-sided'`, `'less'` (negative association) or `'greater'`; not taken by `linregress`. |

**Returns:** `pearson_r` and `spearman_r` return `STRUCT(statistic DOUBLE, pvalue DOUBLE)`. `linregress` returns `STRUCT(slope, intercept, rvalue, pvalue, stderr, intercept_stderr)`, all DOUBLE.

#### Correlation methods

- `pearson_r`: r, with the p-value from r's exact null distribution for normal data (a beta distribution), as scipy.stats.pearsonr.
- `spearman_r`: Pearson's r of the average ranks, with the p-value from Student's t on n - 2 degrees of freedom, as scipy.stats.spearmanr.
- `linregress`: ordinary least squares, the p-value for slope zero (the same as `pearson_r`'s two-sided one, to rounding) and both standard errors, as scipy.stats.linregress. `stderr` is computed from the residuals rather than from 1 - r^2, so on fits cleaner than about 1 - r = 1e-6 it is the accurate one of the two: scipy's is off by 1e-6 relative at 1 - r = 1e-10, and 0 at r = 1.

#### Correlation behavior

- A NULL list or NULL `alternative` returns NULL. A pair with a NULL on either side is dropped; fewer than two pairs left returns NULL (scipy raises or returns NaN).
- A constant input returns NaN for both fields of `pearson_r` and `spearman_r`; two pairs give r = ±1 with p-value 1 (`pearson_r`) or NaN (`spearman_r`), as in scipy.
- `linregress` returns NULL when there is no line: a constant `x`, or fewer than two pairs. Otherwise its fields are scipy's, NaN included: a constant `y` gives slope 0 and a NaN r, p-value and standard errors.
- An infinite value gives NaN in `pearson_r` and in `linregress`'s fitted line (with two pairs its p-value and standard errors stay those of a perfect fit), as in scipy; `spearman_r` ranks it like any other value.
- NaN anywhere, lists of different lengths, or an unknown `alternative` raise an error.

#### Correlation examples

```sql
-- correlate each feature with a covariate
SELECT feature_id, (pearson_r(list(log_abundance), list(ph))).*
FROM abundance JOIN metadata USING (sample_id) GROUP BY feature_id;

-- a Bland-Altman proportional-bias check: regress the difference on the mean
SELECT (linregress(list((a + b) / 2), list(a - b))).pvalue FROM paired;
```
