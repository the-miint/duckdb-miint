<!-- manual:names cliffs_delta paired_cohens_d icc_2_1 -->
### Effect sizes with bootstrap confidence intervals

<!-- manual:summary -->
Cliff's delta, paired Cohen's d (d_z) and ICC(2,1), each with a seeded percentile-bootstrap confidence interval.

A p-value says whether two samples differ; an effect size says by how much. `cliffs_delta(x, y)`, `paired_cohens_d(x, y)` and `icc_2_1(x, y)` take two DOUBLE lists and return `STRUCT(estimate DOUBLE, ci_low DOUBLE, ci_high DOUBLE)`, so they compose with `list()` aggregates as the [two-sample tests](#mann-whitney-u-wilcoxon-signed-rank-and-students-t-tests) do. With `n_bootstrap` and `seed` they also resample to a percentile interval; without them the interval is NULL.

<!-- manual:example -->
```sql
SELECT cliffs_delta(list(shannon) FILTER (WHERE arm = 'treated'),
                    list(shannon) FILTER (WHERE arm = 'control'), 999, 42)
FROM alpha_diversity;
```

<!-- manual:parameters -->
#### Effect size parameters

| Parameter | Type and default | Description |
| --- | --- | --- |
| `x`, `y` | DOUBLE[] | The two samples; for `paired_cohens_d` and `icc_2_1`, the paired measurements (two raters of the same subjects), the same length. |
| `n_bootstrap` | INTEGER, optional | Bootstrap resamples for the interval; 0, or leaving it out, computes the estimate alone. |
| `seed` | BIGINT, given with `n_bootstrap` | Seeds the resampling; negative draws an unseeded (nondeterministic) bootstrap. |
| `confidence` | DOUBLE, default 0.95 | The interval's level, strictly between 0 and 1. |

**Returns:** `STRUCT(estimate DOUBLE, ci_low DOUBLE, ci_high DOUBLE)`.

#### Estimates

- `cliffs_delta`: P(X > Y) - P(X < Y), ties counting half, in [-1, 1]: 2U / (n1 n2) - 1 with U the Mann-Whitney U for `x`, exact to the bit. The bootstrap resamples `x` and `y` independently.
- `paired_cohens_d`: Cohen's d_z, the paired-samples d: mean(x - y) / sd(x - y) with the n - 1 standard deviation; 0 when that deviation is 0 or undefined (one pair). An infinite difference gives NaN, infinity over infinity; a pair of equal infinities, whose difference is NaN, raises an error, as in `wilcoxon_signed_rank`. The bootstrap resamples pairs.
- `icc_2_1`: Shrout and Fleiss's ICC(2,1), two-way random effects, absolute agreement, single measure, from the two-way ANOVA mean squares; 1 when there is no variance at all. Needs 3 pairs. The bootstrap resamples subjects.

#### Effect size behavior

- **Interval:** the percentile bootstrap, `(1 - confidence) / 2` and `1 - (1 - confidence) / 2` quantiles of the resampled estimates by numpy's default (linear) quantile. A resample whose estimate is NaN, as one that draws an infinite value can be, is left out, as `numpy.nanquantile` leaves it.
- **Reproducibility:** a seeded call gives the same interval on every platform and run. Resample r draws from its own stream, mt19937_64 seeded with splitmix64(splitmix64(seed) XOR r), through an unbiased bounded draw. The calls with `n_bootstrap` are volatile, so an unseeded call is drawn afresh on every row.
- **Cost:** each resample is O(n), counting how often it drew each value rather than building it; Cliff's delta sorts `y` once.
- A NULL argument returns NULL, as does an empty sample (no pairs; fewer than 3 for `icc_2_1`). NULL elements are dropped, in the paired functions with their partner. NaN raises an error, as do paired lists of different lengths, a negative `n_bootstrap`, a `confidence` outside (0, 1), and a sample of more than 4294967295 values.

#### Effect size examples

```sql
-- one effect size per feature, with a 90% interval
SELECT feature_id, cliffs_delta(list(rel) FILTER (WHERE grp = 'a'),
                                list(rel) FILTER (WHERE grp = 'b'), 999, 1, 0.9) AS delta
FROM abundance GROUP BY feature_id;

-- agreement of two measurement methods on the same subjects
SELECT icc_2_1(list(method_a ORDER BY subject), list(method_b ORDER BY subject), 999, 1)
FROM measurements;
```
