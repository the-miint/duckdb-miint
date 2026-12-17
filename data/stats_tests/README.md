# scipy.stats parity goldens for the hypothesis tests

Inputs and scipy's answers for `test/sql/stats_tests_parity.test`, which checks
`mann_whitney_u`, `wilcoxon_signed_rank`, `ttest_ind`, `pearson_r`, `spearman_r`,
`linregress`, `normal_quantile`, `student_t_quantile` and `fdr_bh` against
`scipy.stats`.

| File | Contents |
|---|---|
| `inputs.csv.gz` | `kind, case_id, x, y`: the samples, as DuckDB list literals of exact doubles |
| `tests.csv.gz` | `test, kind, case_id, alternative, statistic, pvalue`: scipy's answers for every input and alternative |
| `linregress.csv.gz` | `case_id, x, y` and `scipy.stats.linregress`'s six fields |
| `quantiles.csv.gz` | `distribution, df, q, value`: `norm.ppf` and `t.ppf` |
| `fdr_bh.csv.gz` | `case_id, p, q`: `false_discovery_control` |
| `effect_sizes.csv.gz` | `function, case_id, x, y, estimate`: Cliff's delta (from `mannwhitneyu`'s U), paired Cohen's d_z and ICC(2,1) (numpy), for `test/sql/effect_sizes_parity.test`; made by `test/scripts/gen_effect_sizes_oracle.py` (seed `20261217`) |

Generated with SciPy 1.17.1 and NumPy 2.4.3 (NumPy's default RNG, seeded at
`20261216`) by the committed generator, which asserts both versions:

```bash
python test/scripts/gen_stats_tests_oracle.py
```

Rerunning it reproduces these files byte for byte. Many inputs are seeded draws,
so the generator is kept: its comments say which branch of scipy's method choice
each case reaches. Never edit an expected value by hand.

Where scipy itself is off, or a value is beyond the grid, `test/cpp/test_HypothesisTests.cpp`
checks against 50-digit mpmath instead: `t.ppf` near `q = 0.5`, at df below 1 and
in the far tails (scipy gives inf at df = 3, `q = 1e-300`), and the t survival
function either side of df = 1000 and up to df = 1e30.
