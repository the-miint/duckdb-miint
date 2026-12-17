# ancombc2 parity data

Inputs and expected results for `test/sql/ancombc2_parity.test`, which compares miint's `ancombc2` with scikit-bio's.

| File | Columns |
|---|---|
| `counts.csv.gz` | `case_id`, `sample_id`, `feature_id`, `value`: each case's counts, zero cells left out, as `read_biom` leaves them out |
| `metadata.csv.gz` | `case_id`, `sample_id`, then every case's covariates (`group`, `age`, `site`, `batch`, `dose`); a field is empty where its case does not have that covariate |
| `expected.csv.gz` | `case_id`, `pseudocount`, `p_adjust`, `feature_id`, `term`, `level`, `log_fc`, `se`, `w`, `p_value`, `q_value`, `significant`: scikit-bio's `ancombc2` result for each case at each pseudocount and correction the test fits |

All three are written by `test/scripts/gen_ancombc2_oracle.py`, whose docstring describes each case and how the model and its output columns are built. It draws the counts from a seeded generator and fits them with scikit-bio 0.7.4, numpy 2.4.3, scipy 1.17.1 and pandas 3.0.2, and asserts those versions before it writes anything. With them, rerunning it reproduces the three files byte for byte:

```bash
python -I test/scripts/gen_ancombc2_oracle.py   # from the repository root
```

Expected values are never edited by hand; a change to them comes from rerunning the script.
