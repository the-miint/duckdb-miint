#!/usr/bin/env python3
"""Generate the scipy parity goldens for miint's hypothesis tests.

    python test/scripts/gen_stats_tests_oracle.py   # needs numpy and scipy 1.17.1

Writes, under data/stats_tests/:

  inputs.csv      kind, case_id, x, y          (kind: two_sample, paired, correlation)
  tests.csv       test, kind, case_id, alternative, statistic, pvalue
                  mann_whitney_u, ttest_ind (two_sample), wilcoxon_signed_rank (paired),
                  pearson_r, spearman_r (correlation)
  linregress.csv  case_id, x, y, slope, intercept, rvalue, pvalue, stderr, intercept_stderr
  quantiles.csv   distribution, df, q, value      (scipy.stats.norm.ppf, scipy.stats.t.ppf)
  fdr_bh.csv      case_id, p, q                   (scipy.stats.false_discovery_control)

Lists are written as DuckDB list literals of repr()'d doubles, so a cast to DOUBLE[]
recovers every input bit for bit. Consumed by test/sql/stats_tests_parity.test, which
needs no scipy. Every case below is there to reach one branch of scipy's method
selection; the comment on each says which. The inputs come from a seeded generator,
so this script is the only record of them: rerunning it must reproduce the CSVs byte
for byte, and a difference is the finding. Never edit an expected value by hand.
"""

import csv
import os

import numpy as np
import scipy
from scipy import stats

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "stats_tests")
ALTERNATIVES = ("two-sided", "less", "greater")


def lit(values):
    return "[" + ", ".join(repr(float(v)) for v in values) + "]"


def num(value):
    value = float(value)
    return "NaN" if np.isnan(value) else repr(value)


def two_sample_cases(rng):
    """(case_id, x, y) for the two-sample tests (Mann-Whitney U, t-test)."""
    cases = []
    # exact Mann-Whitney U: one side has at most 8 values and nothing ties
    for n1, n2 in [(1, 1), (1, 5), (3, 4), (5, 8), (8, 8), (8, 30), (2, 200), (8, 600), (25, 6)]:
        cases.append((f"continuous_{n1}_{n2}", rng.normal(size=n1), rng.normal(0.4, 1.0, size=n2)))
    # exact, with every x below every y: the smallest p-value the exact branch reaches
    cases.append(("disjoint_8_200", np.arange(8.0), 100.0 + np.arange(200.0)))
    cases.append(("disjoint_200_7", 100.0 + np.arange(200.0), np.arange(7.0)))
    # asymptotic: both sides above 8
    for n1, n2 in [(9, 9), (40, 55), (150, 120)]:
        cases.append((f"continuous_{n1}_{n2}", rng.normal(size=n1), rng.normal(0.3, 1.0, size=n2)))
    # asymptotic because of ties, at sizes that would otherwise be exact, and large
    cases.append(("ties_3_5", np.array([1.0, 2.0, 2.0]), np.array([2.0, 3.0, 4.0, 4.0, 5.0])))
    cases.append(("ties_8_8", rng.integers(0, 4, 8).astype(float), rng.integers(1, 5, 8).astype(float)))
    cases.append(("ties_60_70", rng.integers(0, 6, 60).astype(float), rng.integers(1, 7, 70).astype(float)))
    # every value equal: U = n1*n2/2, the tie term cancels the whole variance
    cases.append(("all_equal_4_6", np.full(4, 3.0), np.full(6, 3.0)))
    # one group constant, and both constant at different values
    cases.append(("x_constant_5_7", np.full(5, 2.0), rng.normal(size=7)))
    cases.append(("constants_apart_4_5", np.full(4, 1.0), np.full(5, 2.0)))
    # t-test with df = 1
    cases.append(("tiny_1_2", np.array([0.5]), np.array([1.0, 2.5])))
    return cases


def paired_cases(rng):
    """(case_id, x, y) for the Wilcoxon signed-rank test."""
    cases = []
    # exact: at most 50 pairs, no tied |d|, no zero d
    for n in [1, 2, 5, 10, 13, 14, 30, 50]:
        x = rng.normal(size=n)
        cases.append((f"continuous_{n}", x, x - rng.normal(0.3, 1.0, size=n)))
    # asymptotic: more than 50 pairs
    for n in [51, 150]:
        x = rng.normal(size=n)
        cases.append((f"continuous_{n}", x, x - rng.normal(0.2, 1.0, size=n)))
    # exhaustive sign-flip permutation: ties or zeros, at most 13 pairs (zeros count)
    cases.append(("ties_6", np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]), np.array([0.0, 1.0, 1.0, 3.0, 4.0, 8.0])))
    cases.append(
        ("zeros_7", np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]), np.array([1.0, 2.0, 1.5, 3.0, 4.5, 6.0, 9.0]))
    )
    x = rng.integers(0, 5, 13).astype(float)
    cases.append(("ties_zeros_13", x, rng.integers(0, 5, 13).astype(float)))
    cases.append(("all_zero_5", np.arange(5.0), np.arange(5.0)))
    cases.append(("one_nonzero_4", np.array([1.0, 2.0, 3.0, 4.0]), np.array([1.0, 2.0, 3.0, 3.0])))
    # asymptotic because of ties or zeros past 13 pairs, then past 50
    x = rng.integers(0, 6, 14).astype(float)
    cases.append(("ties_zeros_14", x, rng.integers(0, 6, 14).astype(float)))
    x = rng.integers(0, 8, 45).astype(float)
    cases.append(("ties_zeros_45", x, rng.integers(0, 8, 45).astype(float)))
    x = rng.integers(0, 8, 120).astype(float)
    cases.append(("ties_zeros_120", x, rng.integers(0, 8, 120).astype(float)))
    # every difference zero past 13 pairs: scipy's z is 0/0
    cases.append(("all_zero_20", np.arange(20.0), np.arange(20.0)))
    return cases


def correlation_cases(rng):
    """(case_id, x, y) for Pearson and Spearman."""
    cases = []
    for n in [3, 5, 12, 40, 300]:
        x = rng.normal(size=n)
        cases.append((f"continuous_{n}", x, 0.5 * x + rng.normal(size=n)))
    cases.append(("n2", np.array([1.0, 2.0]), np.array([3.0, 1.0])))
    cases.append(("n1", np.array([1.0]), np.array([2.0])))
    cases.append(("perfect_6", np.arange(6.0), 2.0 * np.arange(6.0) + 1.0))
    cases.append(("anti_6", np.arange(6.0), -np.arange(6.0)))
    cases.append(("x_constant_5", np.full(5, 1.0), np.arange(5.0)))
    cases.append(("ties_20", rng.integers(0, 4, 20).astype(float), rng.integers(0, 4, 20).astype(float)))
    # a large offset: centring must happen before the products
    x = 1e8 + rng.normal(size=25)
    cases.append(("offset_25", x, x + rng.normal(size=25)))
    # strong correlations at n = 302: Pearson's p from the far tail of Beta(150, 150),
    # 1e-155 and 1e-241 (no random draws, so the cases above keep theirs)
    for c in (40.0, 20.0):
        x = np.arange(302.0)
        cases.append((f"strong_302_{int(c)}", x, x + c * np.sin(1.7 * x)))
    return cases


def main():
    os.makedirs(OUT, exist_ok=True)
    assert scipy.__version__ == "1.17.1", scipy.__version__
    rng = np.random.default_rng(20261216)

    inputs, rows = [], []
    for case_id, x, y in two_sample_cases(rng):
        inputs.append(("two_sample", case_id, x, y))
        for alt in ALTERNATIVES:
            r = stats.mannwhitneyu(x, y, alternative=alt)
            rows.append(("mann_whitney_u", "two_sample", case_id, alt, r.statistic, r.pvalue))
        if len(x) + len(y) > 2:
            for alt in ALTERNATIVES:
                with np.errstate(divide="ignore", invalid="ignore"):
                    r = stats.ttest_ind(x, y, alternative=alt)
                rows.append(("ttest_ind", "two_sample", case_id, alt, r.statistic, r.pvalue))
    for case_id, x, y in paired_cases(rng):
        inputs.append(("paired", case_id, x, y))
        for alt in ALTERNATIVES:
            with np.errstate(divide="ignore", invalid="ignore"):
                r = stats.wilcoxon(x, y, alternative=alt)
            rows.append(("wilcoxon_signed_rank", "paired", case_id, alt, r.statistic, r.pvalue))
    for case_id, x, y in correlation_cases(rng):
        inputs.append(("correlation", case_id, x, y))
        for alt in ALTERNATIVES:
            if len(x) >= 2:
                with np.errstate(divide="ignore", invalid="ignore"):
                    r = stats.pearsonr(x, y, alternative=alt)
                rows.append(("pearson_r", "correlation", case_id, alt, r.statistic, r.pvalue))
            with np.errstate(divide="ignore", invalid="ignore"):
                r = stats.spearmanr(x, y, alternative=alt)
            rows.append(("spearman_r", "correlation", case_id, alt, r.statistic, r.pvalue))
    with open(os.path.join(OUT, "inputs.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["kind", "case_id", "x", "y"])
        for kind, case_id, x, y in inputs:
            w.writerow([kind, case_id, lit(x), lit(y)])
    with open(os.path.join(OUT, "tests.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["test", "kind", "case_id", "alternative", "statistic", "pvalue"])
        for test, kind, case_id, alt, s, p in rows:
            w.writerow([test, kind, case_id, alt, num(s), num(p)])

    with open(os.path.join(OUT, "linregress.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["case_id", "x", "y", "slope", "intercept", "rvalue", "pvalue", "stderr", "intercept_stderr"])
        for case_id, x, y in correlation_cases(rng):
            if len(x) < 2 or np.all(x == x[0]):
                continue
            r = stats.linregress(x, y)
            w.writerow([case_id, lit(x), lit(y)] + [num(v) for v in (*r[:5], r.intercept_stderr)])

    with open(os.path.join(OUT, "quantiles.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["distribution", "df", "q", "value"])
        qs = [1e-300, 1e-20, 1e-8, 0.001, 0.025, 0.1, 0.3, 0.5, 0.7, 0.9, 0.975, 0.995, 0.999999, 1 - 1e-16]
        for q in qs:
            w.writerow(["normal", "", repr(q), num(stats.norm.ppf(q))])
        for df in [1.0, 2.0, 3.0, 4.5, 10.0, 29.0, 100.0, 1e6]:
            for q in qs[2:]:
                w.writerow(["t", repr(df), repr(q), num(stats.t.ppf(q, df))])

    with open(os.path.join(OUT, "fdr_bh.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["case_id", "p", "q"])
        lists = {
            "single": np.array([0.03]),
            "pair": np.array([0.04, 0.01]),
            "ties": np.array([0.01, 0.02, 0.02, 0.02, 0.5, 0.01]),
            "bounds": np.array([0.0, 1.0, 0.2, 0.0]),
            "uniform_50": rng.uniform(size=50),
            "mixed_200": np.concatenate([rng.uniform(0, 1e-4, 20), rng.uniform(size=180)]),
        }
        for case_id, p in lists.items():
            w.writerow([case_id, lit(p), lit(stats.false_discovery_control(p))])


if __name__ == "__main__":
    main()
