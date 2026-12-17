#!/usr/bin/env python3
"""Generate the parity goldens for miint's effect sizes.

    python test/scripts/gen_effect_sizes_oracle.py   # needs numpy 2.4.3 and scipy 1.17.1

Writes data/stats_tests/effect_sizes.csv.gz: function, case_id, x, y, estimate.

  cliffs_delta     2 U / (n1 n2) - 1, with U scipy.stats.mannwhitneyu's statistic for x
  paired_cohens_d  mean(x - y) / std(x - y, ddof=1), 0 when that std is 0 or undefined
  icc_2_1          Shrout & Fleiss ICC(2,1) from numpy's two-way ANOVA mean squares, 1
                   when its denominator is 0

Only the point estimates: the bootstrap intervals come from miint's own seeded streams,
which no reference shares, and test/cpp/test_EffectSizes.cpp checks them replicate by
replicate against brute force instead. Lists are DuckDB list literals of repr()'d
doubles, so a cast to DOUBLE[] recovers every input bit. With the pinned numpy and
scipy, rerunning reproduces the file byte for byte. Never edit an expected value by hand.
"""

import csv
import gzip
import io
import os

import numpy as np
import scipy
from scipy import stats

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "stats_tests")


def lit(values):
    return "[" + ", ".join(repr(float(v)) for v in values) + "]"


def cliffs_delta(x, y):
    u = stats.mannwhitneyu(x, y).statistic
    return 2 * u / (len(x) * len(y)) - 1


def cohens_d(x, y):
    diff = np.asarray(x) - np.asarray(y)
    sd = diff.std(ddof=1) if diff.size > 1 else np.nan
    return diff.mean() / sd if sd > 0 else 0.0


def icc_2_1(x, y):
    data = np.column_stack([x, y])
    n, k = data.shape
    grand = data.mean()
    ssr = k * np.sum((data.mean(axis=1) - grand) ** 2)
    ssc = n * np.sum((data.mean(axis=0) - grand) ** 2)
    sse = np.sum((data - grand) ** 2) - ssr - ssc
    msr, msc, mse = ssr / (n - 1), ssc / (k - 1), sse / ((n - 1) * (k - 1))
    denominator = msr + (k - 1) * mse + k * (msc - mse) / n
    return 1.0 if denominator == 0 else (msr - mse) / denominator


def two_sample_cases(rng):
    cases = []
    # continuous, unequal sizes, including one value a side and a large pair
    for n1, n2 in [(1, 1), (1, 6), (5, 8), (40, 55), (300, 2000)]:
        cases.append((f"continuous_{n1}_{n2}", rng.normal(size=n1), rng.normal(0.4, 1.0, size=n2)))
    # heavy ties (counts), every value equal, and complete separation either way
    cases.append(("ties_60_70", rng.integers(0, 6, 60).astype(float), rng.integers(1, 7, 70).astype(float)))
    cases.append(("all_equal_4_6", np.full(4, 3.0), np.full(6, 3.0)))
    cases.append(("separated_up_8_9", 10.0 + np.arange(8.0), np.arange(9.0)))
    cases.append(("separated_down_8_9", np.arange(8.0), 10.0 + np.arange(9.0)))
    # zero-inflated, as relative abundances are
    zx = np.where(rng.random(200) < 0.6, 0.0, rng.exponential(size=200))
    zy = np.where(rng.random(150) < 0.4, 0.0, rng.exponential(size=150))
    cases.append(("zero_inflated_200_150", zx, zy))
    return cases


def paired_cases(rng):
    cases = []
    for n in [3, 4, 10, 57, 1000]:
        x = rng.normal(size=n)
        cases.append((f"correlated_{n}", x, 0.8 * x + rng.normal(0.2, 0.5, size=n)))
    # identical up to a shift: no spread in the differences (d = 0), ICC below 1. On
    # integers, so every difference is exactly 1; on floats rounding leaves a spread of
    # 1e-16 and d near 1e16, a different number in every implementation
    base = rng.integers(-5, 6, 12).astype(float)
    cases.append(("shifted_12", base + 1.0, base))
    # identical: ICC 1, d 0
    same = rng.normal(size=9)
    cases.append(("identical_9", same, same))
    # constant everywhere: ICC's denominator 0
    cases.append(("constant_5", np.full(5, 2.0), np.full(5, 2.0)))
    # integer-valued with ties, and anticorrelated (negative ICC)
    cases.append(("ties_40", rng.integers(0, 5, 40).astype(float), rng.integers(0, 5, 40).astype(float)))
    a = rng.normal(size=30)
    cases.append(("anticorrelated_30", a, -a + rng.normal(scale=0.1, size=30)))
    return cases


def main():
    assert scipy.__version__ == "1.17.1", scipy.__version__
    assert np.__version__ == "2.4.3", np.__version__
    rng = np.random.default_rng(20261217)
    rows = []
    for case_id, x, y in two_sample_cases(rng):
        rows.append(("cliffs_delta", case_id, lit(x), lit(y), repr(float(cliffs_delta(x, y)))))
    for case_id, x, y in paired_cases(rng):
        rows.append(("paired_cohens_d", case_id, lit(x), lit(y), repr(float(cohens_d(x, y)))))
        rows.append(("icc_2_1", case_id, lit(x), lit(y), repr(float(icc_2_1(x, y)))))
    # one pair: d is 0 (no sd); ICC needs 3 pairs, so none for it
    rows.append(("paired_cohens_d", "single_1", lit([1.5]), lit([0.5]), repr(float(cohens_d([1.5], [0.5])))))
    text = io.StringIO()
    w = csv.writer(text, lineterminator="\n")
    w.writerow(["function", "case_id", "x", "y", "estimate"])
    w.writerows(rows)
    with open(os.path.join(OUT, "effect_sizes.csv.gz"), "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f:
            f.write(text.getvalue().encode())


if __name__ == "__main__":
    main()
