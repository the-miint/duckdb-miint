#!/usr/bin/env python3
"""Generate the parity goldens for miint's ancombc2.

    python test/scripts/gen_ancombc2_oracle.py
    # needs scikit-bio 0.7.4, numpy 2.4.3, scipy 1.17.1, pandas 3.0.2

Writes three gzipped CSV tables to data/ancombc2/, each keyed by case_id:
counts.csv.gz (case_id, sample_id, feature_id, value; zero cells left out, as read_biom
leaves them out), metadata.csv.gz (case_id, sample_id, then every case's covariate
columns, empty where a case does not have that column) and expected.csv.gz, scikit-bio's
ancombc2 result: case_id, pseudocount, p_adjust, feature_id, term, level, log_fc, se, w,
p_value, q_value, significant. One case may be fitted at several pseudocounts and
corrections.

The model is `~ c1 + c2 + ...` over the metadata's covariate columns, in column order.
A text column is categorical with its levels sorted (patsy's order) unless the case
names an order (the SQL test then casts the column to an ENUM in that order); a numeric
column is one slope. term/level follow miint's columns: the Intercept row has term
'Intercept' and no level; a categorical coefficient has the column's name as term and
the level as level; a slope has the column's name and no level.

Doubles are written with repr(), so they read back to the bit; NaN as 'nan'. With the
pinned versions, rerunning reproduces the files byte for byte (gzip with no name and
mtime 0). Never edit an expected value by hand.
"""

import csv
import gzip
import io
import os
import re

import numpy as np
import pandas as pd
import scipy
import skbio
from skbio.stats.composition import ancombc2

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "ancombc2")

TERM = re.compile(r"^(\w+)(?:\[T\.(.*)\])?$")


def make_counts(rng, n, f, zero_rate, effects, depth=(500, 5000)):
    """Negative-binomial-ish counts: per-feature base abundance, per-sample depth,
    `effects` (n x f) added on the log scale, then zeros dropped in at `zero_rate`."""
    base = rng.normal(0, 1.5, f)
    depth = rng.uniform(*depth, n)
    logmu = base[None, :] + effects
    p = np.exp(logmu)
    p /= p.sum(axis=1, keepdims=True)
    lam = depth[:, None] * p
    counts = rng.poisson(rng.gamma(4.0, lam / 4.0))
    counts[rng.random((n, f)) < zero_rate] = 0
    return counts


def cases(rng):
    out = []

    # two groups, no zeros at all: the dense path at pseudocount 0
    n, f = 24, 30
    g = np.repeat(["ctrl", "trt"], n // 2)
    eff = np.zeros((n, f))
    eff[g == "trt", :4] = 1.5
    eff[g == "trt", 4:7] = -1.2
    c = make_counts(rng, n, f, 0.0, eff, depth=(5000, 20000)) + 1
    out.append(("dense_two_groups", c, pd.DataFrame({"group": g}), None, [(0, "holm")]))

    # three groups plus a numeric covariate, with zeros: the missing-value path, a
    # feature absent from the reference group (rebased to a local reference), one
    # present in a single group (failed fit), one absent from one sample only
    n, f = 36, 40
    g = np.tile(["a", "b", "c"], n // 3)
    age = np.round(rng.uniform(20, 70, n), 1)
    eff = np.zeros((n, f))
    eff[g == "b", :3] = 1.0
    eff[g == "c", 3:6] = -1.5
    eff[:, 6] = 0.04 * (age - 45)
    c = make_counts(rng, n, f, 0.25, eff)
    c[g == "a", 10] = 0  # absent from the reference level
    c[g != "b", 11] = 0  # present in one level only
    c[:, 12] = np.maximum(c[:, 12], 3)
    c[0, 12] = 0  # one zero
    meta = pd.DataFrame({"group": g, "age": age})
    fits = [(p, "holm") for p in (0, 0.1, 0.5, 1)] + [(0, m) for m in ("bh", "bonferroni", "by")]
    out.append(("zeros_three_groups_age", c, meta, None, fits))

    # two additive categorical factors with zeros; the second has a named level order
    # (the SQL test casts it to an ENUM), with the reference not first in sorted order
    n, f = 40, 35
    site = np.repeat(["gut", "skin"], n // 2)
    batch = np.tile(["x", "y", "z", "w"], n // 4)
    eff = np.zeros((n, f))
    eff[site == "skin", :5] = 1.3
    eff[batch == "y", 5:8] = 0.9
    c = make_counts(rng, n, f, 0.3, eff)
    c[batch == "z", 9] = 0  # absent from the ENUM's reference level
    meta = pd.DataFrame({"site": site, "batch": batch})
    out.append(
        (
            "two_factors_enum",
            c,
            meta,
            {"batch": ["z", "w", "x", "y"]},
            [(0, "holm"), (1, "holm")],
        )
    )

    # one numeric covariate on a large scale: an ill-conditioned masked design, which
    # takes the full-pseudoinverse fallback
    n, f = 30, 25
    dose = rng.uniform(1e5, 2e5, n)
    eff = np.zeros((n, f))
    eff[:, :3] = 2e-5 * (dose[:, None] - 1.5e5)
    c = make_counts(rng, n, f, 0.2, eff)
    out.append(
        (
            "numeric_large_scale",
            c,
            pd.DataFrame({"dose": dose}),
            None,
            [(0, "holm"), (0.5, "bh")],
        )
    )

    # small and sparse: many failed fits, residual degrees of freedom near zero
    n, f = 8, 20
    g = np.repeat(["p", "q"], n // 2)
    c = make_counts(rng, n, f, 0.45, np.zeros((n, f)))
    c[:, 0] = np.maximum(c[:, 0], 1)
    c[:, 1] = np.maximum(c[:, 1], 1)
    out.append(
        (
            "small_sparse",
            c,
            pd.DataFrame({"group": g}),
            None,
            [(0, "holm"), (1, "holm")],
        )
    )
    return out


def write_gz(name, text):
    with open(os.path.join(OUT, name), "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as fh:
            fh.write(text.encode())


def fit(counts, meta, order, pseudocount, p_adjust):
    meta = meta.copy()
    for col, levels in (order or {}).items():
        meta[col] = pd.Categorical(meta[col], categories=levels)
    formula = " + ".join(meta.columns)
    return ancombc2(counts, meta, formula, pseudocount=pseudocount, p_adjust=p_adjust).result


def main():
    assert skbio.__version__ == "0.7.4", skbio.__version__
    assert np.__version__ == "2.4.3", np.__version__
    assert scipy.__version__ == "1.17.1", scipy.__version__
    assert pd.__version__ == "3.0.2", pd.__version__
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(20261217)
    rows = []
    counts_text = io.StringIO()
    counts_csv = csv.writer(counts_text, lineterminator="\n")
    counts_csv.writerow(["case_id", "sample_id", "feature_id", "value"])
    metas = []
    for case_id, c, meta, order, fits in cases(rng):
        samples = [f"s{i:02d}" for i in range(c.shape[0])]
        features = [f"f{j:02d}" for j in range(c.shape[1])]
        table = pd.DataFrame(c, index=samples, columns=features)
        meta.index = samples
        for s in samples:
            for ft in features:
                if table.at[s, ft]:
                    counts_csv.writerow([case_id, s, ft, int(table.at[s, ft])])
        metas.append(meta.rename_axis("sample_id").reset_index().assign(case_id=case_id))
        for pseudocount, p_adjust in fits:
            res = fit(table, meta, order, pseudocount, p_adjust)
            for (feature, covariate), r in res.iterrows():
                term, level = TERM.match(covariate).groups()
                rows.append(
                    [
                        case_id,
                        repr(float(pseudocount)),
                        p_adjust,
                        feature,
                        term,
                        level or "",
                        repr(float(r["Log(FC)"])),
                        repr(float(r["SE"])),
                        repr(float(r["W"])),
                        repr(float(r["pvalue"])),
                        repr(float(r["qvalue"])),
                        str(bool(r["Signif"])).lower(),
                    ]
                )
    write_gz("counts.csv.gz", counts_text.getvalue())
    # one wide table: case_id, sample_id, then each case's covariates in order of appearance
    metadata = pd.concat(metas, ignore_index=True)
    metadata = metadata[["case_id"] + [col for col in metadata.columns if col != "case_id"]]
    write_gz("metadata.csv.gz", metadata.to_csv(index=False, lineterminator="\n"))
    text = io.StringIO()
    w = csv.writer(text, lineterminator="\n")
    w.writerow(
        [
            "case_id",
            "pseudocount",
            "p_adjust",
            "feature_id",
            "term",
            "level",
            "log_fc",
            "se",
            "w",
            "p_value",
            "q_value",
            "significant",
        ]
    )
    w.writerows(rows)
    write_gz("expected.csv.gz", text.getvalue())


if __name__ == "__main__":
    main()
