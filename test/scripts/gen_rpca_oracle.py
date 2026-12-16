#!/usr/bin/env python
"""Generate parity-oracle fixtures and goldens for `rpca` and `phylo_rpca`.

The C++ implementation (src/rpca_core.cpp) is a port of gemelli's RPCA
(gemelli 0.0.13: `gemelli.rpca.rpca`, `phylogenetic_rpca`, `optspace_helper`,
`gemelli.optspace.OptSpace`, `gemelli.preprocessing.matrix_rclr` and
`fast_unifrac`; BSD-3-Clause, Copyright (c) 2019, Cameron Martino).
This script runs gemelli itself, step by step, as the independent numeric
oracle. The only change to gemelli is the random start of its initial
truncated SVD (`scipy.sparse.linalg.svds`), which is seeded here so the oracle
is reproducible; ARPACK converges to the same leading singular subspace from
any start, so the seed does not change the fit beyond rounding.

Outputs, all deterministic:
  data/rpca/<case>.table.csv      sample_id,feature_id,value  (the input)
  data/rpca/<case>.nwk            the input tree (phylo cases)
  data/rpca/<case>.samples.csv    sample_id,axis,coordinate   (biplot scores)
  data/rpca/<case>.features.csv   feature_id,axis,coordinate  (loadings)
  data/rpca/<case>.eigen.csv      axis,eigenvalue,proportion_explained
  data/rpca/<case>.distances.csv  sample_a,sample_b,distance  (gemelli's DM)
  data/rpca/oracle.manifest.txt   versions and case descriptions
  data/rpca/goldens.sha256        sha256 of every expected file
  test/cpp/rpca_oracle.hpp        intermediate values for the C++ unit tests

Axes are 0-indexed, as `pcoa` numbers them. Scores and loadings are defined up
to a sign per axis (an SVD's), so tests align signs before comparing. Phylo
cases name every internal node, so loadings join on the tree's names; gemelli's
own `n<index>` names are mapped back to them through the nodes themselves.

Usage (an environment with gemelli 0.0.13, e.g. mib's):
  python test/scripts/gen_rpca_oracle.py
"""

import functools
import hashlib
import importlib.metadata
import os
import re

import numpy as np
import scipy
from scipy.sparse.linalg import svds
from scipy.spatial.distance import cdist

import biom
import skbio
import gemelli.optspace
import gemelli.preprocessing
from gemelli.matrix_completion import MatrixCompletion
from gemelli.preprocessing import bp_read_phylogeny, fast_unifrac, matrix_rclr
from gemelli.rpca import optspace_helper, rpca_table_processing

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
OUTDIR = os.path.join(ROOT, "data", "rpca")
HEADER = os.path.join(ROOT, "test", "cpp", "rpca_oracle.hpp")
SEED = 42


def _case_rng(name):
    """Independent, reorder-stable RNG for one case (as gen_procrustes_oracle.py)."""
    tag = int.from_bytes(hashlib.sha256(name.encode()).digest()[:8], "little")
    return np.random.default_rng(np.random.SeedSequence([SEED, tag]))


def _seed_svds(rng):
    """Seed the svds gemelli imports by name (optspace and preprocessing)."""
    seeded = functools.partial(svds, rng=rng)
    gemelli.optspace.svds = seeded
    gemelli.preprocessing.svds = seeded


def _counts(rng, n, m, density):
    """A sparse count matrix in which every sample and feature has a nonzero."""
    while True:
        X = rng.poisson(rng.gamma(0.6, 20.0, size=(1, m)), size=(n, m))
        X = X * (rng.random((n, m)) < density)
        if (X.sum(0) > 0).all() and (X.sum(1) > 0).all():
            return X.astype(float)


def _ids(prefix, k):
    # zero-padded so text order is numeric order: the C++ sorts ids as text
    return [f"{prefix}{i:03d}" for i in range(k)]


def _write_table(path, X, sids, fids):
    with open(path, "w") as fh:
        fh.write("sample_id,feature_id,value\n")
        for i, s in enumerate(sids):
            for j, f in enumerate(fids):
                if X[i, j]:
                    fh.write("%s,%s,%.17g\n" % (s, f, X[i, j]))


def _write_long(path, header, ids, mat):
    with open(path, "w") as fh:
        fh.write(header + "\n")
        for i, x in enumerate(ids):
            for axis in range(mat.shape[1]):
                fh.write("%s,%d,%.17g\n" % (x, axis, mat[i, axis]))


def _write_eigen(path, s, p):
    with open(path, "w") as fh:
        fh.write("axis,eigenvalue,proportion_explained\n")
        for axis in range(len(s)):
            fh.write("%d,%.17g,%.17g\n" % (axis, s[axis], p[axis]))


def _write_distances(path, ids, D):
    with open(path, "w") as fh:
        fh.write("sample_a,sample_b,distance\n")
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                fh.write("%s,%s,%.17g\n" % (ids[i], ids[j], D[i, j]))


def _ordination(case, sids, fids, ord_res, dist_res, n_components):
    """Write gemelli's ordination and distances for one case."""
    k = n_components  # gemelli pads a 2-component fit with a zero PC3; drop it
    _write_long(
        f"{OUTDIR}/{case}.samples.csv",
        "sample_id,axis,coordinate",
        sids,
        ord_res.samples.loc[sids].to_numpy()[:, :k],
    )
    _write_long(
        f"{OUTDIR}/{case}.features.csv",
        "feature_id,axis,coordinate",
        fids,
        ord_res.features.loc[fids].to_numpy()[:, :k],
    )
    _write_eigen(
        f"{OUTDIR}/{case}.eigen.csv",
        ord_res.eigvals.to_numpy()[:k],
        ord_res.proportion_explained.to_numpy()[:k],
    )
    _write_distances(f"{OUTDIR}/{case}.distances.csv", sids, dist_res.filter(sids).data)


def rpca_case(case, n, m, density, n_components):
    """Plain RPCA on a random table; returns intermediates for the C++ header."""
    rng = _case_rng(case)
    _seed_svds(rng)
    X = _counts(rng, n, m, density)
    sids, fids = _ids("S", n), _ids("F", m)
    _write_table(f"{OUTDIR}/{case}.table.csv", X, sids, fids)
    table = biom.Table(X.T, fids, sids)
    table = rpca_table_processing(table)  # gemelli's defaults: drop all-zero rows
    rclr = matrix_rclr(table.matrix_data.toarray().T)
    ord_res, dist_res = optspace_helper(
        rclr, table.ids("observation"), table.ids(), n_components=n_components
    )
    _ordination(case, sids, fids, ord_res, dist_res, n_components)
    # the low-rank fit itself, which is sign- and rotation-invariant
    opt = MatrixCompletion(n_components=n_components, max_iterations=5)
    _seed_svds(_case_rng(case + ":refit"))
    opt.fit(rclr)
    return {
        "counts": X,
        "rclr": rclr,
        "solution": opt.solution,
        "distances": cdist(opt.U, opt.U),
        "eigvals": ord_res.eigvals.to_numpy()[:n_components],
        "proportion": ord_res.proportion_explained.to_numpy()[:n_components],
    }


def _random_tree(rng, tips):
    """A random rooted tree in newick, every internal node named, under a
    single-child chain (root -> u1 -> u0 -> the random tree), which the port
    must collapse as gemelli does. `_zero_lengths` adds zero-length branches."""
    nodes = [(t, float(np.round(rng.uniform(0.1, 2.0), 3))) for t in tips]
    k = 0
    while len(nodes) > 1:
        i, j = sorted(rng.choice(len(nodes), 2, replace=False))
        b, a = nodes.pop(j), nodes.pop(i)
        length = float(np.round(rng.uniform(0.05, 1.5), 3))
        nodes.append((f"({a[0]}:{a[1]},{b[0]}:{b[1]})i{k}", length))
        k += 1
    body, length = nodes[0]
    # a single-child chain: u1 (len 0.7) -> u0 (len 1.1) -> the old root
    newick = f"(({body}:{length})u0:1.1)u1:0.7"
    return f"({newick})root;"


def _zero_lengths(newick, tip, internal):
    """Set the branch above `tip` and above `internal` to zero length."""
    for name in (tip, internal):
        newick = re.sub(rf"([(,)]){name}:[0-9.]+", rf"\g<1>{name}:0.0", newick, count=1)
    return newick


def phylo_case(case, n, n_tips, n_features, density, n_components):
    """phylo-RPCA on a random table over a random tree (some tips unused)."""
    rng = _case_rng(case)
    _seed_svds(rng)
    tips = _ids("T", n_tips)
    newick = _zero_lengths(_random_tree(rng, tips), tips[1], "i2")
    tree_fp = f"{OUTDIR}/{case}.nwk"
    with open(tree_fp, "w") as fh:
        fh.write(newick + "\n")
    used = sorted(rng.choice(tips, n_features, replace=False).tolist())
    X = _counts(rng, n, n_features, density)
    sids = _ids("S", n)
    _write_table(f"{OUTDIR}/{case}.table.csv", X, sids, used)
    table = rpca_table_processing(biom.Table(X.T, used, sids))
    phylogeny = bp_read_phylogeny(table, tree_fp, 0)
    # fast_unifrac renames internal nodes to n<index>: keep their own names
    names = {id(node): node.name for node in phylogeny.postorder(include_self=True)}
    counts_by_node, tree_index, branch_lengths, fids, _ = fast_unifrac(table, phylogeny)
    # gemelli means to drop zero-length nodes here, but its filter,
    # `branch_lengths.sum(0) > 0`, is one boolean for the whole vector, so it
    # keeps them as features with no observed value. The port drops them.
    keep = np.asarray(branch_lengths) > 0
    counts_by_node, branch_lengths = counts_by_node[:, keep], branch_lengths[keep]
    fids = [f for f, k in zip(fids, keep) if k]
    own = []
    for fid in fids:
        node = tree_index["id_index"][int(fid[1:])] if fid not in used else None
        own.append(fid if node is None else names[id(node)])
    rclr = matrix_rclr(counts_by_node, branch_lengths=branch_lengths)
    ord_res, dist_res = optspace_helper(
        rclr, own, table.ids(), n_components=n_components
    )
    _ordination(case, sids, own, ord_res, dist_res, n_components)
    # the input tree as arrays, preorder, for the C++ test of BuildNodeFeatures
    nodes = list(skbio.TreeNode.read([newick]).preorder(include_self=True))
    index = {id(node): i for i, node in enumerate(nodes)}
    return {
        "tree_names": [node.name for node in nodes],
        "tree_parent": [
            index[id(node.parent)] if node.parent else -1 for node in nodes
        ],
        "tree_lengths": [
            np.nan if node.length is None else node.length for node in nodes
        ],
        "table_features": used,
        "node_names": own,
        "branch_lengths": np.asarray(branch_lengths, float),
        "counts_by_node": counts_by_node.astype(float),
        "rclr": rclr,
        "distances": dist_res.filter(sids).data,
    }


# ── the C++ header ──
def _array(name, values):
    flat = ", ".join(
        "std::numeric_limits<double>::quiet_NaN()" if np.isnan(v) else "%.17g" % v
        for v in np.ravel(values)
    )
    return f"inline const std::vector<double> {name} = {{{flat}}};\n"


def _strings(name, values):
    joined = ", ".join(f'"{v}"' for v in values)
    return f"inline const std::vector<std::string> {name} = {{{joined}}};\n"


def write_header(small, phylo, versions):
    n, m = small["counts"].shape
    out = [
        "#pragma once\n",
        "//\n",
        "// RPCA oracle: expected values for the duckdb-miint port of gemelli's RPCA,\n",
        "// written by test/scripts/gen_rpca_oracle.py. NOT regenerated at test time.\n",
        f"// Reference implementation: {versions}\n",
        "// All matrices are row-major, samples x features, ids in text order.\n",
        "// NaN in an rclr matrix is a zero count (a missing value for OptSpace).\n",
        "\n#include <limits>\n#include <string>\n#include <vector>\n\n",
        "// clang-format off\n",
        "namespace rpca_oracle {\n\n",
        "// rpca_small: plain RPCA, 2 components\n",
        f"inline constexpr unsigned SMALL_N = {n};\n",
        f"inline constexpr unsigned SMALL_M = {m};\n",
        _array("SMALL_COUNTS", small["counts"]),
        _array("SMALL_RCLR", small["rclr"]),
        "// U S V^T after OptSpace: invariant to the factors' signs and rotation\n",
        _array("SMALL_SOLUTION", small["solution"]),
        _array("SMALL_DISTANCES", small["distances"]),
        _array("SMALL_EIGVALS", small["eigvals"]),
        _array("SMALL_PROPORTION", small["proportion"]),
        "\n// phylo_small: the node features phylo-RPCA builds from the tree\n",
        f"inline constexpr unsigned PHYLO_N = {phylo['counts_by_node'].shape[0]};\n",
        f"inline constexpr unsigned PHYLO_NODES = {phylo['counts_by_node'].shape[1]};\n",
        "// the input tree, preorder: each node's name, parent (-1: the root) and length\n",
        _strings("PHYLO_TREE_NAMES", phylo["tree_names"]),
        "inline const std::vector<int> PHYLO_TREE_PARENT = {%s};\n"
        % ", ".join(str(p) for p in phylo["tree_parent"]),
        _array("PHYLO_TREE_LENGTHS", phylo["tree_lengths"]),
        "// the table's columns (tip names), in order\n",
        _strings("PHYLO_TABLE_FEATURES", phylo["table_features"]),
        "// the node features, in gemelli's (postorder) order, by their tree names\n",
        _strings("PHYLO_NODE_NAMES", phylo["node_names"]),
        _array("PHYLO_BRANCH_LENGTHS", phylo["branch_lengths"]),
        _array("PHYLO_COUNTS_BY_NODE", phylo["counts_by_node"]),
        _array("PHYLO_RCLR", phylo["rclr"]),
        _array("PHYLO_DISTANCES", phylo["distances"]),
        "\n} // namespace rpca_oracle\n",
        "// clang-format on\n",
    ]
    with open(HEADER, "w") as fh:
        fh.writelines(out)


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    versions = ", ".join(
        f"{p} {importlib.metadata.version(p)}"
        for p in ("gemelli", "scikit-bio", "numpy", "scipy", "biom-format", "iow")
    )
    cases = {
        "rpca_small": "8 samples x 12 features, density 0.5, 2 components",
        "rpca_medium": "30 samples x 80 features, density 0.3, 3 components",
        "rpca_tall": "40 samples x 15 features (more samples than features), "
        "density 0.5, 3 components",
        "phylo_small": "10 samples, 12 of a 16-tip tree's tips, density 0.5, "
        "3 components; single-child chain at the root, a zero-length tip and "
        "internal branch, every internal node named; zero-length nodes dropped "
        "(see phylo_case)",
    }
    small = rpca_case("rpca_small", 8, 12, 0.5, 2)
    rpca_case("rpca_medium", 30, 80, 0.3, 3)
    rpca_case("rpca_tall", 40, 15, 0.5, 3)
    phylo = phylo_case("phylo_small", 10, 16, 12, 0.5, 3)
    write_header(small, phylo, versions)
    with open(f"{OUTDIR}/oracle.manifest.txt", "w") as fh:
        fh.write(f"# {versions}\n")
        for name, desc in cases.items():
            fh.write(f"{name}: {desc}\n")
    expected = sorted(
        f
        for f in os.listdir(OUTDIR)
        if f.endswith((".samples.csv", ".features.csv", ".eigen.csv", ".distances.csv"))
    )
    with open(f"{OUTDIR}/goldens.sha256", "w") as fh:
        for f in expected:
            digest = hashlib.sha256(open(f"{OUTDIR}/{f}", "rb").read()).hexdigest()
            fh.write(f"{digest}  {f}\n")
    print(f"wrote {len(expected)} goldens, {HEADER}")


if __name__ == "__main__":
    main()
