#!/usr/bin/env python
"""Expected values for the progressive PCoA anchor-conditioning diagnostics.

Each fixture is a small point set split into anchors and one batch. Progressive PCoA
places the batch by ordinating the anchors alone (the reference frame) and the anchors
plus the batch together (the batch's block), then fitting the block's anchor rows onto
the reference. This script recomputes, in float64 with dense eigendecompositions, the
diagnostics of that one batch:

  scale     the fit's least-squares similarity scale from the block's anchor rows to
            the reference, in original units (fit scale * ref_norm / other_norm);
            1 when the block reproduces the anchors' geometry
  leverage  || H_B H_A^+ ||_op, with H = [1, Y] on the block's own coordinates for the
            anchor rows (A) and the batch rows (B): the size of the affine weights that
            place the batch from its anchors; +inf when a batch row leaves the affine
            span of the anchors
  rank      the numerical rank of the block's centered anchor rows
  m2        the procrustes disparity of the anchor fit (batch_anchor_m2)

Rank and affine span follow the extension's rule, here applied to float64 coordinates:
  1. Center the block (m rows, d axes) and take its singular values S and right
     singular vectors. Directions with S_k^2 <= max(m, d) * eps_fp32 * S_0^2 are at the
     floor of the fp32 ordination the extension uses, and are dropped by projecting
     every row onto the kept directions.
  2. On the kept directions, the rank counts the centered anchors' singular values
     above tau = max(a, d) * eps_fp32 * S_0.
  3. The leverage is the largest singular value of [1_b / sqrt(a) | D V_r Sigma_r^-1],
     where D is the batch rows minus the anchor centroid and V_r, Sigma_r come from the
     thin SVD of the centered anchors. When every batch row is in the anchors' affine
     span this equals || H_B H_A^+ ||_op, which the script checks with an explicit
     pseudo-inverse.
  4. The leverage is +inf when the rank is below the kept dimension and some batch row's
     component outside the anchors' affine span has Euclidean norm above tau.

The extension computes the same quantities from fp32 coordinates; its tests set the
tolerances.

The exact Euclidean fixture's points are printed as a C++ initializer and as an SQL
VALUES list, for the tests that rebuild it.

Usage:
  conda run -n base python -I test/scripts/gen_anchor_conditioning_oracle.py
"""
import numpy as np

EPS32 = float(np.finfo(np.float32).eps)


# 30 Gaussian points, first drawn with numpy 1.26.4's default_rng(0).normal(size=(30, 2)) and kept
# as literals, since numpy does not promise that stream across versions.
GAUSS = np.array(
    [
        [0.1257302210933933, -0.1321048632913019],
        [0.6404226504432821, 0.10490011715303971],
        [-0.535669373161111, 0.36159505490948474],
        [1.3040000451301372, 0.9470809631292422],
        [-0.7037352358069926, -1.2654214710460525],
        [-0.6232744625373522, 0.0413259793472436],
        [-2.3250307746388343, -0.21879166393254573],
        [-1.2459109472530652, -0.7322673547034516],
        [-0.5442589828573099, -0.31630015636915454],
        [0.4116305363741328, 1.0425133694426776],
        [-0.12853466294403426, 1.3664634705496859],
        [-0.6651946734866135, 0.3515100700930197],
        [0.9034701816518086, 0.09401229776087457],
        [-0.7434992493538084, -0.9217253762584194],
        [-0.45772582566733916, 0.2201951234700494],
        [-1.009618183538736, -0.20917557487171307],
        [-0.15922500991447772, 0.5408455846858077],
        [0.2146591225063409, 0.3553727090399214],
        [-0.6538286094183394, -0.12961363369276946],
        [0.7839754700613295, 1.4934311452207607],
        [-1.2590655321041202, 1.5139237747390626],
        [1.3458754237823045, 0.7813114007004275],
        [0.2644556303293035, -0.3139228145364278],
        [1.4580206835369587, 1.9602583164499647],
        [1.801634869866125, 1.31510376473437],
        [0.357380410658956, -1.2083186322821715],
        [-0.004454133120083229, 0.6564749350763358],
        [-1.2883614637495544, 0.39512206018200824],
        [0.42986369482223, 0.6960427239628685],
        [-1.184117966757189, -0.6617025720390349],
    ]
)


def _fixtures():
    """(name, anchor points, batch points, n_dims), anchors first."""
    return [
        # Two anchors and a batch sample far off their line: the block's one axis is
        # almost entirely the batch sample's, so it squeezes the anchors together.
        ("near_collapse", [[-1.0, 0.0], [1.0, 0.0]], [[1e-5, 4.0]], 1),
        # Both overlap residuals vanish, yet the block reproduces the anchors only up to a
        # scale.
        ("rescaled", [[1.0, 0.0], [-1.0, 0.0]], [[1.0, 1.0], [-1.0, -1.0]], 1),
        # Collinear anchors, a batch sample off their line: its placement is not
        # determined by the anchors.
        ("collinear", [[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]], [[0.0, 1.0]], 2),
        # The same anchors, a batch sample on their line: exactly lower-dimensional data.
        ("lower_dimensional", [[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]], [[2.5, 0.0]], 2),
        # The block squeezes the anchors: a small anchor residual hides a large scale and
        # leverage.
        (
            "squeezed",
            [[1.0, 0.0], [-1.0, 0.0]],
            [[0.01, np.sqrt(1.5)], [-0.01, -np.sqrt(1.5)]],
            1,
        ),
        # The anchors span a second direction that is small but real (about 3% of the
        # first): it stays above the fp32 floor, so the rank is 2 and the leverage finite.
        ("weak_axis", [[-1.0, 0.0], [1.0, 0.0], [0.0, 0.05]], [[0.2, 0.01]], 2),
        # Euclidean, full rank, anchors spanning the data: the block reproduces them.
        ("exact_euclidean", GAUSS[:10], GAUSS[10:], 2),
    ]


def _pcoa(points, d):
    """Classical PCoA by dense eigendecomposition: the top d axes, V * sqrt(lambda)."""
    d2 = ((points[:, None, :] - points[None, :, :]) ** 2).sum(-1)
    n = len(points)
    j = np.eye(n) - 1.0 / n
    w, v = np.linalg.eigh(-j @ d2 @ j / 2)
    top = np.argsort(w)[::-1][:d]
    return v[:, top] * np.sqrt(np.clip(w[top], 0, None))


def _fit(ref, other):
    """Scale in original units and disparity of the similarity fit of other onto ref."""
    rc, oc = ref - ref.mean(0), other - other.mean(0)
    rn, on = np.linalg.norm(rc), np.linalg.norm(oc)
    u, s, vt = np.linalg.svd((rc / rn).T @ (oc / on))
    fitted = (oc / on) @ (u @ vt).T * s.sum()
    return s.sum() * rn / on, float(((rc / rn - fitted) ** 2).sum())


def _span_and_leverage(ya, yb, tau):
    """Rank of the centered anchors and the leverage of the batch rows on them."""
    a, d = ya.shape
    c = ya.mean(0)
    _, s, vt = np.linalg.svd(ya - c, full_matrices=False)
    r = int((s > tau).sum())
    vr = vt[:r].T
    dev = yb - c
    off = dev - dev @ vr @ vr.T
    if r < d and np.linalg.norm(off, axis=1).max() > tau:
        return r, np.inf
    weights = np.c_[np.full(len(yb), 1 / np.sqrt(a)), dev @ vr / s[:r]]
    return r, float(np.linalg.norm(weights, 2))


def _diagnostics(anchors, batch, d):
    a = len(anchors)
    points = np.vstack([anchors, batch])
    ref = _pcoa(np.asarray(anchors), d)
    block = _pcoa(points, d)
    ya, yb = block[:a], block[a:]
    scale, m2 = _fit(ref, ya)

    m = len(block)
    _, sb, vbt = np.linalg.svd(block - block.mean(0), full_matrices=False)
    kept = vbt[sb**2 > max(m, d) * EPS32 * sb[0] ** 2].T
    tau = max(a, d) * EPS32 * sb[0]
    rank, leverage = _span_and_leverage(ya @ kept, yb @ kept, tau)
    if np.isfinite(leverage):
        ha = np.c_[np.ones(a), ya @ kept]
        hb = np.c_[np.ones(len(yb)), yb @ kept]
        direct = np.linalg.norm(hb @ np.linalg.pinv(ha), 2)
        assert np.isclose(direct, leverage, rtol=1e-9, atol=0), (direct, leverage)
    return scale, leverage, rank, m2


def main():
    print("numpy %s, eps_fp32 %r" % (np.__version__, EPS32))
    print("%-18s %2s %2s %2s %-22s %-22s %4s %s" % ("fixture", "d", "a", "b", "scale", "leverage", "rank", "m2"))
    exact = None
    for name, anchors, batch, d in _fixtures():
        anchors, batch = np.asarray(anchors, dtype=float), np.asarray(batch, dtype=float)
        scale, leverage, rank, m2 = _diagnostics(anchors, batch, d)
        print(
            "%-18s %2d %2d %2d %-22.17g %-22.17g %4d %.3g"
            % (name, d, len(anchors), len(batch), scale, leverage, rank, m2)
        )
        if name == "exact_euclidean":
            exact = (anchors, batch)

    anchors, batch = exact
    ids = ["a%02d" % i for i in range(len(anchors))] + ["b%02d" % i for i in range(len(batch))]
    points = np.vstack([anchors, batch])
    print("\nexact_euclidean points, C++ (row-major x, y; ids a00.. then b00..):")
    print(",\n".join("%r, %r" % (x, y) for x, y in points))
    print("\nexact_euclidean points, SQL VALUES (id, x, y):")
    print(",\n".join("('%s', %r, %r)" % (i, x, y) for i, (x, y) in zip(ids, points)))


if __name__ == "__main__":
    main()
