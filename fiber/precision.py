"""Assess numerical stability of the regional screen with fresh permutation draws."""

import argparse
import csv
from math import log, log1p
from pathlib import Path
import numpy as np

from benchmark import write
from forecast import D
from holdout import independent, profile
from panel import logits, panel
from regional import BATCH, FAMILY, NAMES, contrasts, direct
from sources import require, cache_root

REPEATS = 9_999_999
CUT = 0.05 / FAMILY


def bound(k, n, tests=12, alpha=0.01):
    """Two-sided simultaneous Chernoff bounds for fixed-depth Bernoulli trials."""
    require(
        0 <= k <= n and n > 0 and tests > 0 and 0 < alpha < 1,
        "Invalid simulation counts",
    )
    f = k / n
    cutoff = log(2 * tests / alpha) / n

    def inside(p):
        d = f * (log(f) - log(p)) if f else 0
        d += (1 - f) * (log1p(-f) - log1p(-p)) if f < 1 else 0
        return d <= cutoff

    def limit(edge):
        good, bad = f, edge
        for _ in range(64):
            mid = (good + bad) / 2
            if mid in (good, bad):
                break
            if inside(mid):
                good = mid
            else:
                bad = mid
        return bad

    return limit(0.0), limit(1.0)


def audit(key, item, forecast, old, rng, n):
    # Reconstruct the linear contrasts, then work on the uncentred Gram matrix.
    pos = np.flatnonzero((item["calls"] >= 0).all(axis=0) & (D > 32))
    x = item["calls"][:, pos].astype(float)
    pred = 1 / (1 + np.exp(-forecast[:, pos]))
    z = contrasts(pred[0] - pred[1], D[pos])
    linear = x @ z
    gram = (x @ x.T) / len(pos)
    w = np.zeros(len(x))
    groups = []
    for strand in (0, 1):
        ix = np.flatnonzero(item["rev"] == strand)
        is_ref = item["version"][ix] == 0
        k = int(is_ref.sum())
        w[ix] = np.where(is_ref, 0.5 / k, -0.5 / (len(ix) - k))
        groups.append((ix, k))
    observed = direct(w @ x, z)
    np.testing.assert_allclose(
        observed, [float(old[t]["observed"]) for t in NAMES], atol=1e-10
    )
    threshold = np.abs(observed) - 1e-12
    extreme = np.zeros(4, dtype=int)
    for start in range(0, n, BATCH):
        size = min(n - start, BATCH)
        u = np.empty((size, len(x)))
        for ix, k in groups:
            u[:, ix] = -0.5 / (len(ix) - k)
            ranks = rng.random((size, len(ix)))
            # Each subset with k members is equally likely by exchangeability.
            chosen = np.argpartition(ranks, k - 1, axis=1)[:, :k]
            u[np.arange(size)[:, None], ix[chosen]] = 0.5 / k
        linear_stats = u @ linear
        shape = np.einsum("ij,ij->i", u @ gram, u) - linear_stats[:, 2] ** 2
        stats = np.column_stack((linear_stats, shape))
        extreme += (np.abs(stats) >= threshold).sum(axis=0)
    rows = []
    for t, count in zip(NAMES, extreme, strict=True):
        p = (int(count) + 1) / (n + 1)
        lo, hi = bound(int(count), n)
        rows.append(
            dict(
                region=key,
                method=t,
                initial_p=old[t]["p"],
                extreme=int(count),
                draws=n,
                p=p,
                adjusted=min(1.0, p * FAMILY),
                low=lo,
                high=hi,
                precision="below"
                if hi < CUT
                else ("above" if lo > CUT else "uncertain"),
            )
        )
    return rows


def run(d, dest):
    previous = {}
    with (dest / "regional.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            previous.setdefault(row["region"], {})[row["method"]] = row
    selected = [
        key
        for key, entries in previous.items()
        if any(r["p"] and float(r["p"]) <= 2 * CUT for r in entries.values())
    ]
    require(selected == ["6-05", "1-30", "3-20"], "Unexpected numerical audit set")
    rng = np.random.default_rng(6329)
    out = []
    for k, s, item in panel(d, False) + independent(d):
        if k not in selected:
            continue
        require(s["pass"], "Excluded region")
        z = (
            logits(d, k, item)[0]
            if previous[k]["smfnet"]["panel"] == "initial"
            else profile(d, k, item)
        )
        out.extend(audit(k, item, z, previous[k], rng, REPEATS))
        print(k, "numerical audit complete", flush=True)
    require(len(out) == 12, "Expected 12 estimates")
    write(dest / "precision.csv", out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
