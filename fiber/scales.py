"""How much profile difference is visible at progressively finer resolutions?"""

import argparse
from pathlib import Path

import numpy as np

from benchmark import write
from panel import logits, panel
from sources import cache_root, require

SCALES = (1024, 256, 64, 16, 1)
METRICS = ("measured", "orientation", "predicted", "alignment", "gain")


def project(x, pos, width):
    """Mean on observed coordinates in each bin, then lift to those same coordinates."""
    require(
        x.ndim == 2 and x.shape[1] == len(pos) > 0 and np.all(np.diff(pos) > 0),
        "Ordered observed sites required",
    )
    bins = pos // width
    begin = np.r_[0, 1 + np.flatnonzero(bins[1:] != bins[:-1])]
    count = np.diff(np.r_[begin, len(pos)])
    avg = np.add.reduceat(x, begin, axis=1) / count
    return np.repeat(avg, count, axis=1)


def bands(x, pos):
    last = np.zeros_like(x, dtype=float)
    for w in SCALES:
        now = project(x, pos, w)
        yield w, now - last
        last = now


def decompose(key, item, profiles):
    c = item["calls"]
    v = item["version"]
    rev = item["rev"]
    pos = np.flatnonzero((c >= 0).all(axis=0))
    s = np.exp(-np.logaddexp(0.0, -profiles[:, pos]))
    x = np.vstack((c[:, pos], s[0] - s[1]))
    records = []
    for w, part in bands(x, pos):
        read = part[:-1]
        p = part[-1]
        a, b = read[v == 0], read[v == 1]
        d = a.mean(axis=0) - b.mean(axis=0)
        f, r = [
            read[(v == 0) & (rev == k)].mean(axis=0)
            - read[(v == 1) & (rev == k)].mean(axis=0)
            for k in [0, 1]
        ]
        var = a.var(axis=0, ddof=1) / len(a) + b.var(axis=0, ddof=1) / len(b)
        records.append(
            dict(
                region=key,
                width=w,
                sites=len(pos),
                bins=len(np.unique(pos // w)),
                raw=(d * d).mean(),
                sampling=var.mean(),
                measured=(d * d - var).mean(),
                orientation=(f * r).mean(),
                predicted=(p * p).mean(),
                alignment=(p * d).mean(),
                gain=(2 * p * d - p * p).mean(),
            )
        )
    diff = x[:-1][v == 0].mean(axis=0) - x[:-1][v == 1].mean(axis=0)
    for k, target in [
        ("raw", np.mean(diff**2)),
        ("predicted", np.mean(x[-1] ** 2)),
        ("gain", np.mean(diff**2 - (diff - x[-1]) ** 2)),
    ]:
        require(
            abs(sum(r[k] for r in records) - target) < 1e-11,
            "Profile decomposition failed",
        )
    return records


def summarize(records):
    values = np.array([[[r[k] for k in METRICS] for r in block] for block in records])
    require(np.isfinite(values).all(), "Missing profile")
    data = np.concatenate([values, values.sum(axis=1, keepdims=True)], axis=1)
    n = len(data)
    rng = np.random.default_rng(50217)
    boot = rng.integers(n, size=(10000, n))
    shape = (10000, data.shape[1], len(METRICS))
    b = np.empty(shape)
    for i in range(0, len(b), 500):
        b[i : i + 500] = data[boot[i : i + 500]].mean(axis=1)
    lo99, a, z, h = np.quantile(b, [0.005, 0.025, 0.975, 0.995], axis=0)
    average = data.mean(axis=0)
    leave = (data.sum(axis=0) - data) / (n - 1)
    out = []
    for i, w in enumerate((*SCALES, "total")):
        for j, k in enumerate(METRICS):
            out.append(
                dict(
                    width=w,
                    metric=k,
                    regions=n,
                    mean=average[i, j],
                    lower=a[i, j],
                    upper=z[i, j],
                    lower99=lo99[i, j],
                    upper99=h[i, j],
                    omit_low=leave[:, i, j].min(),
                    omit_high=leave[:, i, j].max(),
                )
            )
    return out


def run(d, dest):
    dest.mkdir(parents=True, exist_ok=True)
    records = [
        decompose(k, item, logits(d, k, item)[0])
        for k, s, item in panel(d, False)
        if s["pass"]
    ]
    require(len(records) >= 24, "Insufficient regions")
    write(dest / "scales.csv", summarize(records))
    write(dest / "scales_regions.csv", [r for block in records for r in block])
    print("Profile decomposition checked on", len(records), "regions.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
