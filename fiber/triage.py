"""Score DNA-only prioritization against measured, sampling-corrected shifts."""

import argparse
from pathlib import Path

import numpy as np

from benchmark import write
from forecast import D
from panel import logits, panel
from sources import cache_root, require


def endpoints(item, profile):
    """Rank using all common sequence targets. Use depth only for the observed endpoint."""
    ref, alt = item["seqs"]
    target = np.array(
        [
            a == b and a in "AT"
            for a, b in zip(ref[512:1536], alt[512:1536], strict=True)
        ]
    ) & (D > 10)
    profile = np.asarray(profile, dtype=float)
    require(profile.shape == (2, 1024) and np.isfinite(profile).all(), "Bad profile")
    p = np.exp(-np.logaddexp(0, -profile))
    predicted = np.mean((p[0, target] - p[1, target]) ** 2)
    n = []
    y = []
    for v in [0, 1]:
        c = item["calls"][item["version"] == v]
        n.append((c >= 0).sum(axis=0))
        y.append((c == 1).sum(axis=0))
    n = np.array(n)
    ix = target & (n.min(axis=0) >= 20)
    require(ix.any(), "No usable targets")
    n = n[:, ix]
    mean = np.array(y)[:, ix] / n
    noise = np.mean(np.sum(mean * (1 - mean) / (n - 1), axis=0))
    observed = np.mean((mean[0] - mean[1]) ** 2)
    return dict(
        targets=int(target.sum()),
        counted=int(ix.sum()),
        predicted=predicted,
        raw=observed,
        sampling=noise,
        corrected=observed - noise,
    )


def rank(rows):
    """Group membership is fixed before resampling either group."""
    require(
        len(rows) >= 24 and len({r["region"] for r in rows}) == len(rows),
        "Expected at least 24 distinct regions",
    )
    ordered = sorted(rows, key=lambda r: (-r["predicted"], r["region"]))
    quota = (len(rows) + 3) // 4
    records = [dict(r, rank=i + 1, top=int(i < quota)) for i, r in enumerate(ordered)]
    return contrast(records), records


def contrast(records):
    """Bootstrap with the supplied groups fixed, including after removing rank one."""
    top, rest = [
        np.array([r["corrected"] for r in records if r["top"] == v]) for v in (1, 0)
    ]
    require(min(len(top), len(rest)) >= 2, "Both ranking groups need multiple regions")
    rng = np.random.default_rng(6813)

    def draw(a):
        return a[rng.integers(len(a), size=(10000, len(a)))].mean(axis=1)

    lo, hi = np.quantile(draw(top) - draw(rest), [0.025, 0.975])
    leave = np.r_[
        (top.sum() - top) / (len(top) - 1) - rest.mean(),
        top.mean() - (rest.sum() - rest) / (len(rest) - 1),
    ]
    summary = dict(
        top_n=len(top),
        others_n=len(rest),
        top=top.mean(),
        others=rest.mean(),
        difference=top.mean() - rest.mean(),
        lower=lo,
        upper=hi,
        omit_low=leave.min(),
        omit_high=leave.max(),
    )
    return summary


def run(d, dest):
    dest.mkdir(parents=True, exist_ok=True)
    rows = [
        dict(region=k, **endpoints(item, logits(d, k, item)[0]))
        for k, s, item in panel(d, False)
        if s["pass"]
    ]
    require(len(rows) == 44, "Initial panel changed")
    summary, records = rank(rows)
    write(dest / "ranking.csv", [summary])
    write(dest / "ranking_regions.csv", records)
    print(
        "Top quarter minus rest",
        summary["difference"],
        "interval",
        summary["lower"],
        summary["upper"],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
