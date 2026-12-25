"""Direction within the same measured flank class and the same count of marks."""

import argparse
from collections import defaultdict
from pathlib import Path
import numpy as np

from benchmark import write
from holdout import independent
from panel import panel
from patterns import OFFSET, classify
from sources import require, cache_root

BANDS = np.arange(6)
DRAWS = 19999


def pairs(item):
    c, v, rev, ident = [item[k] for k in ("calls", "version", "rev", "keys")]
    require(len(np.unique(ident)) == len(c), "Need distinct molecule keys")
    mask = (c >= 0).all(axis=0) & (np.abs(OFFSET) > 32)
    arm = mask & (np.abs(OFFSET) <= 128)
    left, right = arm & (OFFSET < 0), arm & (OFFSET > 0)
    require(min(left.sum(), right.sum()) >= 5, "Flank coverage failed")
    labels = classify(c, left, right, 50)
    counts = c[:, arm].sum(axis=1)
    delta = c[:, left].mean(axis=1) - c[:, right].mean(axis=1)
    groups = defaultdict(list)
    for i, k in enumerate(zip(v, rev, labels, counts, strict=True)):
        groups[k].append(i)
    matched = []
    for k in sorted(groups):
        ids = sorted(groups[k], key=lambda i: ident[i])
        matched.extend(zip(ids[::2], ids[1::2]))
    ij = np.array(matched, dtype=int).reshape((-1, 2))
    require(len(np.unique(ij)) == ij.size, "Reused molecule")
    a, b = ij.T
    valid = delta[a] != delta[b]
    first, second = a[valid], b[valid]
    dist = np.arange(129, 512)
    dist = dist[mask[512 - dist] & mask[512 + dist]]
    band = (dist - 129) // 64
    keep = np.bincount(band, minlength=6)
    y = np.zeros((len(first), 6))
    for j in BANDS[keep > 0]:
        d = dist[band == j]
        side = c[:, 512 - d].mean(axis=1) - c[:, 512 + d].mean(axis=1)
        y[:, j] = side[first] - side[second]
    return dict(
        n=len(c),
        pairs=len(a),
        tied=int((~valid).sum()),
        matched=ij,
        x=delta[first] - delta[second],
        hh=labels[first] == 3,
        y=y,
        sites=keep,
    )


def fit(training):
    xx = np.zeros(6)
    xy = np.zeros(6)
    for u in training.values():
        xx += (u["x"] @ u["x"]) * (u["sites"] > 0)
        xy += u["x"] @ u["y"]
    require(np.all(xx > 0), "No training support for a band")
    return xy / xx


def detail(row, beta, subset):
    j = (row["sites"] > 0) & (BANDS >= (2 if subset == "far" else 0))
    i = row["hh"] if subset == "HH" else np.ones(len(row["x"]), bool)
    if not j.any() or not i.any():
        return None
    y = row["y"][i][:, j]
    pred = row["x"][i, None] * beta[j]
    baseline = np.mean(y**2)
    model = np.mean((y - pred) ** 2)
    align = (y * pred).mean(axis=1)
    require(
        abs(baseline - model - 2 * align.mean() + np.mean(pred**2)) < 1e-12,
        "Gain identity",
    )
    return dict(
        used=len(y), baseline=baseline, model=model, gain=baseline - model
    ), align


def probability(weights, rng, n=DRAWS):
    """One independent sign per disjoint pair. A sign applies to all bands."""
    score = weights.sum()
    extreme = 0
    for i in range(0, n, 1000):
        signs = (
            2 * rng.integers(0, 2, size=(min(1000, n - i), len(weights)), dtype=np.int8)
            - 1
        )
        extreme += int(np.sum(signs @ weights >= score - 1e-13))
    return (1 + extreme) / (n + 1)


def summaries(rows):
    rng = np.random.default_rng(90944)
    out = []
    for name in ("initial", "new"):
        for subset in ("all", "far", "HH"):
            entries = [
                r
                for r in rows
                if r["panel"] == name and r["subset"] == subset and int(r["used"])
            ]
            n = len(entries)
            count = sum(int(r["used"]) for r in entries)
            summary = dict(panel=name, subset=subset, regions=n, pairs=count)
            out.append(summary)
            if n < 15 or count < 50:
                continue
            z = np.array([float(r["gain"]) for r in entries])
            boot = rng.integers(n, size=(10000, n))
            a, b = np.quantile(z[boot].mean(axis=1), [0.025, 0.975])
            deleted = (z.sum() - z) / (n - 1)
            baseline = np.mean([float(r["baseline"]) for r in entries])
            summary.update(
                baseline=baseline,
                model=baseline - z.mean(),
                mean=z.mean(),
                positive=int((z > 0).sum()),
                lower=a,
                upper=b,
                omit_low=deleted.min(),
                omit_high=deleted.max(),
            )
    return out


def evaluate(title, training, testing):
    require(not set(training).intersection(testing), "Training and evaluation overlap")
    beta = fit(training)
    rows = []
    aligned = []
    for k, case in testing.items():
        for subset in ("all", "far", "HH"):
            entry = dict(
                panel=title,
                region=k,
                subset=subset,
                molecules=case["n"],
                matched=case["pairs"],
                unpaired=case["n"] - 2 * case["pairs"],
                tied=case["tied"],
                mirrors=int(case["sites"].sum()),
                used=0,
            )
            result = detail(case, beta, subset)
            if result:
                record, u = result
                entry.update(record)
                if subset == "all":
                    aligned.append(u / len(u))
            rows.append(entry)
    return (
        rows,
        aligned,
        [dict(test_panel=title, band=i, slope=w) for i, w in enumerate(beta)],
    )


def run(d, dest):
    dest.mkdir(parents=True, exist_ok=True)
    groups = [
        {k: pairs(item) for k, s, item in batch if s["pass"]}
        for batch in (panel(d, False), independent(d))
    ]
    rows, sim, bands = [], [], []
    rng = np.random.default_rng(17491)
    for i, title in enumerate(("initial", "new")):
        records, w, coef = evaluate(title, groups[1 - i], groups[i])
        rows.extend(records)
        bands.extend(coef)
        if len(w) >= 15 and sum(map(len, w)) >= 50:
            weights = np.concatenate(w) / len(w)
            sim.append(
                dict(
                    panel=title,
                    regions=len(w),
                    pairs=len(weights),
                    alignment=weights.sum(),
                    draws=DRAWS,
                    p=probability(weights, rng),
                )
            )
    write(dest / "matched_regions.csv", rows)
    write(dest / "matched.csv", summaries(rows))
    write(dest / "matched_shuffle.csv", sim)
    write(dest / "matched_bands.csv", bands)
    print("Compared directional forecasts after exact flank-count matching.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
