"""Assess compression of measured flanks, holding out whole molecules by strand."""

import argparse
from pathlib import Path
import numpy as np

from benchmark import write
from holdout import independent
from panel import panel
from patterns import OFFSET, classify
from sources import cache_root, require

MODELS = ("baseline", "labels", "continuous")
PARTS = ("total", "amount", "shape")
CONTRASTS = {
    "labels_gain": ("baseline", "labels"),
    "continuous_gain": ("baseline", "continuous"),
    "detail_gain": ("labels", "continuous"),
}


def predict(x, labels, outer, tx, test_labels):
    """Fit on training molecules only. Test outcomes are not arguments."""
    require(
        x.shape == (len(outer), 2) and tx.shape == (len(test_labels), 2),
        "Invalid flank fractions",
    )
    require(len(labels) == len(x) and len(outer) >= 5, "Training size")
    mean = outer.mean(axis=0)
    baseline = np.broadcast_to(mean, (len(tx), len(mean)))
    by_group = baseline.copy()
    covered = np.zeros(len(tx), bool)
    for g in range(4):
        group = labels == g
        if group.sum() >= 5:
            by_group[test_labels == g] = outer[group].mean(axis=0)
            covered[test_labels == g] = True
    center = x.mean(axis=0)
    a = x - center
    # A constant column of rationals may carry roundoff after centering.
    a[:, np.ptp(x, axis=0) == 0] = 0.0
    coef = np.linalg.lstsq(a, outer - mean, rcond=None)[0]
    full = np.clip(mean + (tx - center) @ coef, 0, 1)
    return (baseline, by_group, full), covered


def loss(predicted, truth):
    e = predicted - truth
    amount = e.mean(axis=1, keepdims=True)
    total = (e**2).mean()
    level = (amount**2).mean()
    shape = ((e - amount) ** 2).mean()
    require(abs(total - level - shape) < 1e-12, "Error partition")
    return total, level, shape


def region(k, item):
    c = item["calls"]
    v = item["version"]
    rev = item["rev"]
    mask = (c >= 0).all(axis=0) & (np.abs(OFFSET) > 32)
    left = mask & (OFFSET < 0) & (OFFSET >= -128)
    right = mask & (OFFSET > 0) & (OFFSET <= 128)
    outside = mask & (np.abs(OFFSET) > 128)
    require(
        min(
            left.sum(),
            right.sum(),
            (outside & (OFFSET < 0)).sum(),
            (outside & (OFFSET > 0)).sum(),
        )
        >= 5,
        "Unsupported region",
    )
    labels = classify(c, left, right, 50)
    x = np.column_stack((c[:, left].mean(axis=1), c[:, right].mean(axis=1)))
    require(
        np.array_equal(labels, 2 * (x[:, 0] >= 0.5) + (x[:, 1] >= 0.5)), "Label error"
    )
    y = c[:, outside].astype(float)
    rows = []
    for b in [0, 1]:
        for s in [0, 1]:
            a = (v == b) & (rev != s)
            t = (v == b) & (rev == s)
            require(min(a.sum(), t.sum()) >= 5, "Insufficient train/test")
            forecasts, covered = predict(x[a], labels[a], y[a], x[t], labels[t])
            row = dict(
                region=k,
                version=b,
                test_strand=s,
                train_n=int(a.sum()),
                test_n=int(t.sum()),
                targets=int(outside.sum()),
                used_n=int(covered.sum()),
                coverage=covered.mean(),
            )
            for m, f in zip(MODELS, forecasts, strict=True):
                for part, value in zip(PARTS, loss(f, y[t]), strict=True):
                    row[m + "_" + part] = value
            rows.append(row)
    return rows


def summarize(folds, models=MODELS, contrasts=CONTRASTS, seed=38524, has_coverage=True):
    """Each fold has equal weight, then each region in its own panel."""
    out = []
    rng = np.random.default_rng(seed)
    for panel_name in ("initial", "new"):
        by = {}
        for row in folds:
            if row["panel"] == panel_name:
                by.setdefault(row["region"], []).append(row)
        require(len(by) >= 2, "Need multiple regions")
        for rs in by.values():
            require(
                len(rs) == 4
                and len({(r["version"], r["test_strand"]) for r in rs}) == 4,
                "Expected four folds",
            )
        n = len(by)
        samples = rng.integers(n, size=(10000, n))

        def push(metric, values):
            mu = values.mean(axis=1)
            q = np.quantile(mu[samples].mean(axis=1), [0.025, 0.975])
            leave = (mu.sum() - mu) / (n - 1)
            out.append(
                dict(
                    panel=panel_name,
                    metric=metric,
                    regions=n,
                    mean=mu.mean(),
                    lower=q[0],
                    upper=q[1],
                    positive=int((mu > 0).sum()),
                    forward=values[:, 0].mean(),
                    reverse=values[:, 1].mean(),
                    omit_low=leave.min(),
                    omit_high=leave.max(),
                )
            )

        def vector(k):
            return np.array(
                [
                    [
                        np.mean([float(r[k]) for r in rs if int(r["test_strand"]) == s])
                        for s in (0, 1)
                    ]
                    for rs in by.values()
                ]
            )

        if has_coverage:
            push("coverage", vector("coverage"))
        for part in PARTS:
            values = {m: vector(m + "_" + part) for m in models}
            for m, val in values.items():
                push(m + "_" + part, val)
            for name, (a, b) in contrasts.items():
                push(name + "_" + part, values[a] - values[b])
    return out


def run(d, dest):
    dest.mkdir(parents=True, exist_ok=True)
    folds = []
    for stage, batch in (("initial", panel(d, False)), ("new", independent(d))):
        for k, s, item in batch:
            if s["pass"]:
                folds.extend(dict(panel=stage, **r) for r in region(k, item))
    require(len(folds) == 4 * 83, "Changed fold count")
    write(dest / "compression_folds.csv", folds)
    write(dest / "compression.csv", summarize(folds))
    print(
        "Cross-checked four-label and continuous forecasts on",
        len(folds),
        "technical folds.",
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
