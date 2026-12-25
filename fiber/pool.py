"""Transfer flank-based corrections across regions, holding out whole molecules."""

import argparse
from pathlib import Path
import numpy as np

from benchmark import write
from compression import PARTS, loss, summarize
from holdout import independent
from panel import panel
from patterns import OFFSET
from sources import cache_root, require

MODELS = ("baseline", "level", "labels", "fractions", "both")
CONTRASTS = {m + "_gain": ("baseline", m) for m in MODELS[1:]} | {
    "detail_gain": ("labels", "both"),
    "labels_extra": ("fractions", "both"),
    "spatial_gain": ("level", "both"),
}
INPUTS = {
    "level": ["mean"],
    "labels": ["LL", "LH", "HL", "HH"],
    "fractions": ["near", "opposite"],
    "both": ["LL", "LH", "HL", "HH", "near", "opposite"],
}


def prepare(item):
    c = item["calls"]
    use = (c >= 0).all(axis=0) & (np.abs(OFFSET) > 32)
    arm = use & (np.abs(OFFSET) <= 128)
    pos = OFFSET[use & ~arm]
    x = np.column_stack(
        [c[:, arm & sel].mean(axis=1) for sel in (OFFSET < 0, OFFSET > 0)]
    )
    y = c[:, use & ~arm].astype(float)
    require(
        np.isfinite(x).all() and (abs(pos) > 256).any(), "Insufficient flank coverage"
    )
    return dict(x=x, y=y, pos=pos, version=item["version"], rev=item["rev"])


def features(x, side, mode):
    """Orient the columns relative to the distant target, never to read direction."""
    if mode == "level":
        return x.mean(axis=1, keepdims=True)
    ordered = x[:, [side, 1 - side]]
    if mode == "fractions":
        return ordered
    label = 2 * (ordered[:, 0] >= 0.5) + (ordered[:, 1] >= 0.5)
    states = np.eye(4)[label.astype(int)]
    require(mode in ("labels", "both"), "Unknown forecast")
    return states if mode == "labels" else np.column_stack((states, ordered))


def masks(pos):
    for s, near in enumerate((pos < 0, pos > 0)):
        for b in range(6):
            select = near & ((abs(pos) - 129) // 64 == b)
            if select.any():
                yield s, b, select


def fit(training):
    """Demean within region, strand and version, then pool slopes only."""
    design = {(m, b): [] for m in INPUTS for b in ([-1] if m == "level" else range(6))}
    for d in training.values():
        for v in [0, 1]:
            for strand in [0, 1]:
                take = (d["version"] == v) & (d["rev"] == strand)
                x, y = d["x"][take], d["y"][take]
                require(len(x) >= 5, "Insufficient training data")

                def add(m, b, s, outcome):
                    z = features(x, s, m)
                    weight = 1 / np.sqrt(len(x))
                    design[m, b].append(
                        (
                            weight * (z - z.mean(axis=0)),
                            weight * (outcome - outcome.mean()),
                        )
                    )

                add("level", -1, 0, y.mean(axis=1))
                for s, b, j in masks(d["pos"]):
                    level = y[:, j].mean(axis=1)
                    for m in ("labels", "fractions", "both"):
                        add(m, b, s, level)
    beta = {}
    for k, items in design.items():
        require(items, "No training support for a band")
        a, b = zip(*items)
        beta[k] = np.linalg.lstsq(np.vstack(a), np.concatenate(b), rcond=1e-12)[0]
    return beta


def predict(beta, x, y, tx, pos):
    """Local site intercepts use the training strand, never the scored outer calls."""
    means = y.mean(axis=0)
    out = {"baseline": np.broadcast_to(means, (len(tx), len(pos)))}

    def shift(m, b, s):
        z = features(tx, s, m) - features(x, s, m).mean(axis=0)
        return (z @ beta[m, b])[:, None]

    out["level"] = np.clip(means + shift("level", -1, 0), 0.0, 1.0)
    for m in ("labels", "fractions", "both"):
        pred = np.full_like(out["baseline"], np.nan)
        for s, b, j in masks(pos):
            pred[:, j] = np.clip(means[j] + shift(m, b, s), 0.0, 1.0)
        require(np.isfinite(pred).all(), "Missing band")
        out[m] = pred
    return out


def evaluate(training, testing, title):
    require(not set(training).intersection(testing), "Repeated region")
    beta = fit(training)
    coefficients = [
        dict(test_panel=title, model=m, band=b, feature=t, estimate=w)
        for (m, b), vec in beta.items()
        for t, w in zip(INPUTS[m], vec, strict=True)
    ]
    rows = []
    for key, d in testing.items():
        for v in [0, 1]:
            for strand in [0, 1]:
                a = (d["version"] == v) & (d["rev"] != strand)
                test = (d["version"] == v) & (d["rev"] == strand)
                require(min(a.sum(), test.sum()) >= 5, "Insufficient local data")
                forecasts = predict(beta, d["x"][a], d["y"][a], d["x"][test], d["pos"])
                for guard in (128, 256):
                    j = abs(d["pos"]) > guard
                    r = dict(
                        panel=title,
                        region=key,
                        version=v,
                        test_strand=strand,
                        beyond=guard,
                        train_n=int(a.sum()),
                        test_n=int(test.sum()),
                        targets=int(j.sum()),
                    )
                    for m, pred in forecasts.items():
                        for part, z in zip(
                            PARTS, loss(pred[:, j], d["y"][test][:, j]), strict=True
                        ):
                            r[m + "_" + part] = z
                    rows.append(r)
    return coefficients, rows


def aggregate(rows):
    total = []
    for guard in (128, 256):
        subset = [r for r in rows if int(r["beyond"]) == guard]
        stats = summarize(subset, MODELS, CONTRASTS, seed=24517, has_coverage=False)
        total.extend(dict(beyond=guard, **r) for r in stats)
    return total


def run(d, dest):
    sets = [
        {k: prepare(item) for k, s, item in batch if s["pass"]}
        for batch in (panel(d, False), independent(d))
    ]
    params = []
    rows = []
    for i, title in enumerate(("initial", "new")):
        p, r = evaluate(sets[1 - i], sets[i], title)
        params.extend(p)
        rows.extend(r)
    require(len(rows) == 664, "Changed forecast count")
    dest.mkdir(parents=True, exist_ok=True)
    write(dest / "pool_coefficients.csv", params)
    write(dest / "pool_folds.csv", rows)
    write(dest / "pool.csv", aggregate(rows))
    print("Transferred corrections in both directions for all 83 regions.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
