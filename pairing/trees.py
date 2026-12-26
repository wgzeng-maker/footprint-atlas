"""Optional nonlinear challenge on the same measured outcomes. No new model draws."""

import argparse
from collections import Counter
import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor
from activation.tables import table
from footprint_atlas import data
from footprint_atlas.core import check
from . import features as f, study

MODELS = ("profile", "controls", "paired", "combined")


def extended(pos, p, ij):
    """Summaries of local windows and eight equal-length sections along the interval."""
    i, j = ij
    cs = np.r_[0, np.cumsum(p)]
    extra = []
    for w in (16, 64, 128):
        neighbor = np.abs(pos[:, None] - pos[None, :]) <= w
        count = neighbor.sum(1)
        avg = (neighbor @ p) / count
        sd = np.sqrt(np.maximum(0, (neighbor @ (p * p)) / count - avg**2))
        for x in (avg, sd, count):
            extra.extend([np.minimum(x[i], x[j]), np.maximum(x[i], x[j])])
    # Coordinates are integers. The final position belongs to bin eight.
    start = pos[i]
    length = pos[j] - start
    boundaries = (
        [i]
        + [np.searchsorted(pos, start + length * k / 8) for k in range(1, 8)]
        + [j + 1]
    )
    sums = np.zeros(len(i))
    for a, b in zip(boundaries, boundaries[1:]):
        n = b - a
        v = cs[b] - cs[a]
        sums += v
        extra.extend([np.where(n > 0, v / np.maximum(1, n), -1), n])
    check(np.allclose(sums, cs[j + 1] - cs[i]), "Incomplete interval")
    return np.column_stack(extra)


def matrix(r, p):
    # Avoid giving ordered endpoint details only to the joint model.
    scores = f.profile_features(r.positions, p, r.ij)
    x = extended(r.positions, p, r.ij)
    i, j = r.ij
    c = r.columns["controls"]
    controls = r.x[:, c[-6:-4]]
    base = np.column_stack([r.d, p[i], p[j], scores, x])
    values = np.column_stack([base, controls, r.raw])
    n = base.shape[1]
    fields = dict(
        profile=np.arange(n),
        controls=np.arange(n + 2),
        paired=np.r_[0:n, n + 2],
        combined=np.arange(n + 3),
    )
    return values, fields


def score(regions, *, track=None, models=MODELS, depth=192, fitted=None):
    rates = {
        w.name: (w.predictions["WT"][:depth].sum(0) + 1) / (depth + 2)
        for w in data.files("archive")
        if w.name.startswith("W")
    }
    raw = {}
    full = {}
    for r in regions:
        if r.name not in rates:
            continue
        values, fields = matrix(r, rates[r.name])
        target = r.counts["all"]
        use = target.use & (r.d >= f.CUT)
        wt = target.total[use] / target.total[use].sum()
        raw[r.name] = values[use], target.target[use], wt
        if track is not None:
            full[r.name] = (values, use)
    check(
        len(raw) == 100
        and Counter(r.chrom for r in regions if r.name in raw)
        == {"chr8": 60, "chr16": 40},
        "Changed evaluation panel",
    )
    for chrom in study.CHROMS:
        train = [r.name for r in regions if r.name in raw and r.chrom != chrom]
        test = [r.name for r in regions if r.name in raw and r.chrom == chrom]
        x, y, w = [np.concatenate([raw[r][i] for r in train]) for i in range(3)]
        weight = w * len(y) / len(train)
        out = {r: dict(window=r, chrom=chrom) for r in test}
        for mode in models:
            idx = fields[mode]
            model = HistGradientBoostingRegressor(
                max_iter=80,
                learning_rate=0.08,
                max_leaf_nodes=15,
                min_samples_leaf=100,
                early_stopping=False,
                random_state=319,
                loss="squared_error",
            )
            model.fit(x[:, idx], y, sample_weight=weight)
            if fitted is not None:
                fitted[chrom, mode] = model, idx
            for key in test:
                rows, truth, weights = raw[key]
                if track is not None:
                    whole, use = full[key]
                    values = np.clip(model.predict(whole[:, idx]), 0, 1)
                    track.setdefault(key, {})[mode] = values
                    p = values[use]
                else:
                    p = np.clip(model.predict(rows[:, idx]), 0, 1)
                out[key][mode] = study.brier(weights, truth, p)
            print(chrom, mode, "scored", len(test), "windows", flush=True)
        yield from out.values()


def describe(rows):
    labels = [r["chrom"] for r in rows]
    draws = study.stratified(labels)
    for base, new in (("profile", "paired"), ("controls", "combined")):
        loss = np.array([r[base] for r in rows])
        diff = loss - [r[new] for r in rows]
        low, high = np.quantile(diff[draws].mean(1), [0.025, 0.975])
        yield dict(
            base=base,
            added=new,
            before=float(loss.mean()),
            after=float((loss - diff).mean()),
            gain=float(diff.mean()),
            relative=float(diff.mean() / loss.mean()),
            lo=float(low),
            hi=float(high),
            better=int((diff > 0).sum()),
            **{
                key: float(diff[np.asarray(labels) == key].mean())
                for key in study.CHROMS
            },
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = list(score(study.inputs()))
    summary = list(describe(rows))
    table("trees", rows, args.write, directory=study.RESULTS)
    table("tree_checks", summary, args.write, directory=study.RESULTS)
    for x in summary:
        print(
            x["base"],
            x["added"],
            f"{100 * x['relative']:+.3f}% relative reduction",
            x["better"],
            "of 100 windows",
        )


if __name__ == "__main__":
    main()
