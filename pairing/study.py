"""Evaluate predictions across chromosomes without treating pairs as replicates."""

import argparse
import csv
from dataclasses import dataclass
import hashlib
from pathlib import Path

import numpy as np

from activation.tables import table
from footprint_atlas import data
from footprint_atlas.core import check
from . import features as f

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "pairing" / "results"
CHROMS = ("chr8", "chr16")
RIDGE = 0.001
RESAMPLES = 10000
SEED = 453752
CONTRASTS = (
    ("profile", "paired"),
    ("controls", "combined"),
    ("distance", "profile"),
    ("profile", "controls"),
    ("profile", "raw"),
    ("distance", "raw"),
    ("coin", "distance"),
)
BANDS = (
    ("primary", 50, 1024),
    ("close", 1, 50),
    ("short", 50, 150),
    ("medium", 150, 300),
    ("long", 300, 1024),
)


def inputs():
    src = ROOT / "support" / "provenance" / "recount.csv"
    check(
        hashlib.sha256(src.read_bytes()).hexdigest()
        == "aac43e856dcde48ba5bdb21de8454ee30bf9e7166e1a6360e0c4ce718d65e7cf",
        "Panel mapping changed",
    )
    with src.open(encoding="ascii") as stream:
        mapping = {
            r["window"]: r["region"].split(":")[0] for r in csv.DictReader(stream)
        }
    regions = []
    for w in data.files("archive"):
        d = w.predictions["WT"]
        x = w.measured["WT"]
        check(len(d) == 192, "Original simulation count")
        if w.name in ("R00", "R01"):
            d = d[48:]
        regions.append(f.make(w.name, mapping[w.name], w.positions["WT"], d, x))
    check(
        {r.name for r in regions} == mapping.keys() and len(regions) == 110,
        "Region inventory",
    )
    check(
        {r.chrom for r in regions} == set(CHROMS)
        and sum(r.n for r in regions) == 416587,
        "Pair inventory",
    )
    return regions


@dataclass
class Moments:
    x: np.ndarray
    xx: np.ndarray
    y: float
    xy: np.ndarray


def moments(r, far):
    v = r.counts["all"]
    ok = v.use & ((r.d >= f.CUT) == far)
    if not ok.any():
        return None
    w = v.total[ok] / v.total[ok].sum()
    x = r.x[ok]
    y = v.target[ok]
    return Moments(w @ x, (x.T * w) @ x, float(w @ y), (w * y) @ x)


def coefficients(moments, cols, penalty=RIDGE):
    """Center and scale each predictor only on the training windows."""
    check(len(moments) > 0 and penalty > 0, "Empty or unspecified fit")
    mu = np.mean([m.x for m in moments], axis=0)
    second = np.mean([m.xx for m in moments], axis=0)
    mean = float(np.mean([m.y for m in moments]))
    joint = np.mean([m.xy for m in moments], axis=0)
    var = second - np.outer(mu, mu)
    # Discard constant columns including distance knots beyond training support.
    selected = cols[var.diagonal()[cols] > 1e-12]
    scale = np.sqrt(var.diagonal()[selected])
    gram = var[np.ix_(selected, selected)] / np.outer(scale, scale)
    cov = (joint[selected] - mu[selected] * mean) / scale
    beta = np.zeros_like(mu)
    beta[selected] = np.linalg.solve(gram + penalty * np.eye(len(scale)), cov) / scale
    intercept = mean - mu @ beta
    check(np.isfinite(intercept), "Ridge fit failed")
    return np.r_[intercept, beta]


def fits(regions, far):
    stats = {r.name: moments(r, far) for r in regions if r.name.startswith("W")}
    for chrom in CHROMS:
        train = [
            r
            for r in regions
            if r.name in stats and stats[r.name] is not None and r.chrom != chrom
        ]
        check(train and len({r.chrom for r in train}) == 1, "Training split")
        coefs = np.stack(
            [
                coefficients([stats[r.name] for r in train], cols)
                for cols in train[0].columns.values()
            ],
            axis=1,
        )
        yield chrom, coefs, len(train)


def forecast(r, coef):
    check(list(r.columns) == list(f.METHODS), "Predictor order")
    clipped = np.clip(r.x @ coef[1:] + coef[0], 0, 1)
    out = dict(coin=np.full(r.n, 0.5), raw=r.raw)
    out.update({name: clipped[:, i] for i, name in enumerate(f.METHODS)})
    return out


def brier(weight, target, prediction):
    return float(
        weight @ (target * (1 - prediction) ** 2 + (1 - target) * prediction**2)
    )


def assess(r, select, subset, guesses, equal):
    q = r.counts[subset]
    use = select & q.use
    info = dict(
        pairs=int(select.sum()),
        covered=int((select & (q.reads >= f.MINIMUM)).sum()),
        informative=int(use.sum()),
        comparisons=int(q.total[use].sum()),
    )
    if not use.any():
        return dict(info, rate=None, **{k: None for k in guesses})
    freq = q.total[use].astype(float)
    w = np.full(len(freq), 1 / len(freq)) if equal else freq / freq.sum()
    target = q.target[use]
    rate = float(w @ target)
    return dict(
        info, rate=rate, **{k: brier(w, target, p[use]) for k, p in guesses.items()}
    )


def window_scores(regions):
    for far in (True, False):
        for chrom, coefs, n in fits(regions, far):
            for r in regions:
                if r.chrom != chrom:
                    continue
                preds = forecast(r, coefs)
                for band, lo, hi in BANDS:
                    if (lo >= f.CUT) != far:
                        continue
                    settings = [(band, "all", False)]
                    if band == "primary":
                        settings.extend(
                            [
                                ("equal", "all", True),
                                ("spanning", "spanning", False),
                                ("balanced", "balanced", False),
                            ]
                        )
                    for view, source, equal in settings:
                        res = assess(r, (r.d >= lo) & (r.d < hi), source, preds, equal)
                        yield dict(
                            window=r.name,
                            panel=r.name[0],
                            chrom=chrom,
                            training=n,
                            view=view,
                            **res,
                        )


def stratified(chrom):
    rng = np.random.default_rng(SEED)
    labels = np.asarray(chrom)
    draws = []
    for c in sorted(set(chrom)):
        ids = np.flatnonzero(labels == c)
        draws.append(rng.choice(ids, size=(RESAMPLES, len(ids))))
    return np.hstack(draws)


def summarize(rows):
    for panel in ("W", "R"):
        for view in dict.fromkeys(x["view"] for x in rows):
            all_rows = [r for r in rows if r["panel"] == panel and r["view"] == view]
            good = [r for r in all_rows if r["rate"] is not None]
            check(
                len(good) > 1 and len({r["chrom"] for r in good}) == 2,
                "Missing comparison group",
            )
            chrom = [r["chrom"] for r in good]
            draws = stratified(chrom)
            labels = np.asarray(chrom)
            for base, new in CONTRASTS:
                a, b = [np.array([r[k] for r in good]) for k in (base, new)]
                diff = a - b
                low, high = np.quantile(diff[draws].mean(1), [0.025, 0.975])
                omit = (diff.sum() - diff) / (len(good) - 1)
                parts = {c: float(diff[labels == c].mean()) for c in CHROMS}
                passed = all(x > 0 for x in (*parts.values(), low, min(omit)))
                yield dict(
                    panel=panel,
                    view=view,
                    base=base,
                    added=new,
                    windows=len(good),
                    pairs=sum(x["pairs"] for x in all_rows),
                    covered=sum(x["covered"] for x in all_rows),
                    informative=sum(x["informative"] for x in good),
                    comparisons=sum(x["comparisons"] for x in good),
                    probability=float(np.mean([x["rate"] for x in good])),
                    before=float(a.mean()),
                    after=float(b.mean()),
                    gain=float(diff.mean()),
                    relative=float(diff.mean() / a.mean()),
                    lo=float(low),
                    hi=float(high),
                    **parts,
                    omit_low=float(min(omit)),
                    omit_high=float(max(omit)),
                    better=int((diff > 0).sum()),
                    pass_rule=int(passed) if panel == "W" else None,
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    results = list(window_scores(inputs()))
    contrasts = list(summarize(results))
    check((len(results), len(contrasts)) == (880, 112), "Incomplete pairing results")
    for name, rows in (("windows", results), ("contrasts", contrasts)):
        table(name, rows, args.write, directory=RESULTS)
    for r in contrasts:
        if r["view"] == "primary" or (
            r["panel"] == "W" and r["added"] in ("paired", "combined")
        ):
            print(
                f"{r['panel']} {r['view']:8} {r['base']:8} to {r['added']:8} {100 * r['relative']:+.3f}% gain {r['gain'] * 1000:+.4f} [{r['lo'] * 1000:+.4f}, {r['hi'] * 1000:+.4f}] per thousand, {r['better']}/{r['windows']} windows"
            )


if __name__ == "__main__":
    main()
