"""Fit and assess an incremental three-site forecast on measured mouse molecules."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from footprint_atlas.core import check
from activation.tables import table
from pairing.study import CHROMS
from . import panel

RESULTS = Path(__file__).resolve().with_name("results")
TESTS = (
    ("pairs", "score"),
    ("local", "local_score"),
    ("pairs", "smooth"),
    ("local", "pairs"),
    ("coin", "pairs"),
    ("pairs", "raw"),
)
VIEWS = ("all", "equal", "outside", "matched", "short")
LABELS = ("coin", "raw", "local", "local_score", "pairs", "score", "smooth")
NAMES = ("pairs", "score")
REPEATS = 10000


def losses(t, mask, target, pred, equal=False):
    y = target.y[mask]
    mass = target.sets[mask]
    ok = target.keep()[mask]
    w = ok.astype(float) if equal else mass * ok
    x = Counter(
        count=int(ok.sum()),
        weight=float(w.sum()),
        sets=int(mass @ ok),
        odd=int(target.odd[mask] @ ok),
    )
    for name, p in pred.items():
        x[name] = float(w @ ((1 - y) * p**2 + y * (1 - p) ** 2))
    return x


def evaluate(regions, fitted, nonlinear=False, verbose=False):
    records = []
    methods = NAMES if nonlinear else LABELS
    for v, r in enumerate(regions):
        if nonlinear and not r.window.startswith("W"):
            continue
        totals = defaultdict(Counter)
        props = {b: Counter() for b in panel.BANDS}
        for t in panel.batches(r, props, controls=not nonlinear, only_far=nonlinear):
            check(t.names == fitted.terms, "Incompatible feature columns")
            for band, mask in zip(panel.BANDS, (t.far, ~t.far), strict=True):
                if not mask.any():
                    continue
                check(
                    r.window not in fitted.training[r.chrom, band],
                    "Training/test overlap",
                )
                p = panel.forecast(fitted, r.chrom, t, band, mask, nonlinear)
                views = (
                    ("all",)
                    if nonlinear
                    else VIEWS[:-1]
                    if band == "far"
                    else ("short",)
                )
                for name in views:
                    target = t.y[name] if name in t.y else t.y["all"]
                    totals[name].update(losses(t, mask, target, p, name == "equal"))
        for name in ("all",) if nonlinear else VIEWS:
            v0 = totals[name]
            if not v0["weight"]:
                continue
            records.append(
                dict(
                    window=r.window,
                    chrom=r.chrom,
                    view=name,
                    triples=v0["count"],
                    sets=v0["sets"],
                    odd=v0["odd"],
                    **{k: float(v0[k] / v0["weight"]) for k in methods},
                )
            )
        if verbose and (v + 1) % 10 == 0:
            print("Scored", v + 1, "windows.", flush=True)
    return records


def compare(base, extra, chrom):
    """Stratified paired resampling with fixed fitted functions."""
    diff = base - extra
    rng = np.random.default_rng(panel.SEED + 705623)
    sim = np.zeros(REPEATS)
    effects = {}
    for c in CHROMS:
        part = diff[chrom == c]
        if part.size:
            sim += rng.choice(part, size=(REPEATS, part.size)).sum(axis=1)
        effects[c] = float(part.mean()) if len(part) else None
    n = len(diff)
    sim /= n
    low, high = np.quantile(sim, [0.025, 0.975])
    drop = (diff.sum() - diff) / (n - 1) if n > 1 else None
    ok = (
        all(x is not None and x > 0 for x in effects.values())
        and low > 0
        and drop is not None
        and float(drop.min()) > 0
    )
    return dict(
        n=n,
        improved=int(np.sum(diff > 0)),
        baseline=float(base.mean()),
        augmented=float(extra.mean()),
        gain=float(diff.mean()),
        relative=float(diff.mean() / base.mean()) if base.mean() else None,
        low=float(low),
        high=float(high),
        omit_min=float(drop.min()) if drop is not None else None,
        omit_max=float(drop.max()) if drop is not None else None,
        **effects,
        positive=int(ok),
    )


def summary(rows, nonlinear=False):
    for study in ("W",) if nonlinear else ("W", "R"):
        for view in ("all",) if nonlinear else VIEWS:
            group = [
                r for r in rows if r["window"].startswith(study) and r["view"] == view
            ]
            if not group:
                continue
            chrom = np.array([r["chrom"] for r in group])
            for b, t in TESTS[:1] if nonlinear else TESTS:
                base = np.array([r[b] for r in group])
                plus = np.array([r[t] for r in group])
                yield dict(
                    panel=study,
                    view=view,
                    base=b,
                    add=t,
                    triples=sum(r["triples"] for r in group),
                    sets=sum(r["sets"] for r in group),
                    **compare(base, plus, chrom),
                )


def results(regions, fit, trees=False, verbose=False):
    rows = evaluate(regions, fit, trees, verbose)
    inv = {(r["window"], r["band"]): r for r in fit.inventory}
    for r in rows:
        v = inv[r["window"], "short" if r["view"] == "short" else "far"]
        if r["view"] in ("short", "all", "equal"):
            check(
                r["triples"] == v["usable"]
                and r["sets"] == v["even"] + v["odd"]
                and r["odd"] == v["odd"],
                "Count change at scoring",
            )
        else:
            check(
                r["triples"] <= v["usable"] and r["sets"] <= v["even"] + v["odd"],
                "Restriction added observations",
            )
    out = list(summary(rows, trees))
    return (
        {"tree_windows": rows, "trees": out}
        if trees
        else {"windows": rows, "summary": out}
    )


def slopes(fit):
    for (chrom, band), bundle in fit.ridge.items():
        for m, values in bundle.items():
            yield dict(
                chrom=chrom,
                band=band,
                method=m,
                windows=len(fit.training[chrom, band]),
                **{
                    k: float(x)
                    for k, x in zip(("intercept", *fit.terms), values, strict=True)
                },
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument(
        "--trees",
        action="store_true",
        help="Also refit the optional nonlinear comparison",
    )
    p.add_argument(
        "--only-trees",
        action="store_true",
        help="Reuse the locked setup to verify the nonlinear comparison alone",
    )
    args = p.parse_args()
    regions = panel.inputs()
    trees = args.trees or args.only_trees
    fit = panel.fit(regions, nonlinear=trees, verbose=True)
    for name, records in (("inventory", fit.inventory), ("slopes", list(slopes(fit)))):
        table(name, records, args.write and not args.only_trees, RESULTS)
    for topic in ([False] if not args.only_trees else []) + ([True] if trees else []):
        for name, r in results(regions, fit, topic, True).items():
            table(name, r, args.write, RESULTS)
            if name in ("summary", "trees"):
                for x in r:
                    if x["add"] == "score":
                        print(
                            name,
                            x["panel"],
                            x["view"],
                            x["n"],
                            f"{x['relative']:+.4%} relative, {x['gain']:+.7f} ({x['low']:+.7f} to {x['high']:+.7f})",
                            flush=True,
                        )


if __name__ == "__main__":
    main()
