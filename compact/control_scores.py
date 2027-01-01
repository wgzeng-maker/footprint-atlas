"""Summarize the fixed chromosome controls and their exact sensitivity to missing outcomes."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from statistics import mean
from .span import cohorts
from .sensitivity import breakpoints, one, first
from .study import OUT
from triage.flags import data, require, emit


METHODS = (("product", "direct"), ("profile", "paired"), ("controls", "combined"))


def scores(prefix):
    rows = data(OUT / (prefix + "_windows.csv"))
    for scope in ("display", "grid"):
        for subset in ("all", "chr8", "chr16", "R", "W", "exclude_first_two"):

            def include(r):
                if r["scope"] != scope:
                    return False
                if subset == "exclude_first_two":
                    return r["window"] not in ("R00", "R01")
                return subset == "all" or subset in (r["chrom"], r["window"][0])

            group = [r for r in rows if include(r)]
            for base, add in METHODS:
                a, b = [mean(F(r[k]) for r in group) for k in (base, add)]
                win = sum(F(r[add]) < F(r[base]) for r in group)
                yield dict(
                    scope=scope,
                    panel=subset,
                    windows=len(group),
                    pairs=sum(int(r["pairs"]) for r in group),
                    base=base,
                    added=add,
                    before=f"{float(a):.8f}",
                    after=f"{float(b):.8f}",
                    gain_percent=f"{float(100 * (1 - b / a)):.6f}",
                    wins=win,
                )


def modify(w, look, base, add):
    links = []
    for e in w.links:
        row = look[w.key, e.i, e.j]
        links.append(replace(e, paired=F(row[add]), independent=F(row[base])))
    return replace(w, links=links)


def robustness(prefix):
    lookup = {
        (r["window"], int(r["left"]), int(r["right"])): r
        for r in data(OUT / (prefix + "_pairs.csv"))
    }
    for key, group in zip(("all", "span"), cohorts(), strict=True):
        steps = breakpoints(group)
        for base, add in METHODS:
            windows = (
                [modify(w, lookup, base, add) for w in group]
                if base != "product"
                else group
            )
            obs = mean(mean(e.delta(e.y) for e in w.links) for w in windows)
            lo, hi = map(mean, zip(*(w.extremes() for w in windows), strict=True))
            require(obs != 0, "Tied on readable rows")
            sign = 1 if obs < 0 else -1
            idx = first(steps, lambda x: one(windows, x, sign)[0] * sign >= 0)
            threshold = steps[idx] if idx is not None else None
            prev, actual = None, None
            if threshold is not None:
                actual = one(windows, threshold, sign)[0]
                if idx:
                    prev = one(windows, steps[idx - 1], sign)[0]
                    require(
                        sign * prev < 0 <= sign * actual, "Bad sensitivity crossing"
                    )

            def points(x):
                return f"{float(10000 * x):.9f}" if x is not None else ""

            yield dict(
                cohort=key,
                base=base,
                added=add,
                difference=points(obs),
                minimum=points(lo),
                maximum=points(hi),
                reversal=str(threshold) if threshold is not None else "",
                reversal_pp=f"{float(100 * threshold):.9f}"
                if threshold is not None
                else "",
                previous=points(prev),
                at_reversal=points(actual),
            )


def run(prefix, write=False):
    models = list(scores(prefix))
    limits = list(robustness(prefix))
    estimates = {
        (r["base"], r["added"]): F(r["after"]) - F(r["before"])
        for r in models
        if r["scope"] == "display" and r["panel"] == "all"
    }
    for r in limits:
        require(
            abs(estimates[r["base"], r["added"]] - F(r["difference"])) < F(1, 10**7),
            "Outcome arithmetic differs",
        )
    emit(prefix + "_scores.csv", models, write, OUT)
    emit(prefix + "_sensitivity.csv", limits, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    for prefix in ("control", "tree"):
        run(prefix, args.write)
