"""Stress tests and an equal-prior interpretation of the promoter bound."""

import argparse
from itertools import combinations, product
from math import log, sqrt
from statistics import fmean

import numpy as np

from activation.extract import SCHEDULE, require
from activation.tables import table
from footprint_atlas import mixture, response
from . import promoter, select

FAMILY = 12 * 4 * 2 * (21 + 3) * 2
FOCUS = "b1_7sites"


def balanced(p, q, early, late, n, m):
    """Uniform time prior. Sharp common-mass bounds use only marginal means."""
    keep = (p + q) > 0
    p, q = p[keep], q[keep]
    both = np.minimum(p, q)
    common = float(both.sum())
    y = float(0.5 + (late - early) / 2)
    x = 1 - common / 2
    gain = y - x
    # The late and early allocations of promoter calls can vary separately.
    lo = mixture._limit(both, q, late, False) - mixture._limit(both, p, early, True)
    hi = mixture._limit(both, q, late, True) - mixture._limit(both, p, early, False)
    require(lo <= hi + 1e-10 and lo >= 2 * gain - 1e-9, "Common mass lower bound")
    cost = sqrt(0.5 * log(FAMILY / 0.05) * (1 / n + 1 / m))
    best = max(y, 1 - y) - x
    return dict(
        first_n=int(n),
        second_n=int(m),
        early_active=float(early),
        late_active=float(late),
        shared=common,
        promoter=y,
        pattern=x,
        advantage=gain,
        either=best,
        read_lower=gain - cost,
        either_lower=best - cost,
        shared_lo=lo,
        shared_hi=hi,
        conditional_lo=lo / common if common else None,
        bits_floor=2 * max(0.0, best) ** 2 / log(2),
        independent_bits_floor=2 * max(0.0, best - cost) ** 2 / log(2),
        one_label_budget=max(0.0, gain),
        both_budget=max(0.0, gain) / 2,
    )


def time_pairs(data):
    for s, name, test, view in product(
        ("main", "control"), promoter.DESIGNS, (1, 2), promoter.VIEWS
    ):
        p, y, n = promoter.design(data, name, s, test, view)
        points = promoter.SAMPLES[s]
        for j, k in combinations(range(len(points)), 2):
            yield dict(
                series=s,
                design=name,
                test=test,
                view=view,
                early=points[j],
                late=points[k],
                **balanced(p[j], p[k], y[j], y[k], n[j], n[k]),
            )


def average(rows):
    require(len(rows) == len({r["design"] for r in rows}) >= 1, "Replicated grouping")
    value = fmean(r["lower"] for r in rows)
    sq = sum(r["factor"] for r in rows)
    n = len(rows)
    cost = sqrt(2 * log(4 / 0.05) * sq) / n
    return dict(
        n=n,
        held=value,
        positive=sum(r["lower"] > 1e-8 for r in rows),
        read_lower=value - cost,
        half_depth=value - cost * sqrt(2),
        quarter_depth=value - cost * 2,
        tenth_depth=value - cost * sqrt(10),
        one_label_budget=max(0.0, value),
        both_budget=max(0.0, value) / 2,
    )


def ablate(data, rows):
    """No optimization. Delete one time, one whole background or one design."""
    out = []
    for view in promoter.VIEWS:
        subset = [r for r in rows if r["view"] == view and r["series"] == "main"]
        require(len(subset) == 12, "Expected one comparison per design")
        for omitted in (None, *SCHEDULE):
            items = []
            for r in subset:
                p, y, n = promoter.design(data, r["design"], "main", 2, view)
                c = np.array(
                    [
                        float(r[f"c{i}"]) if t != omitted else 0.0
                        for i, t in enumerate(SCHEDULE)
                    ]
                )
                norm = abs(c).sum()
                if norm > 0:
                    c /= norm
                gap = response.witness(p, y, c)["signed_lower"]
                items.append(
                    dict(design=r["design"], lower=gap, factor=float((c * c / n).sum()))
                )
            if omitted is not None:
                out.append(
                    dict(view=view, mode="omit_time", value=omitted, **average(items))
                )
                continue
            out.append(dict(view=view, mode="all", value="all", **average(items)))
            for g in ("b0", "b1", "b2"):
                for mode in ("omit_background", "only_background"):
                    partial = [
                        v
                        for v in items
                        if v["design"].startswith(g) == (mode == "only_background")
                    ]
                    out.append(dict(view=view, mode=mode, value=g, **average(partial)))
            for name in promoter.DESIGNS:
                out.append(
                    dict(
                        view=view,
                        mode="omit_design",
                        value=name,
                        **average([v for v in items if v["design"] != name]),
                    )
                )
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = promoter.panel()
    pairs = list(time_pairs(data))
    require(2 * len(pairs) == FAMILY, "Comparison family size")
    tests = ablate(data, promoter.fixed())
    for key, values in (("guess", pairs), ("sensitivity", tests)):
        table(key, values, args.write, directory=select.RESULTS)
    for r in pairs:
        if (
            r["view"] == "layout"
            and r["design"] == FOCUS
            and r["early"] == 120
            and r["late"] in (1440, 2880)
        ):
            print(
                f"{r['series']:7}  replicate {r['test']}  2 to {r['late'] // 60} h   promoter {r['promoter']:.2%}  pattern {r['pattern']:.2%}  lower {r['read_lower']:+.2%}"
            )
    for r in tests:
        if r["view"] == "layout" and r["mode"] in (
            "only_background",
            "omit_background",
        ):
            print(f"{r['mode']:16} {r['value']}   lower {r['held']:+.2%}")


if __name__ == "__main__":
    main()
