"""Constrain every completion to preserve single-site percentages and all known calls."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from statistics import median
import argparse
import numpy as np

from footprint_atlas.fixed_marks import budgets, rounded, law, joint
from footprint_atlas.pair_evidence import ranges
from patches.tables import emit, require
from . import witness
from .audit import OUT

S = witness.UNIT
ORDER = ((0, 0), (0, 1), (1, 0), (1, 1), (0, -1), (1, -1), (-1, 0), (-1, 1), (-1, -1))


def ledger(x, y):
    h = Counter(zip(map(int, x), map(int, y), strict=True))
    return tuple(h[k] for k in ORDER)


def gain(q, a, b):
    return (abs(q * S - a) - abs(q * S - b)) * 100 / S


def limits(interval, a, b):
    return sorted(gain(x, a, b) for x in interval)


def statistic(a, b, h):
    selected = budgets(h)
    n = h[2] + h[3] + h[5] + selected[0]
    lo, hi = joint(h, *selected)
    law_table = law(h, *selected)
    low, high = limits((F(lo, n), F(hi, n)), a, b)
    expected = sum(p * gain(F(d, n), a, b) for d, p in law_table.items())
    cuts = {}
    for sign in (-1, 1):
        direction, t = witness.cut(a, b, sign)
        threshold = (n * t + S - 1) // S if direction > 0 else n * t // S
        cuts[sign] = max(lo, min(hi, threshold))
    return n, lo, hi, low, high, expected, cuts


def quota(x):
    return rounded((x == 1).sum(), (x >= 0).sum(), (x < 0).sum())


def fill(calls, targets, output, sign):
    qs = {p: quota(v) for p, v in calls.items()}
    cuts = {pair: r["cuts"][sign] for pair, r in output.items()}
    answer = witness.solve(calls, targets, sign, quotas=qs, thresholds=cuts)
    if answer is None:
        return None
    witness.check_calls(calls, answer)
    for p, z in calls.items():
        require(int(answer[p][z < 0].sum()) == qs[p], "Column total differs")
    gained = F(0)
    for pair, (a, b) in targets.items():
        x, y = (answer[p] for p in pair)
        n = int(x.sum())
        d = int(x @ y)
        result = gain(F(d, n), a, b)
        r = output[pair]
        require(
            n == r["n"] and result == r["high" if sign == 1 else "low"],
            "Incorrect solution",
        )
        gained += result
    return gained


def spanning(calls, p, q):
    """A measured call at or outside each endpoint. This is a proxy for span."""
    left = np.logical_or.reduce([v >= 0 for k, v in calls.items() if k <= p])
    right = np.logical_or.reduce([v >= 0 for k, v in calls.items() if k >= q])
    return left & right


def records(obs, by):
    for (count, w), group in sorted(by.items()):
        all_calls = obs[w]
        active = {p: all_calls[p] for p in sorted({i for pair in group for i in pair})}
        out = {}
        for (p, q), (a, b) in group.items():
            x, y = active[p], active[q]
            h = ledger(x, y)
            keep = spanning(all_calls, p, q)
            span = ledger(x[keep], y[keep])
            require(span[:4] == h[:4], "Lost jointly readable pair")
            iv = ranges(span)[1][1]
            u, v = limits(iv, a, b)
            n, lo, hi, low, high, expected, cuts = statistic(a, b, h)
            out[p, q] = dict(
                draws=count,
                window=w,
                left=p,
                right=q,
                readable=sum(h[:4]),
                rows=sum(h),
                spanned=sum(span),
                span_width=100 * (iv[1] - iv[0]),
                span_low=u,
                span_high=v,
                n=n,
                minimum=lo,
                maximum=hi,
                low=low,
                high=high,
                uniform=expected,
                cuts=cuts,
            )
        for s, label in [(-1, "attained_low"), (1, "attained_high")]:
            result = fill(active, group, out, s)
            require(result is not None, f"No simultaneous witness for {count} {w} {s}")
            for z in out.values():
                z[label] = result is not None
        yield from out.values()


def packed(entries):
    for r in entries:
        yield {
            k: (f"{float(v):.9f}" if isinstance(v, F) else v)
            for k, v in r.items()
            if k != "cuts"
        }


def summary(rows):
    for count, panel in product((192, 128), ("all", "R", "W")):
        h = [
            r
            for r in rows
            if r["draws"] == count and (panel == "all" or r["window"][0] == panel)
        ]

        def avg(k):
            return sum(r[k] for r in h) / len(h)

        yield dict(
            draws=count,
            panel=panel,
            pairs=len(h),
            windows=len({r["window"] for r in h}),
            attained_low=sum(r["attained_low"] for r in h),
            attained_high=sum(r["attained_high"] for r in h),
            low=avg("low"),
            high=avg("high"),
            uniform=avg("uniform"),
            span_low=avg("span_low"),
            span_high=avg("span_high"),
            median_width=median(r["span_width"] for r in h),
            median_observed=median(F(100 * r["readable"], r["spanned"]) for r in h),
            median_retained=median(F(100 * r["spanned"], r["rows"]) for r in h),
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    h = list(records(dict(witness.observations()), witness.targets()))
    stats = list(summary(h))
    for r in packed(stats):
        if r["panel"] == "all":
            print(r)
    emit("fixed_sites.csv.gz", packed(h), a.write, OUT)
    emit("fixed_summary.csv", packed(stats), a.write, OUT)


if __name__ == "__main__":
    main()
