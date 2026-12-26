"""Which differences in inferred TF occupancy can the motif edges possibly express?"""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
from math import log, sqrt

from activation.extract import require
from activation.tables import table
from footprint_atlas import dominance as order
from . import source
from . import RESULTS
from .reporters import METHODS, SAMPLES, TIMES, WIDTHS, read_edges, read_tf

VIEWS = ("count", "both", "individual")
COVERS = ("both", "middle", "either")
TARGETS = ("any", "mean", "pilot")
FAMILY = 24 * (len(TARGETS) + 2 * len(VIEWS) * len(METHODS))


def margin(a, b):
    """Simultaneous one-sided sensitivity, assuming independent molecule rows."""
    return sqrt(0.5 * (1 / a + 1 / b) * log(FAMILY / 0.05))


def tv_upper(u, v, a, b):
    """Forced overlap of complete bins. Denominators refer to ALL eligible rows."""
    overlap = sum(min(b * u[k], a * v[k]) for k in u.keys() & v.keys())
    return 1 - Fraction(overlap, a * b)


def capacities(p, q):
    """Background 1 minus background 2. Optimistic missing values favor the first."""
    a, b = [sum(r[0].values()) for r in (p, q)]
    i, j = [sum(r[2].values()) for r in (p, q)]
    lower, upper = order.bounds(q, p)
    cc = order.contrast(q[2], p[2])
    worst = lower.best()[1]
    best = upper.best()[1]
    any_bound = tv_upper(p[2], q[2], a, b)
    known = cc.best()[1]
    all_known = tv_upper(p[2], q[2], i, j)
    require(
        0 <= worst <= best <= any_bound <= 1 and 0 <= known <= all_known <= any_bound,
        "Incoherent label limits",
    )
    return dict(
        first_n=a,
        second_n=b,
        first_complete=i,
        second_complete=j,
        monotone_low=worst,
        monotone=best,
        arbitrary=any_bound,
        cc_monotone=known,
        cc_arbitrary=all_known,
        slack=margin(a, b),
    )


def add_masks(hist, idx):
    """Union TF with a particular definition of nucleosome overlap at each motif."""
    rows = Counter()
    for data, n in hist.items():
        rows[data[0] | data[idx]] += n
    return rows


def rate(h, rule, n):
    if rule == "mean":
        return Fraction(
            sum(x.bit_count() * v for x, v in h.items()), n * sum(h.values())
        )
    return Fraction(rule.count(h), sum(h.values()))


def endpoints(first, second, rule, n):
    a, b, c = (rate(h, rule, n) for h in first)
    x, y, z = (rate(h, rule, n) for h in second)
    require(0 <= a <= b <= 1 and 0 <= x <= y <= 1, "Incoherent partial scores")
    return a - y, b - x, c - z


def improves(baseline, union, lo, hi):
    """Strictly closer for every raw effect in [lo,hi]. Squared loss difference is affine."""
    return all(abs(union - x) < abs(baseline - x) for x in (lo, hi))


def numeric(record):
    return {k: float(v) if isinstance(v, Fraction) else v for k, v in record.items()}


def run():
    tf = read_tf()
    joint = source.read()
    raw = {k: read_edges(k, (1, 2)) for k in VIEWS}
    limits = []
    gaps = []
    unions = []
    for n, t in product(WIDTHS, TIMES):
        pilot = order.contrast(
            tf[n, t, 2, *SAMPLES[0]], tf[n, t, 1, *SAMPLES[0]]
        ).best()[0]
        rules = dict(any=order.Label(threshold=1), mean="mean", pilot=pilot)
        for s, r in SAMPLES:
            held = (s, r) != SAMPLES[0]
            block = dict(sites=n, minute=t, series=s, rep=r, held=int(held))
            keys = [(n, t, k, s, r) for k in (1, 2)]
            f, g = (tf[k] for k in keys)
            m = margin(sum(f.values()), sum(g.values()))
            per = [
                (add_masks(joint[keys[0]], i), add_masks(joint[keys[1]], i))
                for i in range(1, 4)
            ]
            for method in METHODS:
                prefix = dict(**block, method=method)
                pair = {name: [b[*k, method] for k in keys] for name, b in raw.items()}
                cap = {name: capacities(*pq) for name, pq in pair.items()}
                require(
                    len({(v["first_n"], v["second_n"]) for v in cap.values()}) == 1,
                    "Read sets differ",
                )
                for name, c in cap.items():
                    limits.append(numeric(dict(**prefix, view=name, **c)))
                for target, rule in rules.items():
                    context = dict(**prefix, target=target)
                    a, b = rate(f, rule, n), rate(g, rule, n)
                    d = a - b
                    lo, hi, cc = endpoints(*pair["both"], rule, n)
                    require(
                        hi <= cap["both"]["monotone"]
                        and cc <= cap["both"]["cc_monotone"],
                        "Fixed score surpassed the maximum",
                    )
                    for view, c in cap.items():
                        for family in ("monotone", "arbitrary"):
                            residual = d - c[family]
                            adj = float(residual) - m - c["slack"]
                            gaps.append(
                                numeric(
                                    dict(
                                        **context,
                                        view=view,
                                        family=family,
                                        difference=d,
                                        bound=c[family],
                                        excess=residual,
                                        error_floor=max(Fraction(), residual / 2),
                                        cc_excess=d - c["cc_" + family],
                                        exceeds=int(residual > 0),
                                        lower=adj if held else None,
                                        independent=int(adj > 0) if held else None,
                                    )
                                )
                            )
                    for label, (one, two) in zip(COVERS, per, strict=True):
                        u, v = rate(one, rule, n), rate(two, rule, n)
                        diff = u - v
                        require(
                            a <= u and b <= v and diff == d + (u - a) - (v - b),
                            "Inconsistent decomposition",
                        )
                        unions.append(
                            numeric(
                                dict(
                                    **context,
                                    overlap=label,
                                    tf_1=a,
                                    tf_2=b,
                                    tf_diff=d,
                                    added_1=u - a,
                                    added_2=v - b,
                                    union_1=u,
                                    union_2=v,
                                    union_diff=diff,
                                    raw_low=lo,
                                    raw_high=hi,
                                    raw_complete=cc,
                                    cc_improvement=abs(cc - d) - abs(cc - diff),
                                    closer=int(abs(cc - diff) < abs(cc - d)),
                                    all_closer=int(improves(d, diff, lo, hi)),
                                    all_farther=int(improves(diff, d, lo, hi)),
                                )
                            )
                        )
    require(
        len(limits) == 192
        and len(gaps) == 1152
        and len(unions) == 576
        and FAMILY == 360,
        "Unexpected coverage",
    )
    return dict(raw_limits=limits, bounds=gaps, nucleosomes=unions)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    opts = ap.parse_args()
    outputs = run()
    for k, v in outputs.items():
        table(k, v, opts.write, RESULTS)
    print(
        "Exceeds bound, held, both mappings individually (48), entire designs (8), row sensitivity (48)"
    )
    for target, view, family in product(TARGETS, VIEWS, ("monotone", "arbitrary")):
        q = [
            v
            for v in outputs["bounds"]
            if v["held"]
            and (v["target"], v["view"], v["family"]) == (target, view, family)
        ]
        passes = Counter((v["sites"], v["minute"]) for v in q if v["exceeds"])
        print(
            target,
            view,
            family,
            sum(passes.values()),
            sum(v == 6 for v in passes.values()),
            sum(v["independent"] for v in q),
        )
    print(
        "Closer to complete rows, closer for all completions, farther for all completions, of 48"
    )
    for target, label in product(TARGETS, COVERS):
        q = [
            v
            for v in outputs["nucleosomes"]
            if v["held"] and (v["target"], v["overlap"]) == (target, label)
        ]
        print(
            target,
            label,
            *(sum(v[k] for v in q) for k in ("closer", "all_closer", "all_farther")),
        )


if __name__ == "__main__":
    main()
