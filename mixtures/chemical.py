"""Compare direct core marking and motif-edge profiles at different harvests."""

import argparse
from functools import lru_cache
from itertools import combinations, product
from statistics import fmean
import numpy as np
from activation.extract import require
from activation.tables import table
from exposure import panel_reads, panel
from footprint_atlas import mixture
from . import time_reads, time_source
from .select import RESULTS


def unpack(r):
    bg, n = int(r["background"]), int(r["sites"])
    core = np.array(r["core"].split("|"), int)
    actual = n if 5 <= n <= 8 else 0
    items = [code.split(".") for code in r["patterns"].split("|") if code]
    k = np.array([int(c, 16) for c, v in items], int)
    h = np.array([int(v) for c, v in items], int)
    require(
        (np.diff(k) > 0).all()
        and (h > 0).all()
        and (k >= 0).all()
        and (k < 4 * (1 << (2 * actual))).all()
        and core.shape == (4,)
        and (core >= 0).all()
        and (np.bincount(k % 4, weights=h, minlength=4) <= core).all()
        and int(r["assigned"])
        >= int(r["converted"])
        >= core.sum()
        >= h.sum()
        == int(r["joint"])
        > 0,
        f"Missing or invalid calls on b{bg} with {n} sites",
    )
    return core, k // 4, k % 4, h


def load():
    data = {}
    metadata = {r["run"]: r for r in time_source.libraries()}
    for r in time_reads.stored():
        lib = metadata[r["run"]]
        require(
            all(lib[x] == r[x] for x in ("series", "minute", "rep")), "Run mismatch"
        )
        key = (
            r["series"],
            int(r["rep"]),
            r["method"],
            int(r["background"]),
            int(r["sites"]),
            int(r["minute"]),
        )
        require(key not in data, "Repeated comparison")
        data[key] = (r, *unpack(r))
    expected = {
        (s, i, m, b, n, t)
        for s, times in time_source.LEVELS.items()
        for i, m, (b, n), t in product((1, 2), panel_reads.RULES, panel.DESIGNS, times)
    }
    require(data.keys() == expected, "Incomplete raw read data")
    return data


@lru_cache(maxsize=4)
def compress(n):
    v = np.arange(1 << (2 * n))
    out = np.zeros(len(v), int)
    for i in range(n):
        out |= (((v >> (2 * i)) & 3) == 3).astype(int) << i
    return out


def core_contrasts(data):
    for s, times in time_source.LEVELS.items():
        for i, m, (bg, n), (early, late), k in product(
            (1, 2), panel_reads.RULES, panel.DESIGNS, combinations(times, 2), (1, 2, 3)
        ):
            first = []
            for v, t in product((n, 0), (early, late)):
                r, core, *_ = data[s, i, m, bg, v, t]
                high = core[k:].sum()
                neutral = int(r["neutral_short"]) + int(r["neutral_long"])
                residual = int(r["residual_short"]) + int(r["residual_long"])
                first.append(
                    (
                        float(high / core.sum()),
                        residual / neutral,
                        int(core.sum()),
                        int(r["assigned"]),
                    )
                )
            a, b, c, d = first
            yield dict(
                series=s,
                rep=i,
                method=m,
                design=f"b{bg}_{n}sites",
                early=early,
                late=late,
                cut=k,
                early_rows=a[2],
                late_rows=b[2],
                early_recovery=a[2] / a[3],
                late_recovery=b[2] / b[3],
                early_high=a[0],
                late_high=b[0],
                change=b[0] - a[0],
                zero_early=c[0],
                zero_late=d[0],
                zero_change=d[0] - c[0],
                adjusted=b[0] - a[0] - d[0] + c[0],
                residual=b[1] - a[1],
                residual_zero=d[1] - c[1],
                residual_adjusted=b[1] - a[1] - d[1] + c[1],
            )


def pair_stats(a, b, x, y):
    """Early pattern sizes, late pattern sizes, and their high-core counts."""
    rows = [
        (int(j), float(w / j) if j else None, int(i), float(v / i) if i else None)
        for i, j, v, w in zip(a, b, x, y, strict=True)
    ]
    stats = mixture.compare(rows, 10)
    late = stats["first"]
    early = stats["second"]
    score = 0.5 + (late - early) / 2
    best = 1 - stats["shared"] / 2
    return dict(
        core=score,
        edges=best,
        advantage=score - best,
        first=int(a.sum()),
        second=int(b.sum()),
        early_high=early,
        late_high=late,
        shared=stats["shared"],
        within=stats["within"],
        unmatched=stats["unmatched"],
        sparse=stats["sparse"],
        within_lo=stats["within_lo"],
        within_hi=stats["within_hi"],
        standardized=stats["within"] / stats["shared"] if stats["shared"] else None,
        max_late=stats["first_hi"],
    )


def lower(a, b, x, y, early_n, late_n):
    """Permit all omitted rows to receive arbitrary edge and core labels."""
    require(early_n >= a.sum() > 0 and late_n >= b.sum() > 0, "Omitted count")
    # The complete rows alone guarantee this much overlap with the full denominator.
    overlap = np.minimum(a / early_n, b / late_n).sum()
    late_low = y.sum() / late_n
    early_high = (x.sum() + early_n - a.sum()) / early_n
    return float((late_low - early_high + overlap - 1) / 2)


def raw_contrasts(data):
    for s, times in time_source.LEVELS.items():
        for rep, m, bg, n, (early, late) in product(
            (1, 2), panel_reads.RULES, range(3), range(5, 9), combinations(times, 2)
        ):
            tables = [data[s, rep, m, bg, n, t] for t in (early, late)]
            for view in ("both", "individual"):
                ids = {
                    t: (compress(n)[cells] if view == "both" else cells)
                    for t, (r, _, cells, c, h) in zip(
                        (early, late), tables, strict=True
                    )
                }
                states, code = np.unique(
                    np.concatenate(list(ids.values())), return_inverse=True
                )
                codes = np.split(code, [len(ids[early])])

                def masses(k):
                    return [
                        np.bincount(
                            ind, weights=h * (c >= k), minlength=len(states)
                        ).astype(int)
                        for ind, (r, _, cells, c, h) in zip(codes, tables, strict=True)
                    ]

                a, b = masses(0)
                for k in (1, 2, 3):
                    x, y = masses(k)
                    stats = pair_stats(a, b, x, y)
                    bounds = {
                        q + "_lower": lower(a, b, x, y, *(int(t[0][q]) for t in tables))
                        for q in ("converted", "assigned")
                    }
                    require(
                        bounds["assigned_lower"]
                        <= bounds["converted_lower"] + 1e-9
                        <= stats["advantage"] + 2e-9,
                        "Invalid missingness bounds",
                    )
                    yield dict(
                        series=s,
                        rep=rep,
                        method=m,
                        design=f"b{bg}_{n}sites",
                        early=early,
                        late=late,
                        cut=k,
                        view=view,
                        occupied=len(states),
                        **stats,
                        **bounds,
                    )


def decisions(core, patterns):
    for s, times in time_source.LEVELS.items():
        for view, k in product(("both", "individual"), (1, 2, 3)):

            def selected(group):
                return [
                    r
                    for r in group
                    if r["series"] == s
                    and r["early"] == 120
                    and r["late"] == times[-1]
                    and r["cut"] == k
                    and r.get("view", view) == view
                    and 5 <= int(r["design"][3]) <= 8
                ]

            a, b = selected(core), selected(patterns)

            def focus(items):
                return [r for r in items if r["design"] == "b1_7sites"]

            require(
                len(a) == len(b) == 48 and len(focus(a)) == len(focus(b)) == 4,
                "Focal comparison",
            )
            shift = min(r["adjusted"] for r in focus(a))
            gap = min(r["advantage"] for r in focus(b))
            supported = min(r["converted_lower"] for r in focus(b))
            yield dict(
                series=s,
                view=view,
                cut=k,
                adjusted=shift,
                min_gap=gap,
                min_bound=supported,
                sparse_low=min(r["within_lo"] for r in focus(b)),
                worst_assigned=min(r["assigned_lower"] for r in focus(b)),
                core_pass=int(shift > 0.05),
                balance_pass=int(gap > 0.02 and supported > 0),
                n_comparisons=len(a),
                positive_shifts=sum(r["adjusted"] > 0 for r in a),
                positive_gaps=sum(r["advantage"] > 0 for r in b),
                avg_shift=fmean(r["adjusted"] for r in a),
                avg_gap=fmean(r["advantage"] for r in b),
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = load()
    core = list(core_contrasts(data))
    pairs = list(raw_contrasts(data))
    outcome = list(decisions(core, pairs))
    for k, v in (
        ("time_core", core),
        ("time_edges", pairs),
        ("time_decision", outcome),
    ):
        table(k, v, args.write, directory=RESULTS)
    for r in outcome:
        if r["cut"] == 2:
            print(
                f"{r['series']:7}  {r['view']:10}   minimum adjusted shift {r['adjusted']:+.2%}   gap {r['min_gap']:+.2%}   with gaps {r['min_bound']:+.2%}"
            )


if __name__ == "__main__":
    main()
