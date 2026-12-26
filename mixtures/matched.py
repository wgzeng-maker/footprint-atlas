"""Independent draws at equal motif-edge patterns, retaining ambiguous calls."""

import argparse
from collections import Counter
from dataclasses import dataclass
from itertools import combinations, product
from math import log

import numpy as np
from activation.extract import require
from activation.tables import table
from exposure import panel_reads
from footprint_atlas import matching
from . import partial, time_reads, time_source
from .select import RESULTS

VIEWS = ("count", "both", "individual")
CUTS = ("two", "one", "three", "mean", "p159", "p164", "p190")
SCALE = np.array([1, 1, 1, 3, 1, 1, 1])
# 12 designs x 3 pattern definitions x 2 time series x 3 pairs x 2 replicates
# x 2 mapping rules x 3 technical checks on the two-mark threshold.
FAMILY = 12 * 3 * 2 * 3 * 2 * 2 * 3
ALPHA = 0.05
FOCUS = "b1_7sites"


def split(x):
    """Tally lower and upper responses without assuming what a missing call means."""
    core = x[:, -3:]
    lo = (core == 0).astype(int)
    hi = (core != 1).astype(int)

    def outcomes(y):
        count = y.sum(axis=1)
        return np.column_stack([count >= 2, count >= 1, count == 3, count, y]).astype(
            int
        )

    return outcomes(lo), outcomes(hi)


def labels(x, view):
    """A run of ? between ones and zeros represents an interval of feasible counts."""
    edges = x[:, :-3]
    if view == "individual":
        return edges
    a, b = edges[:, ::2], edges[:, 1::2]
    pair = np.where((a == 0) | (b == 0), 0, np.where((a == 1) & (b == 1), 1, 2))
    if view == "both":
        return pair
    require(view == "count", "Unknown view")
    low = (pair == 1).sum(1)
    high = (pair != 0).sum(1)
    cols = np.arange(pair.shape[1])
    return np.where(cols < low[:, None], 1, np.where(cols >= high[:, None], 0, 2))


@dataclass
class Cell:
    keys: list
    low: np.ndarray
    high: np.ndarray
    definite: np.ndarray
    full: np.ndarray
    total: int
    dropped: int


def compress(x, w, assigned, view):
    width = labels(x, view)
    require(width.shape[1] > 0, "Missing pattern")
    # Add a zero-frequency wildcard so conversion failures can be included later.
    coded = np.vstack([width, np.full(width.shape[1], 2)])
    values, ids = np.unique(coded, axis=0, return_inverse=True)
    require(ids[-1] == len(values) - 1, "Wildcard order")
    keys = ["".join("01?"[d] for d in r) for r in values]
    lo, hi = split(x)

    def hist(y, keep):
        m = np.zeros((len(keys), len(CUTS), 4), dtype=np.int64)
        np.add.at(m, (ids[:-1, None], np.arange(len(CUTS)), y), w[:, None] * keep)
        return m

    complete = (x != 2).all(axis=1)
    n = int(w.sum())
    require(assigned >= n > 0, "Sample size")
    return Cell(
        keys,
        hist(lo, True),
        hist(hi, True),
        hist(lo, lo == hi),
        hist(lo, complete[:, None]),
        n,
        assigned - n,
    )


def projected(view):
    meta = {
        (r["run"], r["method"], r["background"], r["sites"]): r
        for r in time_reads.stored()
    }
    groups = {}
    for r in partial.stored():
        old = meta[r["run"], r["method"], r["background"], r["sites"]]
        x, w = partial.decode(r, old)
        k = (
            r["series"],
            int(r["rep"]),
            r["method"],
            int(r["background"]),
            int(r["sites"]),
            int(r["minute"]),
        )
        require(k not in groups, "Repeated raw library")
        if k[4]:
            groups[k] = compress(x, w, int(r["assigned"]), view)
        else:
            a, b = split(x)
            n = sum(w)
            groups[k] = (w @ a / (n * SCALE), w @ b / (n * SCALE))
    require(len(groups) == 360, "Expected 360 groups")
    return groups


def pair_ids(a, b):
    sure, optional, same = [], [], []
    for i, j, force in matching.compatible(a.keys, b.keys):
        if force:
            sure.append((i, j))
        else:
            optional.append((i, j))
        if a.keys[i] == b.keys[j]:
            same.append((i, j))
    return [np.array(v, dtype=int).reshape(-1, 2).T for v in (sure, optional, same)]


def ratio(num, den):
    return float(num / den) if den else None


def exact(a, b, names, ids):
    """Agreement, support and changes for all unambiguous response definitions."""
    sa = a.sum(axis=2)
    sb = b.sum(axis=2)
    ta = a @ np.arange(4)
    tb = b @ np.arange(4)
    i, j = ids
    wl = sa[i] * sb[j]
    dy = sa[i] * tb[j] - sb[j] * ta[i]
    for v, scale in enumerate(SCALE):
        w = wl[:, v]
        excess = dy[:, v]
        size = int(w.sum())
        top = int(w.max(initial=0))
        remain = w < top
        u = int(sa[:, v].sum())
        z = int(sb[:, v].sum())
        # The weights are counts of pairs, never numbers of independent observations.
        yield dict(
            early_n=u,
            late_n=z,
            pairs=size,
            prob=ratio(size, u * z),
            states=int((w > 0).sum()),
            effective=ratio(size * size, sum(int(t) ** 2 for t in w)),
            early_covered=ratio(int(sa[i, v][w > 0].sum()), u),
            late_covered=ratio(int(sb[j, v][w > 0].sum()), z),
            dominant=names[i[int(w.argmax())]] if size else None,
            ties=int((w == top).sum()) if size else 0,
            largest=ratio(top, size),
            effect=ratio(excess.sum(), size * scale),
            without=ratio(excess[remain].sum(), int(w[remain].sum()) * scale),
        )


def combine(a, b, ids):
    """Cross counts for each ordinal endpoint. Counts are exact at these depths."""
    i, j = ids
    # Chunk globally compatible groups to avoid large intermediates on sparse views.
    sums = np.zeros((len(CUTS), 4, 4), dtype=np.int64)
    for start in range(0, len(i), 16384):
        z = slice(start, start + 16384)
        sums += np.einsum("mhi,mhj->hij", a[i[z]], b[j[z]])
    return sums


def adverse(a, b, sure, possible, *, upper):
    first = a.low if upper else a.high
    second = b.high if upper else b.low
    fixed = combine(first, second, sure)
    extra = combine(first, second, possible)
    # Failed-conversion observations are unconstrained on both pattern and response.
    fail_a = np.zeros((len(CUTS), 4), dtype=np.int64)
    fail_b = np.zeros_like(fail_a)
    fail_a[np.arange(len(CUTS)), 0 if upper else SCALE] = a.dropped
    fail_b[np.arange(len(CUTS)), SCALE if upper else 0] = b.dropped
    more = (
        fail_a[:, :, None] * (second.sum(0) + fail_b)[:, None, :]
        + first.sum(0)[:, :, None] * fail_b[:, None, :]
    )
    for scale, c, d, e in zip(SCALE, fixed, extra, more, strict=True):

        def scores(mx):
            return Counter(
                {shift: int(np.trace(mx, offset=shift)) for shift in range(-3, 4)}
            )

        f, g, h = map(scores, (c, d, e))

        def endpoint(other):
            return (
                float(matching.endpoint(f, other, upper=upper) / scale)
                if f.total()
                else None
            )

        yield f, g, h, endpoint(g), endpoint(g + h)


def comparison(a, b):
    sure, maybe, same = pair_ids(a, b)
    rows = []
    for v, (complete, unique, visible, lower, upper) in enumerate(
        zip(
            exact(a.full, b.full, a.keys, sure),
            exact(a.definite, b.definite, a.keys, sure),
            exact(a.definite, b.definite, a.keys, same),
            adverse(a, b, sure, maybe, upper=False),
            adverse(a, b, sure, maybe, upper=True),
            strict=True,
        )
    ):
        fixed, optional, fail, low, assigned_low = lower
        high, assigned_high = upper[-2:]
        required = fixed.total()
        possible = required + optional.total()
        require(
            complete["pairs"]
            <= unique["pairs"]
            <= required
            <= possible
            <= a.total * b.total,
            "Pair bounds",
        )
        if required:
            require(
                -1 <= assigned_low <= low <= high <= assigned_high <= 1, "Invalid range"
            )
        rows.append(
            dict(
                complete,
                unique_pairs=unique["pairs"],
                unique=unique["effect"],
                mask_pairs=visible["pairs"],
                mask=visible["effect"],
                forced_pairs=required,
                possible_pairs=possible,
                forced=required / (a.total * b.total),
                possible=possible / (a.total * b.total),
                lower=low,
                upper=high,
                assigned_lower=assigned_low,
                assigned_upper=assigned_high,
            )
        )
        if v == 0:
            i, j = sure
            # Outcome 1 at the early harvest and 0 at the late one is a loss.
            wins = int(a.full[i, v, 0] @ b.full[j, v, 1])
            losses = int(a.full[i, v, 1] @ b.full[j, v, 0])
            n, m = complete["early_n"], complete["late_n"]
            values = dict(
                complete_wins=wins,
                complete_losses=losses,
                wins=fixed[1],
                losses=fixed[-1] + optional[-1],
                uncalled_losses=fail[-1],
                log_complete=matching.log_evidence(wins, losses, n, m)
                if n and m
                else None,
                log_lower=matching.log_evidence(
                    fixed[1], fixed[-1] + optional[-1], a.total, b.total
                ),
                log_tenth=matching.log_evidence(
                    fixed[1], fixed[-1] + optional[-1], a.total, b.total, depth=0.1
                ),
                log_assigned=matching.log_evidence(
                    fixed[1],
                    fixed[-1] + optional[-1] + fail[-1],
                    a.total + a.dropped,
                    b.total + b.dropped,
                ),
            )
    return rows, values


def example(a, b):
    def collapse(c):
        d = Counter()
        for i, k in enumerate(c.keys):
            n = sum(c.low[i, 0])
            low = c.low[i, 0, 1]
            high = c.high[i, 0, 1]
            d[k, "0"] = int(n - high)
            d[k, "1"] = int(low)
            d[k, "?"] = int(high - low)
        return d

    x, y = collapse(a), collapse(b)
    return [
        dict(pattern=k, outcome=yn, early=x[k, yn], late=y[k, yn])
        for k, yn in sorted(x.keys() | y.keys())
        if x[k, yn] + y[k, yn]
    ]


def panels():
    primary, sensitivity, model = [], [], []
    for view in VIEWS:
        d = projected(view)
        for s, times in time_source.LEVELS.items():
            for rep, method, b, k, (t, u) in product(
                (1, 2), panel_reads.RULES, range(3), range(5, 9), combinations(times, 2)
            ):

                def get(sites, minute):
                    return d[s, rep, method, b, sites, minute]

                a, z = get(k, t), get(k, u)
                q, r = get(0, t), get(0, u)
                rows, detail = comparison(a, z)
                tags = dict(
                    series=s,
                    design=f"b{b}_{k}sites",
                    rep=rep,
                    method=method,
                    early=t,
                    late=u,
                    view=view,
                )
                for h, rec in enumerate(rows):
                    adj = float(r[1][h] - q[0][h])
                    bottom = rec["lower"] - adj if rec["lower"] is not None else None
                    if h == 0:
                        primary.append(
                            dict(
                                tags,
                                converted_early=a.total,
                                converted_late=z.total,
                                assigned_early=a.total + a.dropped,
                                assigned_late=z.total + z.dropped,
                                **rec,
                                **detail,
                                zero_lo=float(r[0][h] - q[1][h]),
                                zero_hi=adj,
                                adjusted_lower=bottom,
                                technical=int(
                                    detail["log_lower"] > log(FAMILY / ALPHA)
                                ),
                            )
                        )
                    else:
                        sensitivity.append(
                            dict(
                                tags,
                                cut=CUTS[h],
                                effect=rec["effect"],
                                unique=rec["unique"],
                                lower=rec["lower"],
                                upper=rec["upper"],
                                adjusted_lower=bottom,
                            )
                        )
                if (
                    view == "both"
                    and s == "main"
                    and tags["design"] == FOCUS
                    and rep == 2
                    and method == "gapped"
                    and t == 120
                    and u == 2880
                ):
                    model = example(a, z)
    require(
        len(primary) == 864 and len(sensitivity) == 5184 and model, "Full matching grid"
    )
    return primary, sensitivity, model


def decide(primary):
    for s, times in time_source.LEVELS.items():
        for view in VIEWS:
            grid = [
                r
                for r in primary
                if r["series"] == s
                and r["view"] == view
                and r["early"] == 120
                and r["late"] == times[-1]
            ]
            focal = [r for r in grid if r["design"] == FOCUS]
            require(len(focal) == 4 and len(grid) == 48, "Replicates")

            def bottom(k):
                vals = [r[k] for r in focal]
                return min(vals) if None not in vals else None

            def ok(v):
                return v is not None and v > 0

            yield dict(
                series=s,
                view=view,
                min_complete=bottom("effect"),
                min_robust=bottom("lower"),
                min_adjusted=bottom("adjusted_lower"),
                min_without=bottom("without"),
                min_assigned=bottom("assigned_lower"),
                min_log_e=bottom("log_lower"),
                min_effective=bottom("effective"),
                max_single=max(r["largest"] for r in focal),
                robust=int(
                    all(
                        ok(r["lower"])
                        and r["effect"] is not None
                        and r["effect"] > 0.02
                        for r in focal
                    )
                ),
                adjusted=int(all(ok(r["adjusted_lower"]) for r in focal)),
                signs=sum(ok(r["effect"]) for r in grid),
                guarantees=sum(ok(r["lower"]) for r in grid),
                independent=sum(r["technical"] for r in grid),
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    primary, extra, model = panels()
    decisions = list(decide(primary))
    for k, data in (
        ("matched", primary),
        ("matched_other", extra),
        ("matched_example", model),
        ("matched_decision", decisions),
    ):
        table(k, data, args.write, directory=RESULTS)
    print(f"Technical log threshold {log(FAMILY / ALPHA):.4f}")
    for r in decisions:
        print(
            r["series"],
            r["view"],
            "complete",
            r["min_complete"],
            "adverse",
            r["min_robust"],
            "adjusted",
            r["min_adjusted"],
        )


if __name__ == "__main__":
    main()
