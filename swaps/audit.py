"""Rebuild local evidence and the primary prediction errors without array libraries."""

from collections import defaultdict
from itertools import combinations
from math import isclose, log
from pathlib import Path
from statistics import fmean
from footprint_atlas.pair_evidence import compare, EVENTS, STAGES
from reuse.audit import CELLS, estimate, verify_tables
from patches.tables import data, require

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
VIEWS = ("gapped", "relaxed", "complete", "unique")


def cells(r):
    """Recover the table with scalar integer operations, independent of Panel."""
    pos = list(map(int, r["positions"].split("|")))
    n = int(r["total"])
    numbers = iter(map(int, r["margins"].split("|")))
    totals = {p: (next(numbers), next(numbers)) for p in pos}
    values = iter(map(int, r["cells"].split("|")))
    for i, j in combinations(pos, 2):
        a, u = totals[i]
        b, v = totals[j]
        mm = next(values)
        if r["view"] in ("complete", "unique"):
            mu, um = a - mm, b - mm
            uu = n - a - b + mm
        else:
            mu, um, uu = next(values), next(values), next(values)
        mx, ux = a - mm - mu, u - um - uu
        xm, xu = b - mm - um, v - mu - uu
        xx = n - a - u - xm - xu
        h = (mm, mu, mx, um, uu, ux, xm, xu, xx)
        require(min(h) >= 0 and sum(h) == n, "Broken margins")
        yield (i, j), h
    require(next(values, None) is None and next(numbers, None) is None, "Unused counts")


def arrangement(r):
    if "series" in r:
        return r["series"], r["minute"]
    g = r["group"]
    if g.startswith("dose"):
        return "dose", g[4:]
    if g.startswith("minute"):
        return "main", g[6:]
    return {
        "pilot": ("pilot", "0"),
        "untreated": ("main", "0"),
        "induced": ("pilot", "1440"),
        "rtetr": ("rtetr", "1440"),
        "label3": ("label", "3.25"),
        "label15": ("label", "15"),
        "label30": ("label", "30"),
    }[g]


def catalog():
    all_runs = {}
    for f in [
        ROOT.parent / "mixtures/time_libraries.csv",
        *(ROOT / k for k in ("libraries.csv", "timepoints.csv", "context.csv")),
    ]:
        for r in data(f):
            tag = (*arrangement(r), r["rep"])
            require(
                tag not in all_runs and r["study"] == "doughty", "Duplicate setting"
            )
            all_runs[tag] = r
    require(
        len(all_runs) == len({r["run"] for r in all_runs.values()}) == 48,
        "Overlapping samples",
    )
    return all_runs


def local():
    here = {}
    prior = verify_tables()
    previous = {
        (s, str(t), str(r), m, str(b), str(n), i, j): h
        for (s, t, r, m, b, n, kind, i, j), h in prior.items()
        if b
    }
    shared = len(previous)
    count = 0
    slots = {(274 + 37 * j, 295 + 37 * j): str(j + 1) for j in range(9)}
    for path in sorted([*OUT.glob("main-*.csv.gz"), *OUT.glob("control-*.csv.gz")]):
        for r in data(path):
            key = tuple(
                r[k] for k in ("series", "minute", "rep", "view", "background", "sites")
            )
            for (i, j), h in cells(r):
                count += 1
                if (*key, i, j) in previous:
                    require(h == previous.pop((*key, i, j)), "Discordant linked counts")
                elif (*key, j, i) in previous:
                    rev = tuple(h[k] for k in (0, 3, 6, 1, 4, 7, 2, 5, 8))
                    require(
                        rev == previous.pop((*key, j, i)), "Discordant reversed counts"
                    )
                slot = slots.get((i, j))
                if slot is not None:
                    here[(*key, slot)] = h
    require(not previous and len(here) == 8640, "Partial historical projection")
    print(
        f"Decoded {count:,} primary pair tables, matching all {shared:,} overlapping tables."
    )
    names = catalog()
    for name in ("timepoints", "additional", "context"):
        for r in data(OUT / (name + ".csv.gz")):
            sample = (*arrangement(r), r["rep"])
            require(r["run"] == names[sample]["run"], "Unexpected run")
            key = (*sample, r["view"], r["background"], r["sites"], r["slot"])
            h = tuple(int(r[c]) for c in CELLS)
            require(min(h) >= 0 and key not in here, "Malformed local counts")
            here[key] = h
    require(len(here) == 34560, "Incomplete measurements")
    return here


def direct(h):
    a, b, c, d, e, f, g, i, j = h
    n = a + b + d + e
    log_ratio = log((2 * a + 1) * (2 * e + 1) / ((2 * b + 1) * (2 * d + 1)))
    return (sum(h), n, d + e, b + e, e, log_ratio)


def fraction(table):
    _, n, x, y, z, t = direct(table)
    return x / n, y / n, z / n, t


def assert_equal(record, name, val):
    require(
        isclose(float(record[name]), val, rel_tol=1e-10, abs_tol=5.01e-10),
        f"{name} differs",
    )


def ledger(h):
    return [h[i] for i in (0, 1, 3, 4, 2, 5, 6, 7, 8)]


def keys(r):
    return tuple(r[k] for k in ("series", "level", "rep", "view", "background", "slot"))


def terms(here, key):
    *head, slot = key
    return (here[(*head, str(int(slot) - 1), slot)], here[(*head, slot, slot)])


def verify_rows(here):
    seen = set()
    for row in data(OUT / "course.csv.gz"):
        key = keys(row)
        require(key not in seen, "Repeated effect")
        seen.add(key)
        x, y = terms(here, key)
        for name, h in (("before", x), ("after", y)):
            for k, v in zip(
                ("total", "readable", "left", "right", "joint", "odds"),
                direct(h),
                strict=True,
            ):
                assert_equal(row, name + "_" + k, v)
        for event, ranges in zip(EVENTS, compare(ledger(x), ledger(y)), strict=True):
            for stage, h in zip(STAGES, ranges, strict=True):
                for side, v in zip(("low", "high"), h, strict=True):
                    assert_equal(row, "_".join((stage, event, side)), float(v))
        a, b, p, u = fraction(x)
        c, d, q, v = fraction(y)
        s, t, r, w, bg, k = key
        m0, m1 = terms(here, (s, t, str(3 - int(r)), w, bg, k))
        lo, hi = direct(m0)[-1], direct(m1)[-1]
        for name, val in dict(
            observed=q - p,
            product=c * d - a * b,
            within=q / c - p / a,
            reverse=q / d - p / b,
            log_odds=v - u,
            separate=d - b,
            frozen=estimate(c, d, u) / c - p / a,
            matched=estimate(c, d, hi) / c - p / a,
            peer_frozen=estimate(c, d, lo) / c - estimate(a, b, lo) / a,
            peer_matched=estimate(c, d, hi) / c - estimate(a, b, lo) / a,
        ).items():
            assert_equal(row, name, val)
    require(len(seen) == 3456, "Missing observations")
    print(
        f"Rechecked all {len(seen):,} local changes, conditioning groups, bounds and forecasts."
    )


def verify_scores(here):
    # Solve each required table by bisection at the target marginal frequencies.
    results = defaultdict(list)
    for s, t, r, view, b, n, k in here:
        if t != "480" or s not in ("main", "control") or n != k:
            continue
        rep = str(3 - int(r))
        peer = str(3 - int(b))
        x, y = terms(here, (s, t, r, view, b, k))

        def odds(bg, j):
            return tuple(direct(h)[-1] for h in terms(here, (s, t, rep, view, bg, j)))

        a, b0, p, _ = fraction(x)
        c, d, q, _ = fraction(y)
        w0, w1 = odds(b, k)
        f, g = odds(peer, k)
        others = [odds(peer, str(j + 1)) for j in range(9)]
        mm, nn = map(fmean, zip(*others, strict=True))
        models = dict(
            independent=[(0, 0)],
            unchanged=[(w0, w0)],
            transfer=[(f, g)],
            pooled=[(mm, nn)],
            update=[(w0, w0 + g - f)],
            average_update=[(w0, w0 + nn - mm)],
            repeat=[(w0, w1)],
            shuffle=others,
        )
        for label, v in models.items():
            vals = [estimate(c, d, l1) - estimate(a, b0, l0) for l0, l1 in v]
            err = [100 * (u - q + p) for u in vals]
            key = s, r, view, b, k, label
            results[key] = (
                q - p,
                fmean(vals),
                fmean(z * z for z in err),
                fmean(map(abs, err)),
            )
    n = len(results)
    for row in data(OUT / "changed.csv.gz"):
        if row["minute"] != "480":
            continue
        key = tuple(
            row[k] for k in ("series", "rep", "view", "background", "slot", "model")
        )
        vals = results.pop(key)
        for k, x in zip(("observed", "predicted", "mse", "mae"), vals, strict=True):
            assert_equal(row, k, x)
    require(not results and n == 2304, "Missing score")
    print(f"Verified {n:,} eight-hour prediction rows independently.")


def main():
    records = local()
    verify_rows(records)
    verify_scores(records)


if __name__ == "__main__":
    main()
