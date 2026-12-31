"""Reconstruct measured series and hide overlaps as specified in PLAN.md."""

import argparse
from fractions import Fraction as F
from itertools import combinations
from math import log
from pathlib import Path
from statistics import fmean

from footprint_atlas import coupling, fixed_marks, thresholds
from patches.tables import emit, require
from reuse.audit import estimate
from .certify import Ledger
from .grid import Point, chain, envelope, free, pair_error

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
SOURCE = ROOT.parent / "swaps" / "results" / "eight_hours.csv"
SAMPLES = ("main1", "main2", "control1", "control2")
RANGES = ("free", "previous", "previous_pad", "pairs", "shared")
FORECASTS = ("independent", "prior_odds", "mean_odds", "motif_odds", "same_dna")


def reconstruct(path=SOURCE):
    table = coupling.table(path)
    panels = {}
    for bg in ("B1", "B2"):
        for block in range(1, 10):
            left = 274 + 37 * (block - 1)
            for sample in SAMPLES:
                versions = []
                for k in range(1, 10):
                    key = (f"{bg}-{k - 1}to{k}", left, left + 21)
                    x, y = table.rows[key][sample]
                    if k == 1:
                        versions.append(x)
                    require(
                        x == versions[-1], "Duplicated sequence has inconsistent counts"
                    )
                    versions.append(y)
                panels[bg, block, sample] = tuple(versions)
    require(
        len(table.rows) == 162
        and all(set(r) == set(SAMPLES) for r in table.rows.values()),
        "Extra comparisons or samples",
    )
    return panels


def point(h, fixed=False):
    a, b, c, d, e, f, g, r, u = thresholds.validated(h)
    if fixed:
        i, j = fixed_marks.budgets(h)
        lo, hi = fixed_marks.joint(h, i, j)
        n = sum(h)
        return Point(F(c + d + f + i, n), F(b + d + r + j, n), F(lo, n), F(hi, n))
    n = a + b + c + d
    require(n > 0, "No jointly readable rows")
    return Point(F(c + d, n), F(b + d, n), F(d, n), F(d, n))


def odds(h):
    a, b, c, d = h[:4]
    return log((2 * a + 1) * (2 * d + 1) / ((2 * b + 1) * (2 * c + 1)))


def dec(v):
    return f"{float(v):.12f}"


def summarize(key, versions, ledger):
    out = {}
    required = {}
    for label, fixed in (("complete", False), ("fixed", True)):
        points = [point(h, fixed) for h in versions]
        cheap = pair_error(points)
        exact = ledger.value(key + "-" + label, points)
        require(exact >= cheap, "Missed two-point restriction")
        if chain([p.rates for p in points]):
            require(cheap == exact, "Extra fit error on a monotone path")
        required[label] = cheap
        out.update(
            {
                label + "_pairs": dec(cheap),
                label + "_shared": dec(exact),
                label + "_extra": int(exact > cheap),
            }
        )
    direct = [
        thresholds.bounds(versions[i], versions[j]).forced
        for i, j in combinations(range(len(versions)), 2)
    ]
    out.update(
        forced_pairs=sum(bool(x) for x in direct),
        worst_forced=dec(max(map(abs, direct))),
    )
    require(
        max(map(abs, direct)) <= 2 * required["fixed"],
        "Missed direct exception",
    )
    return out


def contained(inner, outer):
    return outer[0] <= inner[0] <= inner[1] <= outer[1]


def ranges(key, points, previous, rates, ledger):
    pad, shared = ledger.forecast(key, points, rates)
    intervals = {
        "free": free(*rates),
        "previous": envelope([previous], rates, F(0)),
        "previous_pad": envelope([previous], rates, pad),
        "pairs": envelope(points, rates, pad),
        "shared": shared,
    }
    if chain([rates] + [p.rates for p in points]):
        require(shared == intervals["pairs"], "Extra constraint on a monotone path")
    for i, j in (
        ("previous", "previous_pad"),
        ("previous_pad", "free"),
        ("pairs", "previous_pad"),
        ("shared", "pairs"),
    ):
        require(
            contained(intervals[i], intervals[j]), "Inconsistent prediction intervals"
        )
    return pad, intervals


def forecast(key, training, k, block, rates, ledger):
    """The scorer supplies just two rates. The exact-sequence control is separate."""
    require(k not in training and k - 1 in training, "Check held version")
    pts = {j: point(t) for j, t in training.items()}
    pad, bands = ranges(key, list(pts.values()), pts[k - 1], rates, ledger)
    values = {j: odds(t) for j, t in training.items()}
    same = [v for j, v in values.items() if (j >= block) == (k >= block)]
    x, y = map(float, rates)
    return (
        pad,
        bands,
        dict(
            independent=x * y,
            prior_odds=estimate(x, y, values[k - 1]),
            mean_odds=estimate(x, y, fmean(values.values())),
            motif_odds=estimate(x, y, fmean(same or values.values())),
        ),
        len(same),
    )


def score(name, bands, truth):
    stats = {}
    for label, (lo, hi) in bands.items():
        stats.update(
            {
                label + "_lo": dec(lo),
                label + "_hi": dec(hi),
                label + "_hit": int(lo <= truth <= hi),
            }
        )
    for label, base in (
        ("shared", "pairs"),
        ("pairs", "previous_pad"),
        ("previous", "free"),
    ):
        stats[label + "_tighter"] = int(bands[label] != bands[base])
    return dict(**name, **stats)


def run(ledger):
    panels = reconstruct()
    checks = []
    held = []
    for (bg, block, sample), target in panels.items():
        detail = dict(background=bg, block=block, sample=sample)
        tag = f"{bg}-{block}-{sample}"
        checks.append({**detail, **summarize(tag, target, ledger)})
        train = sample[:-1] + str(3 - int(sample[-1]))
        source = panels[bg, block, train]
        for k in range(1, 10):
            t = point(target[k])
            pool = {j: h for j, h in enumerate(source) if j != k}
            pad, bands, pred, n = forecast(
                f"{tag}-{k}", pool, k, block, t.rates, ledger
            )
            pred["same_dna"] = estimate(float(t.left), float(t.right), odds(source[k]))
            held.append(
                score(
                    dict(
                        **detail,
                        training=train,
                        version=k,
                        where="changed" if block == k else "other",
                        same_state=n,
                        reads=sum(target[k][:4]),
                        left=dec(t.left),
                        right=dec(t.right),
                        observed=dec(t.low),
                        tolerance=dec(pad),
                        **{name: dec(x) for name, x in pred.items()},
                    ),
                    bands,
                    t.low,
                )
            )
    return checks, held


def avg(seq):
    return f"{100 * fmean(seq):.6f}"


def scores(held):
    for where in ("changed", "other"):
        for sample in SAMPLES + ("all",):
            rows = [
                r
                for r in held
                if r["where"] == where and sample in (r["sample"], "all")
            ]
            if not rows:
                continue
            for method in RANGES + FORECASTS:

                def entry(field):
                    return [float(r[method + field]) for r in rows]

                if method in RANGES:
                    lo, hi = entry("_lo"), entry("_hi")
                    pred = [(x + y) / 2 for x, y in zip(lo, hi)]
                    width = avg(y - x for x, y in zip(lo, hi))
                    hits = int(sum(entry("_hit")))
                else:
                    pred = entry("")
                    width = hits = ""
                error = avg(abs(p - float(r["observed"])) for p, r in zip(pred, rows))
                yield dict(
                    where=where,
                    sample=sample,
                    method=method,
                    n=len(rows),
                    mae_pp=error,
                    width_pp=width,
                    hits=hits,
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    ledger = Ledger(OUT, args.refit or args.write, args.write)
    checks, held = run(ledger)
    ledger.finish()
    emit("panels.csv", checks, args.write, OUT)
    emit("hidden.csv.gz", held, args.write, OUT)
    emit("scores.csv", scores(held), args.write, OUT)


if __name__ == "__main__":
    main()
