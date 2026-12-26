"""Replay fixed labels and aggregate controls with just the Python standard library."""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import fsum
from pathlib import Path
from random import Random
from statistics import fmean, median

from footprint_atlas.patch_bounds import effect, intersection, shuffled, tails
from .tables import OUT, ORDER, data, emit, unpack, require

BUDGET = 7 * 236
OMIT = {"1-30", "6-05", "3-20"}
BASES = ("site", "pair", "short", "long", "flanked", "count", "full")
CONTRASTS = [(a, "site") for a in BASES[1:]] + [
    (a, "pair") for a in ("short", "long", "flanked")
]


def fmt(x):
    return format(float(x), ".11g")


def done(**row):
    return {
        k: fmt(x) if isinstance(x, (Fraction, float)) else x for k, x in row.items()
    }


def group(row):
    return [tuple(unpack(row[k]) for k in ORDER[j : j + 2]) for j in (2, 4)]


def details(row, direction):
    """Three comparisons. First retain complete rows, then forget their linkage."""
    xy = group(row)
    observed = [tuple(x for x, _ in g) for g in xy]
    partial = sum(x.hi - x.lo for g in observed for x in g)
    n = sum(x.n for g in observed for x in g)
    lo, hi = effect(observed, direction)
    f = effect(observed[:1], direction)
    r = effect(observed[1:], direction)
    out = dict(
        n=n,
        unknown=partial,
        lo=lo,
        hi=hi,
        forward_lo=f[0],
        forward_hi=f[1],
        reverse_lo=r[0],
        reverse_hi=r[1],
        both=int(min(f[0], r[0]) > 0),
    )
    x = y = u = v = None
    if row["rule"] not in ("full", "unresolved"):
        by_position = []
        diffs = []
        for pair in xy:
            within = []
            perm = []
            for event, blocks in pair:
                margin = intersection(blocks)
                require(
                    margin.lo <= event.lo <= event.hi <= margin.hi,
                    "Event count infeasible",
                )
                within.append(margin)
                e = shuffled(blocks)
                require(
                    margin.lo - 1e-9
                    <= event.n * e[0]
                    <= event.n * e[1] + 1e-9
                    <= margin.hi + 2e-9,
                    "Shuffled reference outside range",
                )
                perm.append(e)
            by_position.append(within)
            a, b = perm if direction > 0 else reversed(perm)
            diffs.append(
                [(b[0] - a[1]) * abs(direction), (b[1] - a[0]) * abs(direction)]
            )
        x, y = effect(by_position, direction)
        u, v = map(fmean, zip(*diffs, strict=True))
        require(x <= lo <= hi <= y, "Invalid bounds on contrast")
    return dict(**out, site_low=x, site_high=y, shuffle_low=u, shuffle_high=v), observed


def pilot_row(row):
    signal = int(row["signal"])
    sign = (signal > 0) - (signal < 0)
    a, b = [unpack(row[k])[0] for k in ORDER[:2]]
    if row["rule"] != "unresolved":
        require(
            a.lo == a.hi
            and b.lo == b.hi
            and a.n == b.n == 16
            and b.lo - a.lo == signal,
            "Unexpected pilot",
        )
    out, observed = details(row, sign)
    best, worst = tails(observed, sign)
    require(best <= worst, "Tail endpoints reversed")
    lo, hi = Fraction(row["tie_low"]), Fraction(row["tie_high"])
    require(lo <= out["lo"] <= out["hi"] <= hi, "Tied range")
    return dict(
        region=row["region"],
        family=row["family"],
        rule=row["rule"],
        left=row["left"],
        right=row["right"],
        sites=row["sites"],
        placements=row["grid"],
        ties=row["tied"],
        early=abs(signal) / 16,
        sign=sign,
        **out,
        tie_low=lo,
        tie_high=hi,
        best_p=best,
        worst_p=worst,
        adjusted=min(1, worst * BUDGET),
        flag=int(bool(out["both"]) and worst * BUDGET <= Fraction(1, 20)),
    )


def profile_row(row):
    out, _ = details(row, int(row["direction"]))
    return dict(
        panel=row["panel"],
        region=row["region"],
        rank=row["rank"],
        family=row["family"],
        target=row["target"],
        rule=row["rule"],
        left=row["left"],
        right=row["right"],
        forecast=row["score"],
        sign=int(row["direction"]),
        **out,
    )


def average(rows):
    """Equal regions. Strictly positive differences, with every tie left in."""
    require(
        len({r["region"] for r in rows}) == len(rows),
        "Multiple nominations for one region",
    )
    return dict(
        n=len(rows),
        lo=fmean(r["lo"] for r in rows),
        hi=fmean(r["hi"] for r in rows),
        held=sum(r["lo"] > 0 for r in rows),
        either=sum(r["hi"] > 0 for r in rows),
        both=sum(r["both"] for r in rows),
        negative=sum(r["hi"] < 0 for r in rows),
        forced=sum(r["site_low"] > 0 for r in rows if r["site_low"] is not None)
        if any(r["site_low"] is not None for r in rows)
        else None,
    )


def pilot_summary(rows):
    for family in BASES:
        selected = [r for r in rows if r["family"] == family]
        require(len(selected) == 236, "Region count")
        restricted = family != "full"
        yield done(
            family=family,
            early=fmean(r["early"] for r in selected),
            **average(selected),
            multiple=sum(int(r["ties"]) > 1 for r in selected) if restricted else None,
            median_ties=median(int(r["ties"]) for r in selected)
            if restricted
            else None,
            tie_low=fmean(r["tie_low"] for r in selected),
            tie_high=fmean(r["tie_high"] for r in selected),
            tie_positive=sum(r["tie_low"] > 0 for r in selected),
            missing=sum(r["unknown"] for r in selected),
            unresolved=sum(r["rule"] == "unresolved" for r in selected),
            flags=sum(r["flag"] for r in selected),
        )


@lru_cache(maxsize=1)
def draws():
    random = Random(61503)
    return tuple(tuple(random.randrange(18) for _ in range(18)) for _ in range(10000))


def spread(mapping):
    """Descriptive percentile bootstrap. Resample chromosomes, retain per-region weights."""
    groups = defaultdict(list)
    for region, d in mapping.items():
        groups[int(region.split("-")[0])].append(float(d))
    require(len(groups) == 18, "Expected the field chromosomes")
    s = [fsum(v) for _, v in sorted(groups.items())]
    n = [len(v) for _, v in sorted(groups.items())]
    total, count = fsum(s), sum(n)
    deletion = [(total - a) / (count - b) for a, b in zip(s, n, strict=True)]
    b = sorted(fsum(s[j] for j in ix) / sum(n[j] for j in ix) for ix in draws())
    return (
        total / count,
        min(deletion),
        max(deletion),
        (total - max(mapping.values())) / (count - 1),
        b[249],
        b[9749],
    )


def comparisons(rows):
    grid = {
        family: {r["region"]: r for r in rows if r["family"] == family}
        for family in BASES
    }
    for family, baseline in CONTRASTS:
        a, b = grid[family], grid[baseline]
        require(a.keys() == b.keys(), "Unpaired regions")
        low = spread({k: v["lo"] - b[k]["hi"] for k, v in a.items()})
        high = spread({k: v["hi"] - b[k]["lo"] for k, v in a.items()})
        yield done(
            family=family,
            baseline=baseline,
            lo=low[0],
            hi=high[0],
            omit_chr_low=low[1],
            omit_chr_high=high[2],
            omit_largest_low=low[3],
            omit_largest_high=high[3],
            resample_low=low[4],
            resample_high=high[5],
            meets=int(low[0] >= 0.02 and min(low[1], low[4]) > 0),
        )


def profile_summary(rows):
    for sample in ("initial", "additional", "combined", "omit_three"):
        keep = [
            r
            for r in rows
            if r["panel"] == sample
            or sample == "combined"
            or (sample == "omit_three" and r["region"] not in OMIT)
        ]
        for mode in ("independent", "mean"):
            for family in (
                ("site", "short", "long")
                if mode == "independent"
                else ("short", "long")
            ):
                sel = {
                    r["region"]: r
                    for r in keep
                    if r["rank"] == mode
                    and r["family"] == family
                    and r["target"] == "selected"
                }
                mirror = {
                    r["region"]: r
                    for r in keep
                    if r["rank"] == mode
                    and r["family"] == family
                    and r["target"] == "mirror"
                }
                require(
                    sel.keys() == mirror.keys()
                    and len(sel)
                    == {
                        "initial": 44,
                        "additional": 39,
                        "combined": 83,
                        "omit_three": 80,
                    }[sample],
                    "Incomplete mirror set",
                )
                score = [r["lo"] - mirror[k]["hi"] for k, r in sel.items()]
                best = [r["hi"] - mirror[k]["lo"] for k, r in sel.items()]
                yield done(
                    panel=sample,
                    rank=mode,
                    family=family,
                    **average(list(sel.values())),
                    mirror_lo=fmean(r["lo"] for r in mirror.values()),
                    mirror_hi=fmean(r["hi"] for r in mirror.values()),
                    gain_lo=fmean(score),
                    gain_hi=fmean(best),
                    win=sum(x > 0 for x in score),
                    loss=sum(x < 0 for x in best),
                    omit_largest=(fsum(score) - max(score)) / (len(score) - 1),
                )


def replay(directory, write):
    first = [pilot_row(r) for r in data(directory / "nominations.csv.gz")]
    second = [profile_row(r) for r in data(directory / "profiles.csv.gz")]
    require(len(first) == BUDGET and len(second) == 830, "Unexpected sample sizes")
    for path, body in [
        ("field.csv", (done(**r) for r in first)),
        ("summary.csv", pilot_summary(first)),
        ("comparisons.csv", comparisons(first)),
        ("forecast.csv", (done(**r) for r in second)),
        ("locations.csv", profile_summary(second)),
    ]:
        emit(path, body, write, directory)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=OUT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    replay(args.results, args.write)


if __name__ == "__main__":
    main()
