"""Rebuild exact held checks and compare nomination rules on measured human molecules."""

import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from math import comb, isfinite
from pathlib import Path

import numpy as np
from activation.tables import table
from footprint_atlas.core import check
from footprint_atlas import resolution as test
from .selection import BANDS, RULES, rank

BASE = Path(__file__).resolve().with_name("results")
SIDES = ("forward", "reverse")
N = 236
LEVEL = Fraction(1, 20 * N * len(RULES))
SEED = 962671


def read(stem):
    with (BASE / (stem + ".csv")).open(newline="", encoding="ascii") as f:
        return list(csv.DictReader(f))


def decode(row, label):
    return tuple(
        tuple(int(v) for v in row[label + "_" + s].split("|")) for s in ("ref", "alt")
    )


def analyze(row):
    a, b = decode(row, "pilot")
    check(
        sum(a) == sum(b) == 16 and min(*a, *b) >= 0 and len(a) == len(b) == 8,
        "Wrong pilot",
    )
    x, direction = rank(a, b)
    sizes = [decode(row, t) for t in SIDES]
    check(all(len(h) == 8 for r in sizes for h in r), "Wrong held cells")
    data = test.analyze(sizes)
    strata = [test.orient(test.law(*s), direction) for s in sizes]
    t = test.orient(data.distribution, direction)
    u = test.combine(strata)
    check(t.start == u.start and t.tail(1) == u.tail(1), "Directional law differs")
    p = t.tail(1)
    best = t.endpoint(1)
    record = dict(
        region=row["region"],
        band=row["band"],
        rule=row["rule"],
        score=x * direction / 1.0e9,
        direction=direction,
        smallest_word=min(i + j for i, j in zip(a, b, strict=True)),
        pilot_variable=int(test.analyze([(a, b)]).possible > 1),
        depth=int(data.floor <= LEVEL),
        variable=int(data.possible > 1),
        possible=data.possible,
        nominal=int(best <= Fraction(1, 20)),
        attainable=int(best <= LEVEL),
        both=int(all(z.mean_shift < 0 for z in strata)),
        aligned=int(t.mean_shift < 0),
        passes=int(p <= LEVEL),
        p=format(float(p), ".15g"),
        minimum=format(float(best), ".15g"),
        depth_minimum=format(float(data.floor), ".15g"),
    )
    return record, (t, *strata)


def measures(tests):
    z = test.combine(tests)
    p = z.tail(1)
    lo, hi = test.interval(z)
    return dict(
        aligned_excess=float(-z.mean_shift),
        p=format(float(p), ".15g"),
        passed=int(p <= Fraction(1, 20 * len(RULES))),
        log_lower=lo if isfinite(lo) else "-inf",
        log_upper=hi if isfinite(hi) else "inf",
    )


def chrom(k):
    return int(k.split("-")[0])


def paired(data, places, field):
    blocks = Counter()
    base = Counter()
    scores = Counter()
    overlap = 0
    keys = list(places["peak"])
    for key in keys:
        v = tuple(data[r][key][field] for r in ("peak", "balanced"))
        overlap += int(places["peak"][key] == places["balanced"][key])
        scores[v] += 1
        blocks[chrom(key)] += v[1] - v[0]
        base[chrom(key)] += 1
    count = np.array([base[k] for k in sorted(base)], int)
    gains = np.array([blocks[k] for k in sorted(base)], int)
    check(len(base) == 18 and sum(count) == N, "Wrong clusters")
    draws = np.random.default_rng(SEED).integers(len(base), size=(10000, len(base)))
    lower, upper = np.quantile(
        gains[draws].sum(1) / count[draws].sum(1), (0.025, 0.975)
    )
    after = (gains.sum() - gains) / (count.sum() - count)
    return dict(
        metric=field,
        n=N,
        same=overlap,
        neither=scores[0, 0],
        peak_only=scores[1, 0],
        balanced_only=scores[0, 1],
        both=scores[1, 1],
        gain=float(gains.sum() / N),
        low=float(lower),
        high=float(upper),
        drop_min=float(min(after)),
        drop_max=float(max(after)),
        stable=int(lower > 0 and min(after) > 0 and gains.sum() > 0),
    )


def inventory():
    grid = read("human_grid")
    by = defaultdict(dict)
    for row in grid:
        b = row["band"]
        k = row["region"]
        t, p, v = (int(row[j]) for j in ("triples", "populated", "variable"))
        check(0 <= v <= p <= t and b in BANDS and k not in by[b], "Grid mismatch")
        by[b][k] = row
    keys = by["spaced"]
    check(len(keys) == N and set(keys) == set(by["nearby"]), "Grid size")
    check(
        sum(int(r["reads"]) for r in keys.values()) == 28445
        and sum(int(r["sites"]) for r in keys.values()) == 119911,
        "Read inventory",
    )
    for k in keys:
        check(
            sum(int(by[b][k]["triples"]) for b in BANDS)
            == comb(int(keys[k]["sites"]), 3),
            "Incomplete triple sweep",
        )
    check(sum(int(t["triples"]) for t in grid) == 5508814579, "Grid size")
    return by


def run():
    grid = inventory()
    raw = read("human_choices")
    local = []
    summary = []
    comparison = []
    influence = []
    for band in BANDS:
        data = {r: {} for r in RULES}
        tests = {r: {} for r in RULES}
        places = {r: {} for r in RULES}
        for row in raw:
            if row["band"] != band:
                continue
            key, rule = row["region"], row["rule"]
            p = tuple(int(row[name]) for name in ("left", "middle", "right"))
            check(
                key in grid[band] and rule in RULES and key not in data[rule],
                "Unexpected region",
            )
            check(
                sorted(set(p)) == list(p)
                and all(-512 <= x <= 511 and abs(x) > 32 for x in p),
                "Offsets",
            )
            check((min(np.diff(p)) >= 50) == (band == "spaced"), "Band")
            rec, z = analyze(row)
            data[rule][key] = rec
            tests[rule][key] = z
            places[rule][key] = p
            local.append(rec)

        fields = (
            "pilot_variable",
            "depth",
            "variable",
            "nominal",
            "attainable",
            "both",
            "aligned",
            "passes",
        )
        for key, g in grid[band].items():
            for rule in RULES:
                if key not in data[rule]:
                    check(int(g["triples"]) == 0, "Omitted selection")
                    data[rule][key] = dict.fromkeys(fields, 0) | dict(direction=0)
                    tests[rule][key] = (test.Law(0, (1,)),) * 3
                    places[rule][key] = None
            if int(g["triples"]):
                a, b, c = (data[r][key] for r in RULES)
                check(
                    a["smallest_word"] <= b["smallest_word"] >= c["smallest_word"]
                    and abs(a["score"]) >= max(abs(b["score"]), abs(c["score"])),
                    "Pilot choice order",
                )
                check(
                    (b["smallest_word"] > 0) == (int(g["populated"]) > 0),
                    "All words check",
                )

        for rule in RULES:
            t = tests[rule]
            index = dict(band=band, rule=rule)
            values = dict(
                n=N,
                selected=sum(v is not None for v in places[rule].values()),
                directions=sum(z["direction"] != 0 for z in data[rule].values()),
                **{j: sum(v[j] for v in data[rule].values()) for j in fields},
            )
            for i, which in enumerate(("all", *SIDES)):
                summary.append(
                    dict(
                        **index,
                        orientation=which,
                        **{
                            key: (v if i == 0 or key not in fields else None)
                            for key, v in values.items()
                        },
                        **measures([v[i] for v in t.values()]),
                    )
                )
            for k in sorted({chrom(tag) for tag in t}):
                keep = [v[0] for tag, v in t.items() if chrom(tag) != k]
                influence.append(
                    dict(**index, omitted=k, remaining=len(keep), **measures(keep))
                )
        for key in ("attainable", "variable", "nominal", "both", "aligned"):
            comparison.append(dict(band=band, **paired(data, places, key)))
    check(len(raw) == len(local), "Unknown distance label")
    return dict(
        human_local=local,
        human_summary=summary,
        human_paired=comparison,
        human_omit=influence,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = run()
    for stem, rows in result.items():
        table(stem, rows, args.write, BASE)
    for r in result["human_summary"]:
        if r["orientation"] == "all":
            print(
                r["band"],
                r["rule"],
                r["variable"],
                "variable,",
                r["attainable"],
                "attainable,",
                r["passes"],
                "passed. Aggregate tail",
                r["p"],
            )
    print(result["human_paired"][0])


if __name__ == "__main__":
    main()
