"""Count distinct edits, positions, motif locations and outcomes for frozen readouts."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from statistics import mean

from triage.direct import extras, unpack
from triage.flags import data, emit, require
from .side_scores import success
from .study import OUT

METHODS = ("pairs", "sites", "reference", "shared")


def coordinates(row):
    return tuple(int(row[k]) for k in ("left", "middle", "right"))


def vote(calls):
    a, b, c = calls
    return int(a == b) - int(b == c)


def sample(cols, coords, n):
    return tuple(tuple(cols[k] >> j & 1 for k in coords) for j in range(n))


def check(row, more):
    """Recount from raw calls without relying on agreement summaries."""
    window, variant = row["edit"].split("-")
    d, n = int(row["direction"]), int(row["n"])
    p = coordinates(row)
    require(
        d in (1, -1)
        and n > 0
        and n % 2 == 0
        and p[0] < p[1] < p[2]
        and min(abs(x - int(variant[1:-1])) for x in p) > 5,
        "Invalid nomination",
    )
    require(n == min(more[window, t][0] for t in ("WT", variant)), "Not matched depth")
    weakest = n
    for field, tag, sign in (("wt", "WT", -d), ("alt", variant, d)):
        records = sample(more[window, tag][1], p, n)
        for i, half in enumerate((records[: n // 2], records[n // 2 :]), 1):
            v = sign * sum(map(vote, half))
            require(v == int(row[field + str(i)]), "Mismatch on raw extra rows")
            weakest = min(weakest, v)
    require((weakest * 20 >= n) == success(row, 10), "10-point outcome mismatch")


def rate(v):
    return f"{float(100 * v):.6f}"


def summarize(groups, priors):
    source = groups["pairs"]
    regions = sorted({e[:3] for e in source})
    for method, items in groups.items():
        require(
            len(items) == 101 and items.keys() == source.keys(), "Unequal comparisons"
        )
        for region in ("all", *regions):
            tested = sorted(e for e in items if region in ("all", e[:3]))
            winners = [e for e in tested if success(items[e], 10)]
            n = Counter(e[:3] for e in tested)
            p = Counter(e[:3] for e in tested if success(source[e], 10))
            c = Counter(e[:3] for e in winners)
            supported = [e for e in winners if priors[e]["prior"] == "1"]
            tt = [items[e] for e in winners]
            yield dict(
                method=method,
                region=region,
                tested=len(tested),
                edits=len(winners),
                bases=len({(e[:3], e[5:-1]) for e in winners}),
                trios=len(
                    {(t["edit"][:3], coordinates(t), t["direction"]) for t in tt}
                ),
                middles=len({(e[:3], items[e]["middle"]) for e in winners}),
                regions=len(c),
                prior=len(supported),
                placements=len(
                    {
                        (e[:3], priors[e]["motif_start"], priors[e]["strand"])
                        for e in supported
                    }
                ),
                tested_regions=len(n),
                region_percent=rate(mean(F(c[w], n[w]) for w in n)),
                pair_wins=sum(p[w] > c[w] for w in n),
                ties=sum(p[w] == c[w] for w in n),
                other_wins=sum(c[w] > p[w] for w in n),
            )


def copies(groups, priors, more):
    """Group only within one method, region, trio and sign. No row exports."""
    for method, items in groups.items():
        cohorts = defaultdict(list)
        for edit, row in items.items():
            if success(row, 10):
                cohorts[edit[:3], coordinates(row), int(row["direction"])].append(edit)
        for (window, coords, d), names in sorted(cohorts.items()):
            names = sorted(names)
            tags = [k.split("-")[1] for k in names]
            n = min(int(items[e]["n"]) for e in names)
            cols = [more[window, k][1] for k in tags]
            grid = tuple(sorted(cols[0]))
            require(
                all(tuple(sorted(g)) == grid for g in cols), "Unexpected grid change"
            )
            retained = tuple(
                k for k in grid if min(abs(k - int(t[1:-1])) for t in tags) > 5
            )
            mask = (1 << n) - 1
            raw = [tuple(g[k] & mask for k in grid) for g in cols]
            common = [tuple(g[k] & mask for k in retained) for g in cols]
            called = [sample(g, coords, n) for g in cols]
            hist = [tuple(sorted(Counter(x).items())) for x in called]
            votes = [tuple(map(vote, x)) for x in called]
            # The distance between two triples counts rows where any of the three calls differ.
            distances = [
                sum(x != y for x, y in zip(a, b, strict=True))
                for a, b in combinations(called, 2)
            ]
            common_distances = [
                sum((x ^ y).bit_count() for x, y in zip(a, b, strict=True))
                for a, b in combinations(common, 2)
            ]
            eligible = [priors[e] for e in names if priors[e]["prior"] == "1"]
            yield dict(
                method=method,
                window=window,
                left=coords[0],
                middle=coords[1],
                right=coords[2],
                expected_edited=d,
                members="|".join(names),
                edits=len(names),
                bases=len({t[1:-1] for t in tags}),
                depth=n,
                grid=len(grid),
                shared_after_guards=len(retained),
                prior=len(eligible),
                placements="|".join(
                    sorted({p["motif_start"] + p["strand"] for p in eligible})
                ),
                distinct_net=len(set(map(sum, votes))),
                distinct_votes=len(set(votes)),
                distinct_trio_tables=len(set(hist)),
                distinct_trio_rows=len(set(called)),
                distinct_shared_grids=len(set(common)),
                distinct_full_grids=len(set(raw)),
                min_different_rows=min(distances, default=""),
                max_different_rows=max(distances, default=""),
                min_different_calls=min(common_distances, default=""),
                max_different_calls=max(common_distances, default=""),
            )


def run(write=False):
    raw = unpack()
    more = extras(raw)
    priors = {
        r["edit"]: r for r in data(OUT.parent.parent / "hidden/results/primary.csv")
    }
    groups = {k: {} for k in METHODS}
    for f in ("side_control.csv", "side_odds.csv"):
        for row in data(OUT / f):
            k = row["method"]
            if k in groups:
                require(row["edit"] not in groups[k], "Duplicate readout")
                check(row, more)
                groups[k][row["edit"]] = row
    totals = list(summarize(groups, priors))
    sets = list(copies(groups, priors, more))
    for r in totals:
        if r["region"] == "all":
            print(r)
            for f in ("prior", "edits"):
                require(
                    sum(x[f] for x in sets if x["method"] == r["method"]) == r[f],
                    "Totals differ",
                )
    emit("side_reuse.csv", totals, write, OUT)
    emit("side_groups.csv", sets, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
