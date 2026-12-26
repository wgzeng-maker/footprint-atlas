"""Rebuild conditional forecasts from compressed public inputs without a numerical stack."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction
import gzip
from itertools import combinations
from math import log, log2, exp, sqrt
from statistics import mean

from check_shapes import ROOT, close, need, read

VERSIONS = ("B6", "CAST")


def source(stem):
    with gzip.open(
        ROOT / "visibility" / "inputs" / (stem + ".csv.gz"), "rt", encoding="ascii"
    ) as f:
        yield from csv.DictReader(f)


def tables():
    grids = defaultdict(list)
    for r in source("sites"):
        grids[r["locus"]].append(r)
    sites = {
        k: [j for j, t in enumerate(rows) if t["core"] == "1"]
        for k, rows in grids.items()
    }
    odds = {}
    for t in source("pilot"):
        name = t["locus"]
        positions = [grids[name][i]["offset"] for i in sites[name]]
        need(
            len(positions) == 4 and positions == t["offsets"].split("|"),
            "Prediction positions",
        )
        for i, j in combinations(range(4), 2):
            p = Counter()
            for z, m in t.items():
                if z.startswith("p"):
                    p[z[1 + i] + z[1 + j]] += Fraction(m)
            odds[name, t["version"], i, j] = p["00"] * p["11"] / (p["01"] * p["10"])
    calls = defaultdict(list)
    for r in source("fragments"):
        locus, lib, tag = r["locus"], r["library"], r["version"]
        if lib not in ("CI", "CII"):
            continue
        word = "".join(r["calls"][i] for i in sites[locus])
        need(len(word) == 4 and set(word) <= set("oP"), "Missing a measured core call")
        for mode in ("0", "1") if r["tight"] == "1" else ("0",):
            calls[locus, lib, mode, tag].append(word)
    need(
        sum(len(z) for (_, _, t, _), z in calls.items() if t == "0") == 2645,
        "Fragment total",
    )
    return (
        odds,
        calls,
        {k: [int(grids[k][j]["offset"]) for j in ids] for k, ids in sites.items()},
    )


def distribution(cell, odds):
    # Adjacent probability ratios. Starting with exact rational odds gives
    # a rational distribution without factorials or exponentiating logs.
    a, b, c, d = cell
    n, x, y = a + b + c + d, c + d, b + d
    low = max(x + y - n, 0)
    mass = {low: 1}
    for i in range(low, min(x, y)):
        mass[i + 1] = (
            mass[i] * odds * Fraction((x - i) * (y - i), (i + 1) * (1 + n - x - y + i))
        )
    total = sum(mass.values())
    return {k: v / total for k, v in mass.items()}


def fixed_sum(both, first, second):
    cells = {i: f * first[both - i] for i, f in second.items() if both - i in first}
    return {i: q / sum(cells.values()) for i, q in cells.items()}


def key(r):
    return r["locus"], r["library"], r["strict"], int(r["first"]), int(r["second"])


def main():
    odds, calls, coord = tables()
    held = {(key(r), r["target"]): r for r in read("spacing_details")}
    fits = {
        (r["strict"], r["library"], r["chrom"], r["model"]): r
        for r in read("spacing_fits")
    }
    values = {}
    for r in read("transfer_measured"):
        group = key(r)
        locus, lib, strict, i, j = group
        a = r["target"]
        t = held.pop((group, a))
        other = VERSIONS[a == "B6"]
        count = Counter(q[i] + q[j] for q in calls[locus, lib, strict, a])
        cells = tuple(count[k] for k in ("oo", "oP", "Po", "PP"))
        need(
            cells == tuple(int(r[k]) for k in ("oo", "oP", "Po", "PP")), "Table counts"
        )
        m, b = odds[locus, a, i, j], odds[locus, other, i, j]
        dist = {}
        for k, theta in (
            ("matching", m),
            ("other", b),
            ("shared", sqrt(m * b)),
            ("independent", Fraction(1)),
        ):
            p = distribution(cells, theta)
            close(log2(p[cells[3]]), r["bits_" + k])
            if cells[2] + cells[3]:
                error = (
                    abs(sum((z - cells[3]) * v for z, v in p.items()))
                    * 100
                    / (cells[2] + cells[3])
                )
                close(error, r["error_" + k])
            else:
                need(not r["error_" + k], "Undefined rate")
            dist[k] = p
        close(
            0.5
            + 0.25
            * sum(abs(v - dist["other"][z]) for z, v in dist["matching"].items()),
            r["optimal"],
        )
        values[group, a] = (dist["matching"], dist["independent"], cells[3])
        bp = coord[locus][j] - coord[locus][i]
        need(int(t["bp"]) == bp, "Physical spacing")
        z = [
            1,
            log2(bp / 30),
            *(max(0, log2(bp / h)) for h in (15, 30, 60)),
            log(m * b) / 2,
            log(m / b) / 2,
        ]
        for label in ("constant", "spacing", "common", "specific", "fixed"):
            f = fits[strict, lib, t["chrom"], "common" if label == "fixed" else label]
            terms = [
                float(f[k] or 0)
                for k in ("offset", "distance", "d15", "d30", "d60", "shared", "strain")
            ]
            theta = sum(v * w for v, w in zip(terms, z, strict=True))
            if label == "fixed":
                theta += z[-1]
            p = distribution(cells, exp(theta))
            close(log2(p[cells[3]]), t[label])
    need(not held and len(values) == 3168, "Measurement scores")
    for r in read("contrast_pairs"):
        a, b = [values.pop((key(r), tag)) for tag in VERSIONS]
        pred, null = [fixed_sum(a[2] + b[2], a[ix], b[ix]) for ix in (0, 1)]
        need(len(pred) == int(r["support"]), "Remaining support")
        close(log2(pred[b[2]] / null[b[2]]), r["gain"])
        close(sum(p * log2(p / null[j]) for j, p in pred.items()), r["expected"])
    need(not values, "Untested pair")
    scores = read("spacing_details")
    for r in read("spacing_scores"):
        g = defaultdict(list)
        for z in scores:
            if (r["strict"], r["library"]) != (z["strict"], z["library"]):
                continue
            if r["chrom"] not in ("0", z["chrom"]):
                continue
            g[z["locus"]].append(float(z[r["method"]]) - float(z[r["baseline"]]))
        close(mean(map(mean, g.values())), r["gain"])
        need(len(g) == int(r["regions"]), "Chromosome accounting")
    print(
        "Verified counts, odds, conditional forecasts, shared-offset controls and chromosome scores for 66 mouse regions."
    )


if __name__ == "__main__":
    main()
