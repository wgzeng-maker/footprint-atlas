"""Recount the primary screen from grids with integer bitsets and factorials.

This independent, standard-library check imports none of the analysis code.
It also rebuilds the selected aggregate laws as exact rational probabilities.
"""

from collections import defaultdict
from csv import DictReader
from fractions import Fraction
from functools import lru_cache
import gzip
from itertools import combinations
from math import factorial, isclose, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRID = ROOT.parent / "visibility" / "inputs"
LIBS = ("CII", "CI")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as f:
        yield from DictReader(f)


def coordinates():
    sites = defaultdict(list)
    reads = defaultdict(lambda: [[], [], [], []])
    for row in rows(GRID / "dual_sites.csv.gz"):
        a = row["B6"]
        keep = a == row["CAST"] and a[1] == "C" and (a[0] == "G" or a[2] == "G")
        sites[row["locus"]].append(int(row["offset"]) if keep else None)
    for row in rows(GRID / "dual_fragments.csv.gz"):
        if row["library"] in LIBS:
            group = (row["library"] == "CI") * 2 + (row["version"] == "CAST")
            reads[row["locus"]][group].append(row["calls"])
    for k in sorted(sites, key=int):
        masks = []
        for j, offset in enumerate(sites[k]):
            if offset is None:
                continue
            cols = [
                tuple(sum((r[j] == s) << i for i, r in enumerate(group)) for s in "oP")
                for group in reads[k]
            ]
            masks.append((offset, cols))
        yield k, masks


@lru_cache(8192)
def arrangements(cells):
    """Assign labeled observations to all four cells under fixed single-site totals."""
    oo, op, po, pp = cells
    n = sum(cells)
    result = {}
    for k in range(max(0, pp - oo), pp + min(op, po) + 1):
        change = k - pp
        alt = (oo + change, op - change, po - change, k)
        result[k] = factorial(n) // prod(factorial(i) for i in alt)
    return result


def law(pair, change):
    p, q = map(arrangements, pair)
    total = pair[0][3] + pair[1][3]
    weights = defaultdict(int)
    for a in p:
        for b in q:
            if not change or a + b == total:
                weights[b if change else a + b] += p[a] * q[b]
    obs = pair[1][3] if change else total
    return obs, dict(weights)


def stats(result):
    x, h = result
    scale = sum(h.values())
    tail = [
        Fraction(sum(n for i, n in h.items() if (i - x) * d >= 0), scale)
        for d in (-1, 1)
    ]
    extreme = [Fraction(h[i], scale) for i in (min(h), max(h))]
    expected = Fraction(sum(j * n for j, n in h.items()), scale)
    sign = int(x > expected) - int(x < expected)
    return sign, tail, extreme, expected


def probability(two, idx):
    return min(Fraction(1), 2 * min(max(t) for t in zip(two[0][idx], two[1][idx])))


def aggregate(chosen, summary, output=None):
    pmf = {0: 1}
    actual = 0
    counts = {-1: 0, 0: 0, 1: 0}
    variable = 0
    for key, (order, sign, validation) in chosen.items():
        value, h = validation
        counts[sign * stats(validation)[0]] += 1
        variable += len(h) > 1
        offset = min(j * sign for j in h)
        actual += value * sign - offset
        new = defaultdict(int)
        for a, n in pmf.items():
            for b, m in h.items():
                new[a + sign * b - offset] += n * m
        pmf = new
    total = sum(pmf.values())
    tail = sum(n for i, n in pmf.items() if i >= actual)
    require(
        [
            int(summary[k])
            for k in (
                "selected",
                "variable_validation",
                "agree",
                "disagree",
                "statistic",
            )
        ]
        == [len(chosen), variable, counts[1], counts[-1], actual],
        "Selection or validation disagreement",
    )
    require(
        isclose(float(summary["tail"]), float(Fraction(tail, total)), rel_tol=1e-9),
        "Wrong aggregate tail",
    )
    if output:
        weights = list(rows(output / "aggregate.csv"))
        scale = sum(int(x["weight"]) for x in weights)
        require(len(weights) == len(pmf), "Missing aggregate support")
        for r in weights:
            j = int(r["statistic"])
            require(
                int(r["weight"]) * total == pmf[j] * scale
                and int(r["observed"]) == int(j == actual),
                "Wrong aggregate mass",
            )
        source = {
            x["locus"]: x
            for x in rows(output / "selected.csv")
            if x["rule"] == "primary"
        }
        require(set(source) == set(chosen), "Wrong selected regions")
        for k, (order, sign, _) in chosen.items():
            require(
                tuple(int(source[k][x]) for x in ("left", "right", "direction"))
                == (*order[1:], sign),
                "Selection mismatch",
            )


def check(output=ROOT / "results"):
    reported = iter(rows(output / "pairs.csv.gz"))
    control = iter(rows(output / "association_pairs.csv.gz"))
    counts = choices_total = observed = 0
    by_question = [{}, {}]
    for k, masks in coordinates():
        for (i, a), (j, b) in combinations(masks, 2):
            choices_total += 1
            depths = [((s[0] | s[1]) & (t[0] | t[1])).bit_count() for s, t in zip(a, b)]
            observed += int(any(depths))
            if min(depths) < 3:
                continue
            counts += 1
            cells = [
                tuple((x & y).bit_count() for x in s for y in t) for s, t in zip(a, b)
            ]
            primary = next(reported)
            other = next(control)
            require(
                [int(v) for v in list(primary.values())[3:19]]
                == [v for c in cells for v in c],
                "Table mismatch",
            )
            for which, r in enumerate((primary, other)):
                require(
                    (r["locus"], int(r["left"]), int(r["right"])) == (k, i, j),
                    "Wrong coordinates",
                )
                laws = [law(cells[:2], which == 0), law(cells[2:], which == 0)]
                two = list(map(stats, laws))
                for lib, detail in zip(LIBS, two):
                    require(
                        isclose(
                            float(r[lib + "_expected"]), float(detail[-1]), rel_tol=1e-9
                        ),
                        "Wrong null mean",
                    )
                for col, idx in (("repeated", 1), ("attainable", 2)):
                    require(
                        isclose(
                            float(r[col]), float(probability(two, idx)), rel_tol=1e-9
                        ),
                        "Wrong edge probability",
                    )
                direction = two[0][0]
                if direction:
                    order = two[0][1][int(direction > 0)], i, j
                    best = by_question[which]
                    if k not in best or order < best[k][0]:
                        best[k] = (order, direction, laws[1])
    require(next(reported, None) is None and next(control, None) is None, "Extra pairs")
    main = next(rows(output / "summary.csv"))
    require(
        [int(main[k]) for k in ("possible", "seen", "eligible")]
        == [choices_total, observed, counts],
        "Wrong coverage funnel",
    )
    aggregate(by_question[0], main, output)
    aggregate(by_question[1], next(rows(output / "association.csv")))
    print(
        f"Independent check passed for {choices_total:,} candidate pairs, {counts:,} tables and both aggregate tests."
    )


if __name__ == "__main__":
    check()
