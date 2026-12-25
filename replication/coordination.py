"""Secondary positive control on the same molecules. Association versus independence."""

from __future__ import annotations

from collections import Counter, defaultdict
from math import gcd

from conditional import Test, margins, weights, convolve, repeated, combine
from screen import CELLS, ALPHA, Choice, choose, num, separate
from records_io import read_csv, load, write_csv, check


def independent(table):
    n, x, y = margins(table)
    lo = max(0, x + y - n)
    c = tuple(weights(n, x, y, v) for v in range(lo, min(x, y) + 1))
    g = gcd(*c)
    return Test(lo, tuple(v // g for v in c), table[3] - lo)


def association(b6, cast):
    """Never pool the cell counts across alleles. Mix their null counts independently."""
    a, b = independent(b6), independent(cast)
    return Test(
        a.low + b.low, convolve(a.coefficient, b.coefficient), a.index + b.index
    )


def summary(loci, chosen=None):
    confirmations = []
    for k in sorted(loci):
        pool = loci[k]
        if chosen is not None:
            if k not in chosen:
                continue
            key = chosen[k]
            a = pool[key][0]
            selected = Choice(*key, a) if a.direction else None
        else:
            selected = choose(Choice(*pair, v[0]) for pair, v in pool.items())
        if selected:
            key = selected.left, selected.right
            confirmations.append((pool[key][1], selected.sign))
    result = combine(confirmations)
    return [
        len(confirmations),
        sum(b.variable for b, d in confirmations),
        sum(b.direction == d for b, d in confirmations),
        sum(b.direction == -d for b, d in confirmations),
        result.index,
        num(result.expected),
        num(result.tail(1)),
    ]


def analyze(dest):
    known = {w.k: {s.pos for s in w.sites if s.core} for w in load(rule="dual")}
    rows = list(read_csv(dest / "pairs.csv.gz"))
    chosen = {
        int(r["locus"]): (int(r["left"]), int(r["right"]))
        for r in read_csv(dest / "selected.csv")
        if r["rule"] == "primary"
    }
    threshold = ALPHA / len(rows)
    groups = {
        r: defaultdict(dict)
        for r in ("all", "four", "gap50", "gap100", "fixed_change_pairs")
    }
    details = []
    for r in rows:
        values = [int(r[c]) for c in CELLS]
        k, i, j = (int(r[n]) for n in ("locus", "left", "right"))
        a, b = (association(*separate(values, lib)) for lib in range(2))
        p = repeated(a, b)
        floor = repeated(a, b, True)
        stats = a, b, p, floor
        details.append(
            (
                k,
                i,
                j,
                num(a.expected),
                num(a.excess),
                num(b.expected),
                num(b.excess),
                num(p),
                num(floor),
                int(p <= threshold),
            )
        )
        groups["all"][k][i, j] = stats
        if {i, j} <= known[k]:
            groups["four"][k][i, j] = stats
        for distance in (50, 100):
            if j - i >= distance:
                groups[f"gap{distance}"][k][i, j] = stats
        if chosen.get(k) == (i, j):
            groups["fixed_change_pairs"][k][i, j] = stats
    out = []
    for name, loci in groups.items():
        counts = Counter()
        positives = set()
        for k, pairs in loci.items():
            for a, b, p, floor in pairs.values():
                counts.update(
                    edges=1,
                    variable=int(a.variable and b.variable),
                    possible=int(floor <= threshold),
                    passed=int(p <= threshold),
                    up=int(p <= threshold and a.direction > 0),
                )
                if p <= threshold:
                    positives.add(k)
        if name == "fixed_change_pairs":
            # CII chose the pairs for a different question. Use its association
            # sign for validation of association, never its allele-change sign.
            check(counts["edges"] == len(chosen), "A choice was omitted")
        out.append(
            [
                name,
                counts["edges"],
                len(loci),
                counts["variable"],
                counts["possible"],
                counts["passed"],
                counts["up"],
                len(positives),
                num(threshold),
                *summary(loci, chosen if name == "fixed_change_pairs" else None),
            ]
        )
    write_csv(
        dest / "association.csv",
        "rule eligible loci variable possible passed positive regions threshold selected variable_validation agree disagree statistic expected tail",
        out,
    )
    write_csv(
        dest / "association_pairs.csv.gz",
        "locus left right CII_expected CII_excess CI_expected CI_excess repeated attainable passes",
        details,
    )
