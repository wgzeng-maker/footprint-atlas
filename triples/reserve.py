"""Revisit fixed spaced highlights using additional forecasts already in the archive."""

import argparse
import csv
from fractions import Fraction
from math import prod, factorial
import numpy as np
from activation.tables import table
from footprint_atlas import data, within_scan, triples as tr
from footprint_atlas.core import check
from .study import RESULTS

LEVEL = Fraction(1, 20 * 742)


def read(stem):
    with (RESULTS / (stem + ".csv")).open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def weights(a, b, sign):
    """Relative integer weights indexed toward the pilot's favored direction."""
    a = list(map(int, a))
    b = list(map(int, b))
    check(
        len(a) == len(b) == 8 and min(a + b) >= 0 and sign in (-1, 1), "Invalid counts"
    )
    if sign < 0:
        a, b = b, a
    forward = [a[k] for k in tr.ODD] + [b[k] for k in tr.EVEN]
    reverse = [a[k] for k in tr.EVEN] + [b[k] for k in tr.ODD]
    start = -min(reverse)
    stop = min(forward)
    u = [k - start for k in forward]
    v = [k + start for k in reverse]
    terms = {
        start: factorial(sum(a))
        * factorial(sum(b))
        // prod(factorial(k) for k in (u + v))
    }
    for j in range(start, stop):
        # Increasing d decreases each forward cell and increases each reverse cell.
        terms[j + 1], rem = divmod(
            terms[j] * prod(k - j for k in forward), prod(k + j + 1 for k in reverse)
        )
        check(rem == 0, "Noninteger count of allocations")
    return terms


def power(a, b, sign, level=LEVEL):
    terms = weights(a, b, sign)
    z = sum(terms.values())
    limit = max(terms) + 1
    running = 0
    for j in sorted(terms, reverse=True):
        running += terms[j]
        if running * level.denominator > level.numerator * z:
            break
        limit = j
    out = {}
    for scale in (2, 4, 10):
        tilted = {j: v * scale ** (j - min(terms)) for j, v in terms.items()}
        out["power" + str(scale)] = sum(
            v for j, v in tilted.items() if j >= limit
        ) / sum(tilted.values())
    return dict(
        tail=Fraction(sum(v for j, v in terms.items() if j >= 0), z),
        minimum=Fraction(terms[max(terms)], z),
        possibilities=len(terms),
        **out,
    )


def direction(a, b):
    def term(h, ids):
        return prod(2 * int(h[k]) + 1 for k in ids)

    plus = term(a, tr.EVEN) * term(b, tr.ODD)
    minus = term(a, tr.ODD) * term(b, tr.EVEN)
    return int(plus > minus) - int(plus < minus)


def encode(a):
    return "|".join(map(str, a.ravel()))


def assess(r, category, a, b):
    sign = int(r["direction"])
    check(
        np.array_equal(a.sum(axis=1), b.sum(axis=1)) and a.shape == b.shape == (2, 8),
        "Wrong follow-up counts",
    )
    one, two = [power(a[i], b[j], sign) for i, j in ((0, 1), (1, 0))]
    tail = max(one["tail"], two["tail"])
    minimum = max(one["minimum"], two["minimum"])
    if category == "first":
        check(
            abs(float(tail) - float(r["bound"])) < 1e-10
            and abs(float(minimum) - float(r["minimum"])) < 1e-10,
            "Earlier comparison differs",
        )

    def record(x):
        return f"{float(x):.12g}"

    return dict(
        window=r["window"],
        edit=r["edit"],
        sites=r["sites"],
        source=category,
        rows=int(a.sum()),
        sign=sign,
        first_repeat=int(r["repeat"] == "True"),
        original=encode(a),
        edited=encode(b),
        repeat=int(all(direction(i, j) == sign for i, j in zip(a, b, strict=True))),
        pooled=int(direction(a.sum(axis=0), b.sum(axis=0)) == sign),
        passed=int(tail <= LEVEL),
        attainable=int(minimum <= LEVEL),
        **{
            f"{side}_{key}": val if key == "possibilities" else record(val)
            for side, test in (("a", one), ("b", two))
            for key, val in test.items()
        },
    )


def studies():
    archive = list(data.files("archive"))
    extras = within_scan.supplements(archive)
    sets = {w.name: w for w in archive}
    for r in read("links"):
        if r["band"] != "spaced":
            continue
        name = r["window"]
        old = [
            np.array(list(map(int, r[label].split("|")))).reshape(3, 8)[1:]
            for label in ("original", "edited")
        ]
        yield assess(r, "first", *old)
        tag = r["edit"].removeprefix(name + "-")
        if tag not in extras.get(name, {}):
            continue
        w = sets[name]
        columns = np.searchsorted(
            w.positions["WT"], list(map(int, r["sites"].split("|")))
        )
        n = len(extras[name][tag])
        check(n % 32 == 0 and n <= len(extras[name]["WT"]), "Seed boundaries")

        def hist(t):
            check(np.array_equal(w.positions[t], w.positions["WT"]), "Mismatched grid")
            code = extras[name][t][:n, columns] @ np.array([4, 2, 1])
            return np.array(
                [np.bincount(x, minlength=8) for x in code.reshape(2, n // 2)]
            )

        new = [hist("WT"), hist(tag)]
        yield assess(r, "reserve", *new)
        yield assess(r, "extended", *(x + y for x, y in zip(old, new, strict=True)))


def summaries(rows):
    for sample in ("first", "reserve", "extended"):
        group = [x for x in rows if x["source"] == sample]
        check(len(group) == (742 if sample == "first" else 101), "Inventory")
        cuts = [("all", group), ("repeated", [r for r in group if r["first_repeat"]])]
        for field in ("window", "rows"):
            if field == "window" and sample == "first":
                continue
            for value in sorted({r[field] for r in group}):
                cuts.append((str(value), [r for r in group if r[field] == value]))
        for label, cases in cuts:
            check(cases, "Empty subgroup")
            out = {
                k: sum(r[k] for r in cases)
                for k in ("pooled", "repeat", "attainable", "passed")
            }
            for side in ("a", "b"):
                for factor in (2, 4, 10):
                    key = f"{side}_power{factor}"
                    vals = np.array([float(r[key]) for r in cases])
                    out[key] = float(vals.mean())
                    out[key + "_80"] = int((vals >= 0.80).sum())
            yield dict(source=sample, subset=label, n=len(cases), **out)


def concentration():
    data = read("change_windows")
    for view in ("sets", "blocks"):
        part = [
            r
            for r in data
            if r["window"].startswith("W")
            and r["band"] == "spaced"
            and r["view"] == view
        ]
        check(len(part) == 100, "Main region count")
        for base in ("pairs", "zero"):
            scores = sorted(
                ((float(r[base]) - float(r["full"]), r["window"]) for r in part),
                reverse=True,
            )
            v = np.array([x for x, k in scores])
            yield dict(
                view=view,
                base=base,
                n=len(v),
                improved=int((v > 0).sum()),
                worse=int((v < 0).sum()),
                mean=float(v.mean()),
                median=float(np.median(v)),
                after_five=float(v[5:].mean()),
                omitted="|".join(k for x, k in scores[:5]),
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    records = list(studies())
    totals = list(summaries(records))
    for name, rows in (
        ("reserve", records),
        ("sensitivity", totals),
        ("concentration", list(concentration())),
    ):
        table(name, rows, args.write, RESULTS)
    for r in totals:
        if r["subset"] == "all":
            print(
                r["source"],
                r["n"],
                "edits.",
                r["repeat"],
                "repeated twice.",
                r["attainable"],
                "attainable.",
                r["passed"],
                "passed.",
            )


if __name__ == "__main__":
    main()
