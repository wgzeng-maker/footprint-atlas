"""Second implementation using full binary-table multiplicities.

Standard library only. No imports from the analysis code. Enumerates table
configurations for each orientation and then checks the global tails.
"""

import csv
from fractions import Fraction
import math
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parent / "results"


def inputs(key):
    with (ROOT / (key + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def verify(ok):
    if not ok:
        raise ValueError("Independent exact test did not match")


def arrangements(row):
    if min(row) < 0:
        return 0
    return math.factorial(sum(row)) // math.prod(math.factorial(n) for n in row)


def possible(cell_a, cell_b, question):
    if question == "site":
        a, b = cell_a[:2], cell_b[:2]
    elif question == "agreement":
        a, b = [(row[1] + row[2], row[0] + row[3]) for row in (cell_a, cell_b)]
    elif question == "association":
        a, b = cell_a, cell_b
    else:
        raise ValueError(question)
    # d is the change in alternative successes relative to the observed table.
    # Preserve both row sums and the pooled number of successes. For association
    # we also preserve each margin of both tables.
    shifts = (1, -1, -1, 1) if len(a) == 4 else (-1, 1)
    for d in range(-b[-1], a[-1] + 1):
        count = arrangements(
            [x - d * s for x, s in zip(a, shifts, strict=True)]
        ) * arrangements([x + d * s for x, s in zip(b, shifts, strict=True)])
        if count:
            yield d, count


def recount(row):
    pools = {0: 1}
    sign = (int(row["signal"]) > 0) - (int(row["signal"]) < 0)
    for strand in ("forward", "reverse"):
        a, b = [
            tuple(map(int, row[strand + "_" + v].split("|"))) for v in ("wt", "alt")
        ]
        new = defaultdict(int)
        for d, w in possible(a, b, row["question"]):
            for k, h in pools.items():
                new[k + sign * d] += w * h
        pools = new
    n = sum(pools.values())
    e = sum(k * v for k, v in pools.items())
    p = Fraction(sum(v for k, v in pools.items() if k >= 0), n)
    best = Fraction(pools[max(pools)], n)
    chance = Fraction(sum(v for k, v in pools.items() if k * n > e), n)
    return p, best, e < 0, chance


def main():
    hit = defaultdict(int)
    wins = defaultdict(int)
    law = defaultdict(lambda: [1])
    nominated = inputs("nominated")
    for a, b in zip(nominated, inputs("local"), strict=True):
        q = a["question"]
        verify(q == b["question"] and a["region"] == b["region"])
        p, best, win, r = recount(a)
        verify(
            format(float(p), ".16g") == b["p"]
            and format(float(best), ".16g") == b["best"]
        )
        verify((b["passes"] == "True") == (p * len(nominated) * 20 <= 1))
        verify((b["attainable"] == "True") == (best * len(nominated) * 20 <= 1))
        verify(win == (b["win"] == "True"))
        hit[q] += int(b["passes"] == "True")
        wins[q] += win
        previous = law[q]
        # Multiply by (1 - r) + r * z using integer coefficients.
        law[q] = [
            x * (r.denominator - r.numerator) + y * r.numerator
            for x, y in zip(previous + [0], [0] + previous, strict=True)
        ]
    for r in inputs("global"):
        q = r["question"]
        verify(wins[q] == int(r["wins"]) and hit[q] == int(r["local_hits"]))
        tail = Fraction(sum(law[q][wins[q] :]), sum(law[q]))
        verify(format(float(tail), ".16g") == r["p"])
        print(
            q,
            "  local hits",
            hit[q],
            "  directional wins",
            wins[q],
            "  exact panel p",
            f"{float(tail):.6g}",
        )
    print(len(nominated), "conditional tests matched by direct enumeration.")


if __name__ == "__main__":
    main()
