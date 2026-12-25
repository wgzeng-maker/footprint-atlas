"""Concrete minimum-loss completions and exact counts of subsets at that minimum."""

from __future__ import annotations

import argparse
import math
from bisect import bisect_right
from fractions import Fraction
from itertools import accumulate
from pathlib import Path

import numpy as np

from archived import LINKS, decode
from edit_check import labels, minimum
from logic import APART, TOGETHER
from project import OUT, panel, pinned


class Moves:
    def __init__(self, a, b, fav):
        other = 3 - fav
        self.f = int((a == fav).sum())
        self.g = int((a == other).sum())
        self.groups = tuple(
            np.flatnonzero(mask)
            for mask in ((a == fav) & (b == other), (a == fav) & (b == 0), (a == 0) & (b == other))
        )

    def options(self, budget):
        n, m, r = map(len, self.groups)
        # No non-helpful mark can appear in a minimum-size failing subset.
        for x in range(max(0, budget - m - r), min(n, budget) + 1):
            for y in range(max(0, budget - x - r), min(m, budget - x) + 1):
                z = budget - x - y
                f = self.f - x - y
                g = self.g + x + z
                if f + g:
                    ways = math.comb(n, x) * math.comb(m, y) * math.comb(r, z)
                    yield Fraction(f, f + g), ways, (x, y, z)

    def pick(self, budget):
        _, _, selected = min(self.options(budget))
        return np.sort(np.concatenate([group[:n] for n, group in zip(selected, self.groups)]))


def count_minimum(high, low, n):
    """Exactly n lost readings, where n is the previously verified minimum."""
    total = 0
    for k in range(n + 1):
        left = list(high.options(k))
        if not left:
            continue
        right = sorted(low.options(n - k))
        if not right:
            continue
        values = [v[0] for v in right]
        counts = [0] + list(accumulate(v[1] for v in right))
        for q, ways, _ in left:
            total += ways * counts[bisect_right(values, 1 - q)]
    return total


def example(link, source):
    p = np.asarray(panel.unpack(source["positions"]))
    i, j, k = np.searchsorted(p, [int(link[c]) for c in ("left", "right", "site")])
    high = 1 if float(link["delta"]) > 0 else 0
    n = int(link["minimum"])
    x = [decode(source[c], len(p)) for c in ("original", "edited")]
    start = []
    moves = []
    for allele, data in enumerate(x):
        a = labels(data, p, i, j)
        b = data.copy()
        b[:, k] = 1 - b[:, k]
        change = labels(b, p, i, j)
        start.append((a, change))
        moves.append(Moves(a, change, TOGETHER if allele == high else APART))
    value, u, v = minimum(*start[high], *start[1 - high])
    if value != n:
        raise AssertionError("Cost changed when recalculated from actual toggles")
    count = count_minimum(moves[high], moves[1 - high], n)
    total = math.comb(len(x[0]) + len(x[1]), n)
    if not 0 < count <= total:
        raise AssertionError("Invalid number of possible adverse subsets")
    row = {
        c: link[c]
        for c in ("window", "version", "changes", "left", "right", "site", "x", "nx", "y", "ny")
    }
    row.update(minimum=n, subsets=count, total=total, fraction=count / total)
    rates = []
    for allele, tag in enumerate(("wt", "alt")):
        selected = moves[allele].pick(u if allele == high else v)
        data = x[allele].copy()
        row[tag + "_evaluation_rows"] = panel.pack(selected + 1)
        row[tag + "_original_values"] = "".join(map(str, map(int, data[selected, k])))
        data[selected, k] = 1 - data[selected, k]
        ans = labels(data, p, i, j)
        a = int((ans == TOGETHER).sum())
        b = int((ans > 0).sum())
        row[tag + "_filled_joined"] = a
        row[tag + "_filled_parent"] = b
        rates.append(Fraction(a, b))
    if rates[high] > rates[1 - high]:
        raise AssertionError("Witness did not erase direction")
    row["outcome"] = "tie" if rates[0] == rates[1] else "reverse"
    return row


def scan(inputs=LINKS, out=OUT):
    pinned()
    raw = {(r["window"], r["version"]): r for r in panel.read(inputs)}
    reach = [
        example(v, raw[v["window"], v["version"]])
        for v in panel.read(out / "edit_links.csv")
        if v["minimum"]
    ]
    panel.save(out / "edit_witness.csv", reach)
    print(len(reach), "minimum completions replayed")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--inputs", type=Path, default=LINKS)
    cli.add_argument("--out", type=Path, default=OUT)
    scan(**vars(cli.parse_args()))
