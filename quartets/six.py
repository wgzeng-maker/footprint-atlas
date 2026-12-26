"""Six-row witnesses. Only anonymous counts enter the published summaries."""

import argparse
import csv
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from math import comb

from footprint_atlas import quartets as q
from .study import OUT, anchor, matrix, source, table


@dataclass(frozen=True)
class Six:
    rows: tuple
    change: int
    stationary_pairs: tuple

    @property
    def balanced(self):
        return (self.rows[0] & self.change).bit_count() * 2 == self.change.bit_count()

    def alternative(self):
        return tuple(t ^ self.change for t in self.rows)

    def triples(self):
        for f in q.positions(self.change):
            for i, j in self.stationary_pairs:
                yield tuple(sorted((f, i, j)))


def different_pairs(first, second, change, p):
    """Find pairs available on all six whose joint counts differ between groups."""
    unavailable = change
    for t in first + second:
        unavailable |= t >> p
    # Constant columns never differ in their pairing.
    a, b, c = first
    variable = ((a ^ b) | (a ^ c)) & ((1 << p) - 1) & ~unavailable
    for i, j in combinations(q.positions(variable), 2):
        mask = (1 << i) | (1 << j)
        if sum(t & mask == mask for t in first) != sum(
            t & mask == mask for t in second
        ):
            yield i, j


def candidate(first, second, p):
    v = (first[0] & first[1] & first[2]) ^ (second[0] & second[1] & second[2])
    if not v or any(t ^ v in first for t in second):
        return None
    pairs = tuple(different_pairs(first, second, v, p))
    if pairs:
        return Six(first + second, v, pairs)
    return None


def moves(rows, p):
    """Match exact ternary count signatures of multisets of three row types."""
    counts = Counter(rows)
    types = sorted(counts)
    n = len(types)
    if p < 1 or any(
        t < 0 or t >> (2 * p) or t & (t >> p) & ((1 << p) - 1) for t in types
    ):
        raise ValueError("Invalid packed call")
    if len(rows) < 6 or p < 3:
        return
    width = 2 * p if types[-1] >> p else p
    mask = (1 << p) - 1
    size = n.bit_length()
    imask = (1 << size) - 1

    def expand(code):
        return (
            types[code >> (2 * size)],
            types[(code >> size) & imask],
            types[code & imask],
        )

    buckets = {}
    for i, a in enumerate(types):
        for j in range(i + (counts[a] < 2), n):
            b = types[j]
            some, both = a ^ b, a & b
            prefix = ((i << size) | j) << size
            for k in range(j + (counts[b] < 2 + (i == j)), n):
                c = types[k]
                # Two bit planes of ordinary counts. Replace 3 by 0 in the
                # protected plane only. Keep missing totals 0,1,2,3 distinct.
                lo, hi = some ^ c, both | (some & c)
                allthree = both & c & mask
                key = (lo ^ allthree) | ((hi ^ allthree) << width)
                v = prefix | k
                prev = buckets.setdefault(key, v)
                if prev is v:
                    continue
                if isinstance(prev, int):
                    prev = [prev]
                    buckets[key] = prev
                group = (a, b, c)
                for code in prev:
                    r = candidate(expand(code), group, p)
                    if r:
                        yield r
                prev.append(v)


def summary(rows, sites, keys):
    counts = defaultdict(Counter)
    examples = {}
    p = len(sites)
    for move in moves(rows, p):
        q.verify(move, p)
        affected = {}
        for three in move.triples():
            spacing = min(sites[three[i + 1]] - sites[three[i]] for i in (0, 1))
            far = spacing >= 50
            old = q.histogram(move.rows, p, three)
            alt = q.histogram(move.alternative(), p, three)
            if sum(old) != 6 or sum(alt) != 6 or old == alt:
                raise ValueError("No three-site change")
            for key in {None, *keys}:
                if key is not None and not set(key) <= set(three):
                    continue
                order = (not far, three)
                if key not in affected or order < affected[key]:
                    affected[key] = order
        for k, (near, three) in affected.items():
            for label, val in (
                ("sets", 1),
                ("balanced", move.balanced),
                ("far", not near),
                ("both", move.balanced and not near),
            ):
                counts[k][label] += int(val)
            order = (not move.balanced, near, three, move.rows)
            if k not in examples or order < examples[k][0]:
                examples[k] = (order, move, three)

    def join(values):
        return "|".join(str(v) for v in values)

    def row(key):
        out = {f: counts[key][f] for f in ("sets", "balanced", "far", "both")}
        extra = dict(positions=None, flip=None, actual=None, alternative=None)
        if key in examples:
            _, m, three = examples[key]
            hist = q.histogram(rows, p, three)
            before = q.histogram(m.rows, p, three)
            after = q.histogram(m.alternative(), p, three)
            new = tuple(a + b - c for a, b, c in zip(hist, after, before, strict=True))
            extra = dict(
                positions=join(sites[t] for t in three),
                flip=join(sites[t] for t in q.positions(m.change)),
                actual=join(hist),
                alternative=join(new),
            )
        return dict(**out, **extra)

    return {key: row(key) for key in {None, *keys}}


def groups(rows):
    c = Counter(rows)
    n = len(c)
    return (
        comb(n, 3)
        + sum(v >= 2 for v in c.values()) * (n - 1)
        + sum(v >= 3 for v in c.values())
    )


def scan():
    for name, sites, chosen, draws, observed in source():
        for kind, tag in [("measured", "observed"), ("original", "WT")] + [
            ("edited", k) for k in sorted(chosen)
        ]:
            key = anchor(chosen[tag], sites) if kind == "edited" else None
            rows = matrix(draws, observed, name, tag, sites)
            r = summary(rows, sites, [key] if key else [])
            yield dict(
                source=kind,
                window=name,
                tag=tag,
                groups=groups(rows),
                **r[None],
                selected=int(bool(key)),
                anchored=r[key]["sets"] if key else None,
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    out = []
    for i, r in enumerate(scan(), 1):
        out.append(r)
        if i % 100 == 0:
            print("Processed", i, "tables.", flush=True)
    expected = {"measured": 110, "original": 110, "edited": 742}
    if (
        Counter(t["source"] for t in out) != expected
        or sum(t["selected"] for t in out) != 719
    ):
        raise ValueError("Archive incomplete")

    def keys(rows):
        return [(r["source"], r["window"], r["tag"]) for r in rows]

    with (OUT / "matrices.csv").open(encoding="ascii", newline="") as f:
        if keys(csv.DictReader(f)) != keys(out):
            raise ValueError("Different tables from the four-row search")
    table("six", out, opts.write)
    print(sum(t["groups"] for t in out), "groups of three.")
    for k in ("measured", "original", "edited"):
        rr = [t for t in out if t["source"] == k]
        print(
            k, sum(t["sets"] > 0 for t in rr), "of", len(rr), "with six-row switches."
        )
    print("Anchored", sum(bool(t["anchored"]) for t in out), "of 719.")


if __name__ == "__main__":
    main()
