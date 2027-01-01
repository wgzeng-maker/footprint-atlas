"""Sharpness checks from individual molecular patterns, independent of the scan."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
import unittest

from footprint_atlas import sides

BINARY = tuple(product((0, 1), repeat=3))
MEASURED = tuple(product((0, 1, 2), repeat=3))


def ends(values):
    return (min(values), max(values)) if values else (None, None)


def summary(rows):
    cells = [0, 0, 0, 0]
    for x, y, z in rows:
        # Count the two equality tests explicitly on the same molecule.
        cells[(x != y) * 2 + (z != y)] += 1
    _, a, b, _ = cells
    return tuple(cells), a - b, F(a, a + b) if a + b else None


def tables(rows):
    result = []
    for i, j in combinations(range(3), 2):
        h = Counter((r[i], r[j]) for r in rows)
        result.append(tuple(h[c] for c in product((0, 1), repeat=2)))
    return tuple(result)


class Bounds(unittest.TestCase):
    def test_complete(self):
        # Every unordered binary trio table on up to eight molecules.
        for n in range(1, 9):
            joints = defaultdict(set)
            intervals = {}
            for r in combinations_with_replacement(BINARY, n):
                h = tables(r)
                x = sides.infer(h)
                cells, d, q = summary(r)
                self.assertEqual((x["cells"], x["score"], x["rate"]), (cells, d, q))
                a, b, c = map(sum, zip(*r))
                self.assertEqual(x["product"], F((2 * b - n) * (a - c), n * n))
                joints[h].add(r.count((1, 1, 1)))
                for t in (None, h[1][3]):
                    z = intervals.setdefault((n, a, b, c, t), (set(), set()))
                    z[0].add(d)
                    z[1].add(q)
            for key, (d, q) in intervals.items():
                self.assertEqual(
                    sides.options(*key), (ends(d), ends(q - {None}), None in q)
                )
            for key, counts in joints.items():
                lo, hi = sides.infer(key)["joint"]
                self.assertEqual(counts, set(range(lo, hi + 1)))

    def test_incomplete(self):
        fill = {
            t: [
                x
                for x in BINARY
                if all(a == 2 or a == b for a, b in zip(t, x, strict=True))
            ]
            for t in MEASURED
        }
        for n in (1, 2, 3):
            for r in combinations_with_replacement(MEASURED, n):
                hist = [r.count(t) for t in MEASURED]
                h = sides.support(hist)
                complete = [q for q in r if 2 not in q]
                cells, _, rate = summary(complete)
                self.assertEqual(
                    (h["complete"], h["cells"], h["rate"]), (len(complete), cells, rate)
                )
                q = set()
                d = set()
                for possible in product(*(fill[t] for t in r)):
                    _, delta, frac = summary(possible)
                    q.add(frac)
                    d.add(delta)
                self.assertEqual(
                    (h["score"], h["conditional"], h["empty"]),
                    (ends(d), ends(q - {None}), None in q),
                )

    def test_errors(self):
        for bad in ([0] * 26, [1] * 23 + [-1] * 4):
            with self.assertRaises(ValueError):
                sides.support(bad)
        h = tables(BINARY)
        for bad in (
            (h[0] + (1,), h[1], h[2]),
            ((2, 0, 0, 2), (0, 2, 2, 0), (2, 0, 0, 2)),
            ((1, 0, 0, 0), (1, 0, 0, 0), (0, 0, 1, 0)),
        ):
            with self.assertRaises(ValueError):
                sides.infer(bad)
        for args in ((-1, 0, 0, 0), (4, 1, 0, 3, 2), (4, 0, 5, 1)):
            with self.assertRaises(ValueError):
                sides.options(*args)

    def test_independent_site_reference(self):
        for a, b, c in product(range(5), repeat=3):
            pop = [[1] * j + [0] * (4 - j) for j in (a, b, c)]
            h = tables(tuple(zip(*pop)))
            model = sides.infer(h)
            _, v, q = summary(product(*pop))
            self.assertEqual(model["rate_product"], q)
            self.assertEqual(model["product"], F(v, 4**3))


if __name__ == "__main__":
    unittest.main()
