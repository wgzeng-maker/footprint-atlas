"""Enumerate the actual completions and every margin-preserving rearrangement."""

from itertools import combinations_with_replacement, product
import math
import unittest

import numpy as np
from footprint_atlas.pair_limits import limits, changes


def attainable(table):
    cells = [(i, j) for i, j in product(range(3), repeat=2) for _ in range(table[i, j])]
    groups = [
        [(i, j) for i, j in product(range(2), repeat=2) if a in (i, 2) and b in (j, 2)]
        for a, b in cells
    ]
    n = len(cells)
    answers = [set(), set()]
    for points in product(*groups):
        x = sum(a for a, _ in points)
        y = sum(b for _, b in points)
        z = points.count((1, 1))

        def score(k):
            return k / n, (n * k - x * y) / (n * n), k / x if x else None

        answers[0].update(score(k) for k in range(max(0, x + y - n), 1 + min(x, y)))
        answers[1].add(score(z))
    return answers


class PartialPairs(unittest.TestCase):
    def test_all_ternary_tables(self):
        for depth in (1, 2, 3, 4, 5):
            h = np.stack(
                [
                    np.bincount(v, minlength=9).reshape(3, 3)
                    for v in combinations_with_replacement(range(9), depth)
                ]
            )
            for full, expected in zip(h, map(attainable, h), strict=True):
                for bounds, points in zip(limits(full), expected, strict=True):
                    for rng, vals in zip(
                        (bounds.joint, bounds.excess, bounds.within),
                        zip(*points),
                        strict=True,
                    ):
                        if None in vals:
                            self.assertTrue(
                                math.isnan(rng.low) and math.isnan(rng.high)
                            )
                        else:
                            self.assertEqual(
                                (min(vals), max(vals)), (rng.low, rng.high)
                            )

    def test_nested(self):
        a, b = np.random.default_rng(94).integers(0, 340, (2, 1000, 3, 3))
        q = changes(a, b)
        for label in ("joint", "excess", "within"):
            x, y, z = [getattr(t, label) for t in q.values()]
            self.assertTrue(
                (
                    (x.low <= y.low)
                    & (y.low <= z.low)
                    & (z.low <= z.high)
                    & (z.high <= y.high)
                    & (y.high <= x.high)
                ).all()
            )

    def test_unreadable(self):
        a = np.zeros((3, 3), int)
        with self.assertRaises(ValueError):
            limits(a)
        a[2, 2] = 101
        totals, full = limits(a)
        self.assertEqual(full.joint.low, 0)
        self.assertEqual(full.joint.high, 1)
        self.assertEqual(totals.excess.low, -2550 / 10201)
        self.assertTrue(np.isnan(full.within.high))
        with self.assertRaises(ValueError):
            changes(a, a[None])
        a[2, 2] = 3_000_000_001
        with self.assertRaises(ValueError):
            limits(a)
