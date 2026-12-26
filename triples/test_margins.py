"""Check the fixed-margin search with independent exhaustive oracles."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import prod
import unittest
import numpy as np
from pairing import laws
from . import margins as m


def hist(rows, size):
    return tuple(rows.count(i) for i in range(size))


def observed_tables(h, width, order):
    # Full contingency tables on every selected pair/triple, independent of inversion.
    out = []
    for keep in range(1 << width):
        if keep.bit_count() != order:
            continue
        for code in range(1 << width):
            if code & keep == code:
                out.append(sum(v for i, v in enumerate(h) if i & keep == code))
    return tuple(out)


class Margins(unittest.TestCase):
    def test_exhaustive(self):
        for width, n, degree in ((3, 5, 2), (4, 4, 2), (4, 4, 3)):
            expected = defaultdict(set)
            for combo in combinations_with_replacement(range(1 << width), n):
                h = hist(combo, 1 << width)
                expected[observed_tables(h, width, degree)].add(h)
            for group in expected.values():
                values = list(m.compatible(next(iter(group)), degree))
                self.assertEqual(len(values), len(group))
                self.assertEqual(group, set(values))

    def test_invariant(self):
        examples = [
            (2,) * 16,
            (1,) * 16,
            (0,) * 16,
            (0, 1, 2, 3, 0, 0, 2, 1, 0, 0, 2, 0, 0, 1, 2, 6),
        ]
        for row in examples:
            for order in (2, 3):
                tables = m.possibilities(row, order)
                self.assertIn(row, tables)
                for other in tables:
                    self.assertEqual(m.lower(row, order), m.lower(other, order))
            self.assertEqual(
                len(m.possibilities(row, 3)),
                1
                + min(row[i] for i in range(16) if i.bit_count() % 2)
                + min(row[i] for i in range(16) if not i.bit_count() % 2),
            )

    def test_independent(self):
        weights = (tuple(range(1, 9)), tuple(range(8, 0, -1)))
        a = (0, 1, 1, 0, 1, 0, 0, 1)
        b = tuple(1 - x for x in a)
        for first, second in [(a, b), (a, a), ((1,) * 8, (1,) * 8)]:
            t = m.difference([(first, second)], weights)
            r = laws.distribution(first, second, *weights, "pair")
            self.assertEqual(t.law.count, r.count)
            self.assertAlmostEqual(t.law.observed, r.observed)
            self.assertAlmostEqual(t.law.information, r.information)
        s = m.difference([(a, b), (b, a)], weights)
        self.assertEqual(s.configurations, 6)
        self.assertEqual(s.law.count, 3)
        states = Counter()
        for h in product((a, b), repeat=4):
            if all(sum(v) == 2 for v in zip(*h, strict=True)):
                states[prod(m.scale(weights[i % 2], z) for i, z in enumerate(h))] += (
                    24**4
                )
        self.assertEqual(dict((r, w) for w, r in s.factors), states)

    def test_formula(self):
        h = (1, 2, 4, 0, 1, 5, 2, 3)
        w = (2, 7, 5, 11, 13, 5, 19, 23)
        base = m.absolute(h, w)
        od = m.odds(w)
        targets = [
            Fraction(m.count(row), m.count(h)) * od ** (row[-1] - h[-1])
            for row in m.possibilities(h, 2)
        ]
        null = Fraction(m.count(h), sum(m.possibilities(h, 2).values()))
        self.assertAlmostEqual(-np.log(float(sum(targets) * null)), base.law.observed)
        self.assertTrue(
            np.allclose([float(x / sum(targets)) for x in targets], base.law.alt)
        )

    def test_pair_terms_cancel(self):
        for degree in (2, 3):
            w = [
                prod(
                    (k + 1) for k in range(16) if i & k == k and k.bit_count() <= degree
                )
                for i in range(16)
            ]
            row = (1,) * 16
            t = m.absolute(row, w, degree)
            self.assertGreater(t.law.count, 1)
            self.assertFalse(t.law.changes)
            self.assertEqual(t.law.observed, 0)

    def test_project(self):
        w = tuple(range(1, 17))
        self.assertEqual(m.project(w, 0), tuple(2 * j + 10 for j in range(8)))
        self.assertEqual(m.project(w, 3), tuple(4 * j + 3 for j in range(8)))
        self.assertEqual(m.choose((w, w)), 0)
        delta = (1,) * 14 + (11, 1)
        self.assertEqual(m.choose(((1,) * 16, delta)), 0)
        self.assertEqual(m.choose((delta, (1,) * 16)), 0)

    def test_invalid(self):
        for bad in ((-1,) * 8, (1,) * 12, (None,) * 8):
            with self.assertRaises(ValueError):
                list(m.compatible(bad, 2))
        with self.assertRaises(ValueError):
            list(m.compatible((1,) * 8, 3))
        with self.assertRaises(ValueError):
            m.difference([], [(1,) * 8] * 2)
