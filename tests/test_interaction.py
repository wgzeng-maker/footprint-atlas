"""Independent conditional enumeration for the two-condition odds contrast."""

import unittest
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, prod
from random import Random
from footprint_atlas import interaction as it

MISSING = ((0,), (1,), (2,), (3,), (0, 1), (2, 3), (0, 2), (1, 3), (0, 1, 2, 3))


def full(t):
    return tuple(t) + (0,) * 5


def fillings(h, wrong=0):
    out = set()
    for row in product(*(MISSING[i] for i, n in enumerate(h) for _ in range(n))):
        out.add(tuple(row.count(i) for i in range(4)))
        if wrong:
            for j, k in product(range(len(row)), range(4)):
                z = row[:j] + (k,) + row[j + 1 :]
                out.add(tuple(z.count(i) for i in range(4)))
    return out


def possible(t):
    a, b, c, d = t
    top, bottom = a + b, c + d
    end = b + d
    # Independent enumeration of all 11-cell counts and hypergeometric masses.
    return [
        (j, comb(bottom, j) * comb(top, end - j))
        for j in range(max(0, end - top), min(bottom, end) + 1)
    ]


@lru_cache(maxsize=256)
def naive(tables, f):
    # No recurrence, and no assumption about how many counts can move.
    # Retain the two 11 totals for each condition and for each DNA version.
    expected = [r[3] for r in tables]

    def margins(z):
        return (z[0] + z[1], z[2] + z[3], z[0] + z[2], z[1] + z[3])

    wanted = margins(expected)
    terms = []
    for variant in product(*(possible(t) for t in tables)):
        cells, weights = zip(*variant, strict=True)
        if margins(cells) == wanted:
            terms.append((cells[-1], prod(weights)))

    def tail(rise):
        kept = all_mass = F(0)
        for j, m in terms:
            mass = m * (F(1, f) if rise else F(f)) ** j
            if j >= expected[-1] if rise else j <= expected[-1]:
                kept += mass
            all_mass += mass
        return kept / all_mass

    return tail(False), tail(True)


class Check(unittest.TestCase):
    def test_margins(self):
        rnd = Random(103)
        for _ in range(65):
            z = tuple(tuple(rnd.randrange(4) for _ in range(4)) for _ in range(4))
            h = tuple(full(t) for t in z)
            for f, q in it.bounds(h, factors=(1, 2, 3, 8)):
                self.assertEqual((q.decrease, q.increase), naive(z, f))
                if f == 1:
                    self.assertEqual(q, it.observed(h))

    def test_missing_and_errors(self):
        rnd = Random(108)
        for i in range(28):
            tables = []
            for j in range(4):
                h = list(full([rnd.randrange(1, 3) for k in range(4)]))
                if j == i % 4 or j == (i + 1) % 4:
                    h[4 + (i + j) % 5] += 1
                if j == i % 4:
                    h[8] += 1
                tables.append(tuple(h))
            b = tuple(int(j == i % 4 and i % 2) for j in range(4))
            for f, q in it.bounds(tables, b, (1, 2, 4)):
                options = [fillings(t, k) for t, k in zip(tables, b, strict=True)]
                expected = [naive(t, f) for t in product(*options)]
                self.assertEqual(q.decrease, max(a for a, z in expected))
                self.assertEqual(q.increase, max(z for a, z in expected))
                a, z = it.completions(tables, b)
                self.assertTrue(
                    all(
                        t in ok
                        for tx in (a, z)
                        for t, ok in zip(tx, options, strict=True)
                    )
                )

    def test_tipping_and_reversals(self):
        diag = full((16, 1, 2, 14))
        off = full((1, 18, 18, 1))
        h = [diag, off, off, diag]
        self.assertTrue(it.worst(h).passes(162))
        self.assertEqual(it.worst(h).sign, 1)
        self.assertEqual(it.worst(h[2:] + h[:2]).decrease, it.worst(h).increase)
        cut = it.tipping(h, 1, 162)
        self.assertGreater(cut.p * 40 * 162, 1)
        self.assertGreater(cut.rate, 0)
        values = sorted({F(j, sum(t)) for t in h for j in range(1 + sum(t))})
        self.assertEqual(
            cut.rate, next(q for q in values if it.witness(h, 1, q).p * 40 * 162 > 1)
        )
        self.assertEqual(it.tipping(h, -1, 162).rate, 0)
        self.assertFalse(it.worst([diag, off, diag, off]).passes(1))
        dark = (0,) * 8 + (13,)
        s = it.worst([diag, off, off, dark])
        self.assertEqual(s, it.Result(F(1), F(1)))

    def test_bad(self):
        t = full((1, 1, 1, 1))
        for z in [[t] * 3, [t] * 5, [t, t, full((0, 0, -1, 5)), t]]:
            with self.assertRaises(ValueError):
                it.worst(z)
        with self.assertRaises(ValueError):
            it.tails(((0, 1),), 0)
        with self.assertRaises(ValueError):
            it.tipping([t] * 4, 1, 0)
        with self.assertRaises(ValueError):
            it.witness([t] * 4, 0, F(0))
        with self.assertRaises(ValueError):
            list(it.weights([t] * 4))
