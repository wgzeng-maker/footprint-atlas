"""Check each possible set of missing column totals against explicit enumeration."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, product
import unittest
from footprint_atlas import fixed_marks as f
from footprint_atlas.cooccurrence import COMPLETE, PARTIAL


def exact(choices):
    labels = [(COMPLETE + PARTIAL)[v] for v in choices]
    n = sum(z.count("x") for z in labels)
    counts = defaultdict(Counter)
    for bits in product((0, 1), repeat=n):
        it = iter(bits)
        p = q = d = 0
        for a, b in labels:
            x = int(a) if a != "x" else next(it)
            y = int(b) if b != "x" else next(it)
            p += x * (a == "x")
            q += y * (b == "x")
            d += x * y
        counts[p, q][d] += 1
    return counts


class Fixed(unittest.TestCase):
    def test_exact(self):
        for n in range(6):
            for z in combinations_with_replacement(range(9), n):
                h = tuple(z.count(i) for i in range(9))
                for (p, q), m in exact(z).items():
                    self.assertEqual(f.joint(h, p, q), (min(m), max(m)), (z, p, q))
                    self.assertEqual(
                        f.law(h, p, q),
                        {d: Fraction(v, m.total()) for d, v in m.items()},
                        (z, p, q),
                    )

    def test_bad(self):
        self.assertEqual(f.rounded(1, 2, 5), 3)
        self.assertEqual(f.budgets([1, 0, 0, 1, 0, 0, 0, 0, 3]), (2, 2))
        with self.assertRaises(ValueError):
            f.rounded(0, 0, 4)
        with self.assertRaises(ValueError):
            f.budgets([0] * 9)
        for v in (-1, 1, 0.0, False):
            with self.assertRaises(ValueError):
                f.joint([1] * 4 + [0] * 5, v, 0)
