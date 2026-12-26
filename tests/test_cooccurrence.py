"""Enumerate every incomplete pair table of up to five reads."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import unittest

from footprint_atlas import cooccurrence as co


class PairTest(unittest.TestCase):
    def test_all_tables(self):
        labels = co.COMPLETE + co.PARTIAL
        choices = {
            s: [
                x
                for x in co.COMPLETE
                if all(a in (b, "x") for a, b in zip(s, x, strict=True))
            ]
            for s in labels
        }
        for n in range(6):
            for observed in combinations_with_replacement(labels, n):
                hist = Counter(observed)
                result = co.limits([hist[z] for z in labels])
                possible = []
                empty = False
                for resolved in product(*(choices[z] for z in observed)):
                    hits = [
                        a[0] == a[1]
                        for a, b in combinations(resolved, 2)
                        if a[0] != b[0] and a[1] != b[1]
                    ]
                    if hits:
                        possible.append(Fraction(sum(hits), len(hits)))
                    else:
                        empty = True
                self.assertEqual(result.guaranteed, not empty)
                self.assertEqual(result.lower, min(possible, default=None))
                self.assertEqual(result.upper, max(possible, default=None))

    def test_identical_averages(self):
        a = co.limits([25, 0, 0, 25] + [0] * 5)
        b = co.limits([0, 25, 25, 0] + [0] * 5)
        self.assertEqual(a.observed, 1)
        self.assertEqual(b.observed, 0)
        self.assertTrue(a.guaranteed and b.guaranteed)
        self.assertEqual(a.informative, b.informative)
        self.assertIn("100.0%", co.display(a))

    def test_missing_support(self):
        z = co.limits([1, 0, 0, 0, 0, 0, 0, 0, 1])
        self.assertEqual(z.lower, 1)
        self.assertIsNone(z.observed)
        self.assertFalse(z.guaranteed)
        self.assertIn("possibly", co.display(z))
        displayed = co.payload([1, 0, 0, 0, 0, 0, 0, 0, 1])
        self.assertFalse(displayed["guaranteed"])
        self.assertIsNone(displayed["q"])
        self.assertEqual((displayed["low"], displayed["high"]), (1, 1))
        self.assertIsNone(co.payload([0] * 9)["low"])
        for bad in ([0] * 10, [0, -1] + [0] * 7, [0] * 8 + [0.0], [True] + [0] * 8):
            with self.assertRaises(ValueError):
                co.limits(bad)
