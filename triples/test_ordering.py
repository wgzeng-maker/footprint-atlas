"""Exhaust the full product to check likelihood ordering, ties and both tails."""

from fractions import Fraction
from itertools import product
from math import prod
from random import Random
import unittest
from .ordering import likelihood


def slow(events, size):
    rows = sorted(
        (
            (prod(t[1] for t in combination), prod(t[0] for t in combination))
            for combination in product(*(e for e, r in events))
        ),
        reverse=True,
    )
    observed = prod(r for e, r in events)
    a = sum(n for x, n in rows)
    b = sum(n * x for x, n in rows)
    budget = Fraction(a, size)
    reward = 0
    for x, n in rows:
        take = min(n, budget)
        reward += x * take
        budget -= take
    return dict(
        power=Fraction(reward, b),
        tail=Fraction(sum(n for x, n in rows if x >= observed), a),
        reverse=Fraction(sum(n * x for x, n in rows if x <= observed), b),
        ratio=Fraction(observed * a, b),
    )


class ProductOrder(unittest.TestCase):
    def test_ties(self):
        rng = Random(61745)
        for _ in range(140):
            cells = []
            den = rng.choice([2, 5, 20, 100])
            for i in range(rng.randrange(6)):
                elements = [
                    (rng.randint(1, 6) * 7, rng.randint(1, 8) * 13)
                    for _ in range(rng.randint(1, 4))
                ]
                cells.append((elements, rng.choice(elements)[1]))
            self.assertEqual(likelihood(cells, den), slow(cells, den))

    def test_tiny_differences(self):
        size = 10**113
        a = ([(1, size - 1), (237, size), (1, size + 1)], size)
        self.assertEqual(likelihood([a] * 5), slow([a] * 5, 20))

    def test_large(self):
        # More than sixteen million combinations.
        a = ([(7, 4), (11, 1)], 1)
        v = likelihood([a] * 24)
        self.assertEqual(v["tail"], 1)
        self.assertEqual(v["reverse"], Fraction(11, 39) ** 24)
        self.assertGreater(v["power"], Fraction(9, 10))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            likelihood([([(1, 4)], 2)])
        with self.assertRaises(ValueError):
            likelihood([], 1)
