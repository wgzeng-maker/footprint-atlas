"""Reference calculations reassign distinguishable molecules one by one."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from random import Random
from unittest import TestCase
from footprint_atlas import patch_law as pl


def literal(first, second, k, mask=None):
    pool = first + second

    def totals(group):
        if mask is not None:
            return sum(bool(w & mask) for w in group)
        return tuple(
            sum((w >> j) & 1 for w in group) for j in range(max(pool).bit_length())
        )

    def count(group):
        return sum(w.bit_count() >= k for w in group)

    fixed = totals(second)
    value = count(second)
    numbers = Counter(
        count(row) - value
        for row in combinations(pool, len(second))
        if totals(row) == fixed
    )
    return {i: Fraction(t, sum(numbers.values())) for i, t in numbers.items()}


def probabilities(law):
    return {j: Fraction(x, law.scale) for j, x in enumerate(law.weights, law.low) if x}


def cdf(law, t):
    return sum(v for x, v in probabilities(law).items() if x <= t)


class ExactPatchTests(TestCase):
    def compare(self, a, b, k, mask=1):
        x, y = Counter(a), Counter(b)
        law = pl.allocations(x, y, k)
        exact = literal(a, b, k)
        self.assertEqual(probabilities(law), exact)
        self.assertEqual(law.p, sum(v for i, v in exact.items() if i >= 0))
        self.assertEqual(law.best, exact[max(exact)])
        self.assertEqual(law.excess, -sum(v * i for i, v in exact.items()))
        terms = [pl.anchor_table(h, k, mask) for h in (x, y)]
        anchor = pl.anchor_shift(*terms)
        self.assertEqual(probabilities(anchor), literal(a, b, k, mask))

    def test_exhaustive_three_mark_samples(self):
        for a, b in product(combinations_with_replacement(range(8), 2), repeat=2):
            self.compare(a, b, 2)

    def test_more_sites_and_unequal_depth(self):
        rng = Random(2249)
        for width in (1, 2, 3, 4, 5, 7):
            for i in range(25):
                draws = tuple(rng.randrange(1 << width) for _ in range(11))
                self.compare(draws[:4], draws[4:], i % width + 1, 1 << (i % width))

    def test_multiplicity_and_sparse_columns(self):
        a, b = {0: 25, 3: 25}, {1: 25, 2: 25}
        law = pl.allocations(a, b, 2)
        from math import comb

        self.assertEqual(law, pl.Shift(0, tuple(comb(25, i) ** 4 for i in range(26))))
        self.assertEqual(
            law, pl.allocations({0: 25, 0b1010: 25}, {0b10: 25, 0b1000: 25}, 2)
        )
        self.assertEqual(law.p, 1)
        self.assertEqual(pl.allocations(b, a, 2).p, law.best)

    def test_zeros_in_a_support(self):
        q = pl.Shift(-1, (1, 0, 2))
        self.assertEqual(q.p, Fraction(2, 3))
        self.assertEqual(q.add(q).weights, (1, 0, 4, 0, 4))
        self.assertEqual(pl.Shift(2, (1,)).p, 1)
        self.assertEqual(pl.Shift(-2, (1,)).p, 0)

    def test_bounds_hold_simultaneously(self):
        rng = Random(40)
        for z in range(20):
            groups = [
                [
                    pl.Shift(
                        -rng.randrange(5), tuple(rng.randint(1, 19) for _ in range(5))
                    )
                    for _ in range(3)
                ]
                for _ in range(4)
            ]
            outcomes = [reduce(pl.Shift.add, row).p for row in product(*groups)]
            self.assertEqual(pl.exact_endpoint(groups, False)[0], min(outcomes))
            self.assertEqual(pl.exact_endpoint(groups, True)[0], max(outcomes))
            for precision in (13, 10**10):
                a, b = pl.overall(groups, precision)
                self.assertLessEqual(a, min(outcomes))
                self.assertGreaterEqual(b, max(outcomes))
                for choices in groups:
                    low, high = [
                        pl.envelope(choices, t, precision) for t in (False, True)
                    ]
                    for k in range(-5, 6):
                        for q in choices:
                            self.assertGreaterEqual(cdf(low, k), cdf(q, k))
                            self.assertLessEqual(cdf(high, k), cdf(q, k))
            fixed = pl.overall([[g[0]] for g in groups])
            self.assertLessEqual(fixed[0], outcomes[0])
            self.assertGreaterEqual(fixed[1], outcomes[0])
            self.assertLess(float(fixed[1] - fixed[0]), 1e-13)

    def test_support_origin_and_outside_cutoffs(self):
        x = pl.Shift(-2, (1, 0, 0, 2))
        y = pl.Shift(0, (1,))
        self.assertFalse(pl.dominates(x, y))
        self.assertFalse(pl.dominates(y, x))
        for origin in (-3, -1, 0, 2, 5):
            fixed = pl.Shift(origin, (1, 3))
            tails = [fixed.add(r).p for r in (x, y)]
            for upper, expected in ((False, min(tails)), (True, max(tails))):
                self.assertEqual(
                    pl.exact_endpoint([[fixed], [x, y, y]], upper), (expected, 2)
                )
        with self.assertRaises(ValueError):
            pl.exact_endpoint([[]], True)

    def test_failures(self):
        for f in (
            lambda: pl.allocations({0: 3}, {1: -1}, 1),
            lambda: pl.allocations({}, {}, 0),
            lambda: pl.normalized([0, 0, 1], 0),
            lambda: pl.envelope((), True),
            lambda: pl.anchor_shift((0, 1, 2), (2, 1, 0, 1)),
            lambda: pl.Shift(2, (1, -1, 1)),
            lambda: pl.Shift(0, (0, 1)),
            lambda: pl.Shift(0, ()),
        ):
            with self.assertRaises(ValueError):
                f()
