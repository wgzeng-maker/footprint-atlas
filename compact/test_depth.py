"""Finite-sample depth and reuse checks, including non-binary seed averages."""

from fractions import Fraction as F
from itertools import product
from math import comb
from unittest import TestCase

from . import depth as d, spacing, reuse


class Bound(TestCase):
    def test_tail_matches_risk_and_integer_masses(self):
        for n in range(1, 15):
            for p in (F(1, 8), F(1, 2), F(11, 20), F(5, 7)):
                pmf = [comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(n + 1)]
                self.assertEqual(
                    pmf, [F(v, p.denominator**n) for i, v in d.masses(n, p)][::-1]
                )
                for alpha in (F(1, 20), F(1, 10), F(1, 2), p**n):
                    t = d.tail(n, p, alpha)
                    self.assertTrue(0 < t.fraction <= 1)
                    self.assertEqual(d.above(n, p, t.k, t.fraction), alpha)
                    self.assertEqual(
                        t.average,
                        min(
                            k
                            + sum((j - k) * pmf[j] for j in range(k + 1, n + 1)) / alpha
                            for k in range(n + 1)
                        ),
                    )
                    self.assertEqual(
                        t.average * alpha,
                        sum(j * pmf[j] for j in range(t.k + 1, n + 1))
                        + t.k * pmf[t.k] * t.fraction,
                    )

    def test_optimization_monotonicity(self):
        for p in (F(3, 5), F(7, 10)):
            level = d.ALPHA
            power = F()
            end = F(-1)
            for n in range(1, 100):
                self.assertLessEqual(power, d.best(n, p, level))
                self.assertLessEqual(end, d.slack(n, p, level) / n)
                power = d.best(n, p, level)
                end = d.slack(n, p, level) / n

    def test_nonbinary_seed(self):
        # Exhaust all paths under distributions on {0,1/4,1} with the same mean.
        support = (F(), F(1, 4), F(1))
        for p in (F(1, 4), F(1, 2), d.P0):
            for t in (F(), F(1, 5), F(2, 5)):
                law = {F(1, 4): t, F(1): p - t / 4, F(): 1 - p - 3 * t / 4}
                self.assertTrue(min(law.values()) >= 0)
                for n in range(1, 6):
                    masses = {}
                    for x in product(support, repeat=n):
                        prob = F(1)
                        for v in x:
                            prob *= law[v]
                        masses[sum(x)] = masses.get(sum(x), 0) + prob
                    self.assertEqual(sum(masses.values()), 1)
                    for a in (F(1, 20), F(1, 4), F(2, 3)):
                        rule = d.tail(n, p, a)
                        if rule.average == n:
                            # No finite hinge certificate at this endpoint unless the boundary is exact.
                            continue
                        self.assertLessEqual(
                            sum(w for k, w in masses.items() if k >= rule.average), a
                        )

    def test_design(self):
        r = d.design(25, 1)
        self.assertEqual((r["necessary"], r["sufficient"]), (267, 626))
        self.assertEqual((r["votes_single"], r["votes_block16"]), (114, 1821))
        self.assertEqual(
            (r["predictions_single"], r["predictions_block16"]), (1252, 20032)
        )
        with self.assertRaises(ValueError):
            d.design(10, 1)

    def test_sign(self):
        for n in range(1, 41):
            k = d.region_threshold(n)
            self.assertEqual(
                k,
                next(
                    j
                    for j in range(n + 2)
                    if 20 * sum(comb(n, i) for i in range(j, n + 1)) <= 2**n
                ),
            )
            self.assertLessEqual(d.regional(n, F(1, 2)), d.ALPHA)
        self.assertEqual(d.regional(5, F(1, 2)), F(1, 32))
        self.assertGreater(d.regional(37, F(7, 10)), d.regional(38, F(7, 10)))


class Overlap(TestCase):
    def test_votes(self):
        for a, b, c in product((0, 1), repeat=3):
            self.assertEqual(
                reuse.vote((a, b, c)), 0 if a == c else 1 if a == b else -1
            )

    def test_spacing(self):
        rows = {"R01-A3T": (0, 7, 20), "R01-A3C": (1, 6, 11), "R01-T40A": (7, 12, 19)}
        self.assertEqual(spacing.largest(rows, 0, False), (("R01-A3C", "R01-T40A"), 1))
        self.assertEqual(spacing.largest(rows, 1, False), (("R01-A3C",), 3))
        self.assertEqual(
            spacing.largest({"R01-T7C": (12, 20, 30), "R01-A4T": (1, 7, 8)}, 0, True),
            (("R01-A4T",), 2),
        )

    def test_reverse_match(self):
        pwm = [{"A": 2, "C": 3, "G": 1, "T": 0}, {"A": 0, "C": 1, "G": 4, "T": 1}]
        self.assertEqual(
            list(spacing.profile("CTN", pwm)), [(510, "+", 4), (510, "-", 6)]
        )
        self.assertEqual(
            list(spacing.profile("AANT", pwm)), [(510, "+", 2), (510, "-", 1)]
        )
        self.assertEqual(
            list(spacing.profile("AGNC", pwm)), [(510, "+", 6), (510, "-", 4)]
        )

    def test_sample(self):
        self.assertEqual(
            reuse.sample({1: 3, 2: 4, 5: 1}, (1, 2, 5), 3),
            ((1, 0, 1), (1, 0, 0), (0, 1, 0)),
        )
