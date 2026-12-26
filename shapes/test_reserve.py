"""Conditional sign tests, error budgets and the within-group identity."""

import unittest
from itertools import product
from math import comb

import numpy as np
from numpy.testing import assert_allclose
from . import reserve
from hidden.association import common_odds_test


class Tests(unittest.TestCase):
    def test_tails(self):
        self.assertEqual(reserve.TESTS, 90)
        self.assertIsNone(reserve.cp_bound(512, 5, 6))
        self.assertIsNone(reserve.cp_bound(512, 0, 0))
        self.assertIsNone(reserve.cp_bound(512, 4, 3))
        self.assertGreater(reserve.cp_bound(512, 80, 15), 0)
        self.assertLess(reserve.cp_bound(512, 80, 15), 65 / 512)
        for v in (0, -1):
            with self.assertRaises(ValueError):
                reserve.cp_bound(10, 11, v)

    def test_lower_limit_by_enumeration(self):
        # Sum exact occurrence probabilities of every discordance table.
        alpha = 0.05
        n = 14
        for u, v in product(range(0, 11, 2), repeat=2):
            if u + v > 10:
                continue
            mass = 0
            for i in range(n + 1):
                for j in range(n - i + 1):
                    lb = reserve.cp_bound(n, i, j, alpha)
                    if lb is not None and lb > (u - v) * 0.1 + 1e-12:
                        mass += (
                            comb(n, i)
                            * comb(n - i, j)
                            * (u / 10) ** i
                            * (v / 10) ** j
                            * ((10 - u - v) / 10) ** (n - i - j)
                        )
            self.assertLessEqual(mass, alpha + 1e-12)

    def test_one_failed_sign(self):
        strong = reserve.assess(np.ones(16 * 48))
        missing = reserve.assess(np.zeros(16 * 48))
        s = reserve.summarize([strong] * 3 + [missing])
        self.assertEqual(s["row_adjusted"], 1.0)
        self.assertEqual(s["block_adjusted"], 1.0)
        self.assertIsNone(s["row_error"])
        self.assertIsNone(s["block_error"])
        self.assertTrue(strong["block_bound"] > 0)
        self.assertAlmostEqual(
            (1 + strong["block_bound"]) ** 48, 2**48 * reserve.ALPHA, places=2
        )

    def test_composition_modes(self):
        rng = np.random.default_rng(156)
        for _ in range(50):
            x, y = rng.integers(0, 2, (2, 341, 2))
            a, b = reserve.decompose(x, y), reserve.decompose(y, x)
            assert_allclose(a["within"] + a["composition"], a["delta"], atol=1e-14)
            for k in ("within", "composition", "delta"):
                self.assertAlmostEqual(a[k], -b[k])
        x = np.array([[0, 0], [1, 1], [1, 1]])
        y = np.array([[0, 0], [1, 1], [0, 0]])
        self.assertAlmostEqual(reserve.decompose(x, y)["within"], 0)
        z = np.array([[0, 1], [1, 1], [1, 1]])
        self.assertAlmostEqual(reserve.decompose(x, z)["composition"], 0)

    def test_pair_odds(self):
        # Two possible crossed tables when all four pooled counts are 1.
        self.assertEqual(common_odds_test([1, 0, 0, 1], [0, 1, 1, 0]), 1.0)
        p = common_odds_test([8, 0, 0, 8], [0, 8, 8, 0])
        self.assertLess(p, 1e-6)
        self.assertEqual(p, 2 / sum(comb(8, k) ** 4 for k in range(9)))


if __name__ == "__main__":
    unittest.main()
