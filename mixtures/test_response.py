"""Test ranking, unknown allocation, missing calls and independent projections."""

from itertools import product
from math import log
import unittest
from unittest.mock import patch
import numpy as np
from numpy.testing import assert_allclose

from . import challenge, chemical, promoter, time_reads
from footprint_atlas import response
from exposure import reads


class Timing(unittest.TestCase):
    def test_maximum_and_known_lift(self):
        p = np.array([0.6, 0.2, 0.2])
        q = np.array([0.4, 0.2, 0.4])
        r = challenge.balanced(p, q, 0.12, 0.86, 71, 23)
        best = max(
            0.5 * (p @ (1 - np.array(f)) + q @ f) for f in product([0, 1], repeat=3)
        )
        self.assertAlmostEqual(r["pattern"], best)
        self.assertAlmostEqual(r["promoter"], 0.87)
        self.assertAlmostEqual(r["advantage"], 0.27)
        self.assertAlmostEqual(r["bits_floor"], 2 * 0.27**2 / log(2))
        self.assertLess(r["read_lower"], r["advantage"])
        self.assertAlmostEqual(
            response.witness([p, q], [0.12, 0.86], [-0.5, 0.5])["signed_lower"], 0.27
        )

    def test_all_possible_allocations(self):
        a = np.array([3, 1, 2, 0])
        b = np.array([0, 3, 1, 2])
        p, q = a / a.sum(), b / b.sum()
        m = np.minimum(p, q)

        def candidates(h):
            for x in product(*(range(n + 1) for n in h)):
                z = np.array(x) / np.maximum(1, h)
                yield np.sum(x) / h.sum(), m @ z

        for (x, v), (y, w) in product(candidates(a), candidates(b)):
            r = challenge.balanced(p, q, x, y, 6, 6)
            self.assertTrue(r["shared_lo"] - 1e-10 <= w - v <= r["shared_hi"] + 1e-10)

    def test_shared_contribution_extrema_continuous(self):
        from scipy.optimize import linprog

        rng = np.random.default_rng(17)
        for _ in range(12):
            p, q = rng.dirichlet(np.ones(5), 2)
            a, b = rng.uniform(0, 1, 2)
            cost = np.minimum(p, q)
            x = np.r_[-cost, cost]
            z = np.zeros_like(p)
            args = dict(
                A_eq=np.array([np.r_[p, z], np.r_[z, q]]),
                b_eq=[a, b],
                bounds=(0.0, 1.0),
            )
            r = challenge.balanced(p, q, a, b, 100, 80)
            self.assertAlmostEqual(r["shared_lo"], linprog(x, **args).fun)
            self.assertAlmostEqual(r["shared_hi"], -linprog(-x, **args).fun)

    def test_more_patterns_can_only_lower_the_optimum(self):
        rng = np.random.default_rng(18)
        for _ in range(12):
            p = rng.dirichlet(np.ones(8), size=9)
            y = rng.random(9)
            low, _ = response.solve(p, y)
            q = p.reshape(9, 4, 2).sum(2)
            high, _ = response.solve(q, y)
            self.assertLessEqual(low, high + 1e-9)

    def test_no_reoptimization_on_held_samples(self):
        rows = promoter.fixed()
        data = promoter.panel()
        with patch.object(response, "solve", side_effect=AssertionError):
            d = challenge.ablate(data, rows)
        for s in promoter.VIEWS:
            only = next(v for v in d if v["view"] == s and v["mode"] == "all")
            self.assertGreaterEqual(only["read_lower"], only["half_depth"])
            self.assertGreaterEqual(only["quarter_depth"], only["tenth_depth"])

    def test_no_overlap(self):
        r = challenge.balanced(np.array([1, 0]), np.array([0, 1]), 0.1, 0.9, 10, 20)
        self.assertEqual(r["pattern"], 1)
        self.assertIsNone(r["conditional_lo"])
        self.assertEqual(r["bits_floor"], 0)


class Marks(unittest.TestCase):
    def test_bit_order(self):
        self.assertEqual(chemical.compress(7)[3 << 12], 64)
        self.assertEqual(chemical.compress(7)[3], 1)
        self.assertEqual(chemical.compress(7)[0b101001], 0)

    def test_projection_and_missing(self):
        x = np.full((5, 630), reads.T, dtype=np.uint8)
        x[0, time_reads.CORE] = reads.C
        x[0, 301] = reads.C
        x[1, 301] = 0
        x[2, 159] = 0
        x[3, :20] = reads.C
        counts, data = time_reads.project(x, np.arange(630), [280, 301], np.arange(20))
        assert_allclose(counts, [2, 0, 0, 1])
        self.assertEqual(dict(data), {11: 1, 12: 1})

    def test_adversarial_completion_enumeration(self):
        a = np.array([2, 1, 0])
        b = np.array([0, 1, 2])
        x = np.array([0, 1, 0])
        y = np.array([0, 0, 1])
        lo = chemical.lower(a, b, x, y, 4, 4)
        for i, j, v, w in product(range(3), range(3), (0, 1), (0, 1)):
            z = np.eye(3, dtype=int)
            gap = chemical.pair_stats(a + z[i], b + z[j], x + v * z[i], y + w * z[j])[
                "advantage"
            ]
            self.assertGreaterEqual(gap + 1e-10, lo)

    def test_exact_when_complete(self):
        a, b = np.array([99, 1]), np.array([90, 10])
        x, y = np.array([16, 1]), np.array([60, 2])
        s = chemical.pair_stats(a, b, x, y)
        self.assertAlmostEqual(s["advantage"], chemical.lower(a, b, x, y, 100, 100))
        self.assertAlmostEqual(s["within"] + s["unmatched"], 0.45)


if __name__ == "__main__":
    unittest.main()
