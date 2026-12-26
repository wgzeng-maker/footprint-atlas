"""Exact finite examples for the paired group contrast."""

from itertools import product
from math import exp
import unittest

import numpy as np
from numpy.testing import assert_allclose

from footprint_atlas import group_change as gc


def brute(x, y, g, w, t, d, block):
    scores = []
    for (ix, a), (iy, b) in zip(x, y, strict=True):
        z = w[0] * int(ix == g) * (a - t - d) + w[1] * int(iy == g) * (t - b)
        scores.append(z)
    means = np.array(scores).reshape(-1, block).mean(1)
    return np.array([np.prod(1 + eta * means) for eta in (1 / 16, 1 / 8, 1 / 4, 1 / 2)])


class TestGroupChange(unittest.TestCase):
    def test_exact_null_with_coupled_draws(self):
        # X=1 in six versus two rows. Both groups have 50% Y=1.
        # The edited Y is the opposite of the original on every row.
        first = np.array([[1] * 6 + [0] * 2, [1, 0] * 4]).T
        second = np.array([[1, 1] + [0] * 6, [0, 1] * 4]).T
        for g in [0, 1]:
            w = gc.weights(first, second, g)
            expected = []
            for seq in product(range(8), repeat=3):
                x, y = first[list(seq)], second[list(seq)]
                ev = gc.evidence(x, y, g, w)
                expected.append(exp(ev.log_e()))
            self.assertLessEqual(np.mean(expected), 1.0 + 1e-12)

    def test_exact_null_nonzero_bound(self):
        # Perfectly dependent paired simulation at the null boundary 3/4 - 1/2.
        first = np.array([[1, 1], [1, 1], [1, 1], [1, 0]])
        second = np.array([[1, 1], [1, 0], [1, 0], [1, 1]])
        for block in (1, 2):
            expected = []
            for seq in product(range(4), repeat=4):
                x, y = first[list(seq)], second[list(seq)]
                score = gc.evidence(x, y, 1, (0.8, 1.0), block)
                expected.append(exp(score.log_e(0.25)))
            self.assertLessEqual(np.mean(expected), 1.0 + 1e-12)

    def test_nuisance_endpoints(self):
        rng = np.random.default_rng(850)
        a, b = rng.integers(0, 2, (2, 64, 2), dtype=np.uint8)
        for d, block in product((0, 0.22, 0.67), (1, 16)):
            w = (0.77, 1.0)
            result = gc.evidence(a, b, 0, w, block)
            grid = [brute(a, b, 0, w, t, d, block) for t in np.linspace(0, 1 - d, 23)]
            self.assertAlmostEqual(np.min(grid, axis=0).mean(), exp(result.log_e(d)))

    def test_positive_bound(self):
        x = np.ones((128, 2))
        y = x.copy()
        y[:, 1] = 0
        ev = gc.evidence(x, y, 1, (1, 1))
        result = ev.test(7420)
        self.assertLess(result["adjusted"], 0.05)
        lo = result["bound"]
        self.assertGreater(lo, 0.7)
        self.assertAlmostEqual(ev.log_e(lo), np.log(7420 / 0.05), places=8)
        self.assertIsNone(gc.evidence(y, x, 1, (1, 1)).test(1)["bound"])

    def test_vacuous_or_missing(self):
        x = np.zeros((64, 2))
        self.assertAlmostEqual(gc.evidence(x, x, 1, (1, 1)).test(1)["p"], 1.0)
        with self.assertRaises(ValueError):
            gc.weights(x, x, 1)
        for dimensions in [(-1, 1), (1.1, 1)]:
            with self.assertRaises(ValueError):
                gc.evidence(x, x, 0, dimensions)
        with self.assertRaises(ValueError):
            gc.evidence(x, x - 1, 0, (1, 1))

    def test_odds_and_extrema(self):
        rng = np.random.default_rng(449)
        for _ in range(100):
            a, b, c, d = rng.integers(1, 28, size=4)
            i, j, k, t = rng.integers(1, 30, size=4)
            x, y = (k + t) / (i + j + k + t), (j + t) / (i + j + k + t)
            lo, hi = gc.fixed_odds((a, b, c, d), x, y)
            assert_allclose(lo * (1 - x) + hi * x, y)
            assert_allclose((1 - lo) * hi / lo / (1 - hi), a * d / b / c)
            ranges = gc.intervals(x, y)
            tables = [
                (q / (i + j), v / (k + t))
                for q in range(i + j + 1)
                for v in (j + t - q,)
                if 0 <= v <= k + t
            ]
            assert_allclose(np.min(tables, axis=0), [r[0] for r in ranges], atol=1e-15)
            assert_allclose(np.max(tables, axis=0), [r[1] for r in ranges], atol=1e-15)


if __name__ == "__main__":
    unittest.main()
