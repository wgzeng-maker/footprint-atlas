"""Independent checks for the measured-link calculations."""

import itertools
from math import log
import unittest

import numpy as np

from footprint_atlas import mark_links as links
from footprint_atlas.group_change import fixed_odds


def possible(cells):
    variants = [
        [
            (i, j)
            for i, j in itertools.product(range(2), repeat=2)
            if (x == 2 or x == i) and (y == 2 or y == j)
        ]
        for x, y in cells
    ]
    for filled in itertools.product(*variants):
        a, b, c, d = (
            filled.count(v) + 0.5 for v in itertools.product(range(2), repeat=2)
        )
        yield (
            log(a * d / (b * c)),
            ((a - 0.5) * (d - 0.5) - (b - 0.5) * (c - 0.5)) / len(filled) ** 2,
        )


class MarkLinks(unittest.TestCase):
    def test_all_fillings(self):
        # All ternary pair histograms of depth four, including two missing calls.
        pairs = list(itertools.product(range(3), repeat=2))
        inp = list(itertools.combinations_with_replacement(pairs, 4))
        data = np.array([links.pair_tables(rows)[0] for rows in inp])
        lo, hi = links.odds_interval(data)
        small, big = links.excess_interval(data)
        for r, x, y, a, b in zip(inp, lo, hi, small, big, strict=True):
            vals, excess = zip(*possible(r))
            self.assertAlmostEqual(min(vals), x)
            self.assertAlmostEqual(max(vals), y)
            self.assertEqual(min(excess), a)
            self.assertEqual(max(excess), b)

    def test_weighted(self):
        rng = np.random.default_rng(1658)
        mat = rng.integers(0, 3, (80, 13))
        w = rng.integers(1, 11, len(mat))
        tables = links.pair_tables(mat, w)
        self.assertTrue(
            np.array_equal(links.pair_tables(np.repeat(mat, w, axis=0)), tables)
        )
        for h, (i, j) in zip(tables, itertools.combinations(range(13), 2), strict=True):
            code = 3 * mat[:, i] + mat[:, j]
            np.testing.assert_array_equal(
                h.ravel(), np.bincount(code, weights=w, minlength=9)
            )
            n, x, y, z = links.readable(h)
            self.assertEqual(n, h[:2, :2].sum())
            self.assertAlmostEqual(x * n, h[0, :2].sum())
            self.assertAlmostEqual(y * n, h[:2, 0].sum())
            self.assertAlmostEqual(z * n, h[0, 0])
            self.assertAlmostEqual(links.link_strength(h), links.link_strength(h.T))

    def test_odds(self):
        rng = np.random.default_rng(4008)
        tables = rng.integers(1, 200, (400, 4))
        x, y = rng.random((2, len(tables)))
        a, b, c, d = tables.T
        z = links.overlap(x, y, np.log(a * d / (b * c)))
        expected = [
            i * fixed_odds(row, i, j)[1] for row, i, j in zip(tables, x, y, strict=True)
        ]
        np.testing.assert_allclose(z, expected, rtol=0, atol=2e-15)

    def test_boundary(self):
        x, y = np.meshgrid([0.0, 0.00001, 0.25, 0.75, 1.0], [0.0, 0.5, 0.99, 1.0])
        z = links.overlap(x, y, np.array([-1e6, -1, 0, 1, 1e6])[:, None, None])
        np.testing.assert_allclose(z[0], np.maximum(0, x + y - 1), atol=1e-15)
        np.testing.assert_allclose(z[-1], np.minimum(x, y), atol=1e-15)
        np.testing.assert_array_equal(z[2], x * y)
        self.assertTrue((np.diff(z, axis=0) >= -1e-15).all())

    def test_missing_and_errors(self):
        h = links.pair_tables([[2, 2]])[0]
        for fn in (links.readable, links.link_strength):
            with self.assertRaises(ValueError):
                fn(h)
        lo, hi = links.odds_interval(h)
        self.assertAlmostEqual(lo, -log(3))
        self.assertAlmostEqual(hi, log(3))
        for bad in ([], [[3, 0]], [[0]], [[0, -1]], [[1.0, 2.0]], [[0, 0], [2, 3]]):
            with self.assertRaises(ValueError):
                links.pair_tables(bad)
        for weights in ([0], [-1], [1.5], [1, 1], [links.LIMIT + 1]):
            with self.assertRaises(ValueError):
                links.pair_tables([[0, 1]], weights)
        for bad in (
            [1, 2],
            -np.ones((3, 3), int),
            np.zeros((3, 2), int),
            np.zeros((3, 3), float),
        ):
            with self.assertRaises(ValueError):
                links.odds_interval(bad)
        for args in (
            (0, 1, np.inf),
            (0, 1, np.nan),
            (0, 1.01, 0),
            (-1, 0, 0),
            (0, np.nan, 0),
        ):
            with self.assertRaises(ValueError):
                links.overlap(*args)
