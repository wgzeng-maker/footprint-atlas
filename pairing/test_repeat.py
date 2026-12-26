"""Check batch boundaries, retention and scoring using very small fixtures."""

import unittest

import numpy as np

from . import features, nominate, repeat


class Repeats(unittest.TestCase):
    def test_boundaries(self):
        x = np.arange(192)[:, None]
        extra = np.arange(192, 500)[:, None]

        def span(key):
            return [(r[0, 0], r[-1, 0]) for r in repeat.blocks(key, x, extra)]

        self.assertEqual(span("W90"), [(0, 63), (64, 127), (128, 191)])
        self.assertEqual(span("R01"), [(48, 239), (240, 431)])
        self.assertEqual(span("R03"), [(0, 191), (192, 383)])

    def test_systematic_only(self):
        x = np.array([[0.25, -0.50, 0.125]] * 3)
        a, b = repeat.stability(x)
        self.assertEqual(a, b)
        self.assertEqual(
            repeat.stability(np.array([[0.0, 1.0], [1.0, 0.0]])), (0.0, 0.5)
        )

    def test_rank_and_retention(self):
        rng = np.random.default_rng(1)
        positions = np.arange(12) * 60
        x = np.repeat(np.array([[0] * 12, [1] * 12]), 20, axis=0)
        z = features.make("W70", "chr8", positions, rng.integers(0, 2, (64, 12)), x)
        raw = np.zeros(z.n)
        base = np.full(z.n, 500_000)
        block = []
        for add in (-200_000, -100_000, -200_000):
            block.append((np.array([base, base + add]), raw))
        records, scores = repeat.panel(z, block)
        self.assertEqual(len(records), nominate.TARGET)
        self.assertEqual(scores["all_n"], 66)
        self.assertAlmostEqual(scores["top_first_full"], 0.49)
        self.assertAlmostEqual(scores["all_later_full"], 0.65**2)
        result = next(repeat.summary(records, [scores]))
        self.assertEqual(result["repeats"], 10)
        self.assertEqual(result["same"], 10)
        self.assertEqual(result["half_all"], 5)
        self.assertAlmostEqual(result["fraction"], 0.75)
        block[-1][0][1, :] = 800_000
        newer, _ = repeat.panel(z, block)
        self.assertEqual(newer[0]["half_all"], 0)
        self.assertAlmostEqual(newer[0]["retained"], -0.1)
