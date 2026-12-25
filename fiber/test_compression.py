"""Held-out prediction, exact matching and guard tests using small constructions."""

import unittest
import numpy as np
import compression
import matched
import pool


class CompressionTests(unittest.TestCase):
    def test_mse_split(self):
        truth = np.array([[1, 0], [1, 1]])
        self.assertEqual(
            compression.loss(np.zeros_like(truth), truth), (0.75, 0.625, 0.125)
        )

    def test_training_only_predictions(self):
        x = np.array([[0.1, 0.2]] * 5 + [[0.9, 0.7]] * 4)
        y = np.array([[0.0, 1.0]] * 5 + [[1.0, 0.0]] * 4)
        labels = np.repeat([0, 3], [5, 4])
        (site, state, full), used = compression.predict(x, labels, y, x, labels)
        np.testing.assert_equal(used, np.r_[np.ones(5), np.zeros(4)])
        np.testing.assert_equal(state[:5], y[:5])
        np.testing.assert_equal(state[5:], site[5:])
        np.testing.assert_allclose(full, y, atol=1e-12)
        (_, _, constant), _ = compression.predict(x * 0 + 0.1, labels, y, x, labels)
        np.testing.assert_allclose(constant, site, atol=1e-12)

    def test_side_flip_and_band_limits(self):
        x = np.array([[0.1, 0.9], [0.6, 0.2], [0.8, 0.8]])
        for mode in pool.INPUTS:
            np.testing.assert_equal(
                pool.features(x, 0, mode), pool.features(x[:, ::-1], 1, mode)
            )
        pos = np.array([-512, -448, -129, 129, 192, 193, 511])
        masks = {(s, b): j for s, b, j in pool.masks(pos)}
        np.testing.assert_equal(sum(masks.values()), np.ones(len(pos)))
        np.testing.assert_equal(pos[masks[1, 0]], [129, 192])
        np.testing.assert_equal(pos[masks[0, 5]], [-512])
        with self.assertRaises(ValueError):
            pool.evaluate({"R": None}, {"R": None}, "example")

    def test_training_coefficients_recover_noiseless_slope(self):
        # Output equals the fraction on the same side, at all distances.
        rng = np.random.default_rng(81)
        x = rng.random((60, 2))
        y = np.repeat(x, 6, axis=1)
        d = dict(
            x=x,
            y=y,
            pos=np.r_[-np.arange(129, 512, 64), np.arange(129, 512, 64)],
            version=np.repeat([0, 1], 30),
            rev=np.arange(60) % 2,
        )
        beta = pool.fit({"case": d})
        for b in range(6):
            np.testing.assert_allclose(beta["fractions", b], [1, 0], atol=1e-12)
        h = pool.predict(beta, x[:40], y[:40], x[40:], d["pos"])
        np.testing.assert_allclose(h["fractions"], y[40:], atol=1e-12)
        np.testing.assert_allclose(h["both"], y[40:], atol=1e-12)
        np.testing.assert_allclose(beta["level", -1], [1], atol=1e-12)

    def test_matched_totals_and_mirrored_guard(self):
        x = np.full((8, 1024), -1, dtype=np.int8)
        # Two groups of four. Row 0 has four on the left, three on the right.
        # Row 1 has three on the left, four on the right. Both have HH.
        for j in range(len(x)):
            x[j, 400:405] = [1, 1, 1, 1 - j % 2, 0]
            x[j, 640 - 4 : 641] = [1, 1, 1, j % 2, 0]
            x[j, 312] = 1 - j % 2
            x[j, 712] = j % 2
            x[j, 300] = 1  # the opposite coordinate is missing
        data = dict(
            calls=x, keys=np.arange(8), version=np.repeat([0, 1], 4), rev=np.zeros(8)
        )
        q = matched.pairs(data)
        self.assertEqual(q["pairs"], 4)
        self.assertEqual(q["tied"], 0)
        self.assertEqual(q["sites"].sum(), 1)
        np.testing.assert_allclose(q["x"], 0.4)
        np.testing.assert_allclose(q["y"][:, 1], 2)
        rec, _ = matched.detail(q, np.full(6, 5), "all")
        self.assertAlmostEqual(rec["gain"], 4)
        self.assertIsNone(matched.detail(q, np.full(6, 5), "far"))
        data["rev"] = np.arange(8) % 2
        separated = matched.pairs(data)
        self.assertEqual(separated["tied"], 4)
        data["keys"][:] = 0
        with self.assertRaises(ValueError):
            matched.pairs(data)

    def test_randomization_counts_ties(self):
        rng = np.random.default_rng(71)
        self.assertEqual(matched.probability(np.zeros(4), rng, 100), 1)
        self.assertAlmostEqual(
            matched.probability(np.array([1.0, 1.0]), rng), 0.25, delta=0.015
        )
