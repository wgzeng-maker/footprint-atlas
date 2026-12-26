"""Direct likelihood, invariances and chromosome isolation for held predictions."""

from itertools import product
from math import exp, fsum, log2
import unittest

import numpy as np

from footprint_atlas import conditional_forecast as cf
from . import spacing


class Conditional(unittest.TestCase):
    def test_likelihood_derivatives(self):
        tables = list(product(range(4), repeat=4))
        z = np.random.default_rng(2389).normal(size=(len(tables), 3))
        theta = np.array([0.14, 0.7, -0.52])
        fitting = spacing.Conditional(tables)
        loss, d, h = fitting.objective(z, theta)
        values = [
            cf.evaluate(row, float(t), 0)["bits_matching"]
            for row, t in zip(tables, z @ theta, strict=True)
        ]
        self.assertAlmostEqual(loss, 0.5 * (theta @ theta) - cf.LN2 * fsum(values))
        for j, step in enumerate(np.eye(3) * 1e-5):
            a, da, _ = fitting.objective(z, theta - step)
            b, db, _ = fitting.objective(z, theta + step)
            self.assertAlmostEqual((b - a) / 2e-5, d[j], places=6)
            np.testing.assert_allclose((db - da) / 2e-5, h[j], rtol=1e-7, atol=1e-7)
        self.assertGreaterEqual(np.linalg.eigvalsh(h).min(), 1.0)

    def test_offset_empty_and_columns(self):
        raw = np.array([[1.0, 1.0, e] for e in range(8)])
        empty = spacing.Conditional([(0, 0, 0, 0)] * 8)
        self.assertEqual(max(abs(spacing.fit(raw, empty).forecast(raw))), 0)
        like = spacing.Conditional([(8, 3, 2, 7)] * 8)
        result = spacing.fit(raw, like)
        self.assertGreater(result.beta[0], 0)
        np.testing.assert_allclose(
            result.forecast(raw), raw @ result.unscaled(), atol=1e-10
        )
        self.assertAlmostEqual(result.beta[1], 0)
        self.assertAlmostEqual(result.beta[2], 0)

    def test_design(self):
        for bp in (7, 15, 27, 30, 45, 60, 75, 100):
            x = spacing.features(bp, 0.42, -0.3)
            self.assertEqual(x[0], 1)
            self.assertAlmostEqual(x[1], log2(bp / 30))
            for h, f in zip([15, 30, 60], x[2:5], strict=True):
                self.assertAlmostEqual(f, max(0, log2(bp / h)))
            self.assertAlmostEqual(x[5] + x[6], 0.42)
            self.assertAlmostEqual(x[5] - x[6], -0.3)

    def test_no_fold_leak(self):
        rows = spacing.panel()
        held = set()
        for g, train, test in spacing.folds(rows):
            self.assertEqual(len(train) + len(test), 66 * 12)
            self.assertTrue(
                all(
                    z["library"] != g["library"] and z["chrom"] != g["chrom"]
                    for z in train
                )
            )
            self.assertTrue(
                all(
                    z["library"] == g["library"] and z["chrom"] == g["chrom"]
                    for z in test
                )
            )
            self.assertTrue(held.isdisjoint(map(id, test)))
            held.update(map(id, test))
        self.assertEqual(held, set(map(id, rows)))

    def test_combined_condition(self):
        a = (4, 3, 7, 5)
        b = (8, 4, 5, 9)

        def row(c, t):
            return dict(zip(("oo", "oP", "Po", "PP", "matching"), [*c, t], strict=True))

        r = spacing.contrast(row(a, 0.3), row(b, 1.7))
        shifted = spacing.contrast(row(a, 9.3), row(b, 10.7))
        reversed_ = spacing.contrast(row(b, 1.7), row(a, 0.3))
        for k in ("gain", "expected", "support"):
            self.assertAlmostEqual(r[k], shifted[k])
            self.assertAlmostEqual(r[k], reversed_[k])

        def overlap(c, t):
            lo, coef = cf.base(*cf.margins(c))
            return {i + lo: exp(v) for i, v in enumerate(cf.law(coef, t))}

        def conditioned(x, y):
            v = {k: x.get(a[-1] + b[-1] - k, 0) * p for k, p in y.items()}
            return v[b[-1]] / fsum(v.values())

        prob = conditioned(overlap(a, 0.3), overlap(b, 1.7))
        null = conditioned(overlap(a, 4.0), overlap(b, 4.0))
        self.assertAlmostEqual(log2(prob / null), r["gain"])
        self.assertGreater(r["expected"], 0)
        flat = spacing.contrast(row(a, 5), row(b, 5))
        self.assertEqual((flat["gain"], flat["expected"]), (0.0, 0.0))
