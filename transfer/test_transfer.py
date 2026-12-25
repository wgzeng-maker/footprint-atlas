"""Tests of matching probabilities, observed target masks and overlap balance."""

import unittest
from itertools import permutations
from collections import Counter
from types import SimpleNamespace
import numpy as np
import verify
import balance
import run


class TransferTests(unittest.TestCase):
    def test_inclusion_probability_from_every_pairing_order(self):
        for n in range(2, 8):
            counts = Counter()
            total = 0
            for order in permutations(range(n)):
                counts.update(tuple(sorted(q)) for q in zip(order[::2], order[1::2]))
                total += 1
            self.assertEqual(len(counts), n * (n - 1) // 2)
            for c in counts.values():
                self.assertAlmostEqual(c / total, verify.probability(n))

    def test_four_calls_required_and_no_untied_signal(self):
        offsets = [-191, -42, -41, -40, -39, -38, 38, 39, 40, 41, 42, 191]
        c = np.array(
            [
                [1, 1, 1, 1, 1, 0, 1, 1, 1, 0, 0, 0],
                [0, 1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 1],
            ],
            int,
        )
        w = SimpleNamespace(
            p=np.array(offsets) + 1024,
            key="test",
            x=c,
            index=np.arange(2),
            info=dict(chrom="example"),
        )
        beta = np.array([5, 0, 0, 0, 0, 0.0])
        r, _ = run.inspect(w, "active", "complete", beta)
        self.assertEqual(r["scored"], 1)
        self.assertAlmostEqual(r["forecast"], 0)
        z, used, mass = verify.pair_data(w, "active", "complete", r, beta)
        self.assertEqual((used, mass), (1, 1))
        self.assertEqual(z[0, 0], 4)
        for i, j in [(0, 0), (1, 0), (0, -1), (1, -1)]:
            value = c[i, j]
            c[i, j] = -1
            r, _ = run.inspect(w, "active", "complete", beta)
            self.assertEqual(r["status"], "no_joint_calls")
            c[i, j] = value
        c[1] = c[0]
        r, _ = run.inspect(w, "active", "complete", beta)
        self.assertEqual(r["tied"], 1)
        self.assertFalse(r["scored"])

    def test_overlap_moments_and_constant_feature(self):
        rng = np.random.default_rng(981)
        x = rng.normal(size=(500, 6))
        x[:210] += 0.3
        x[:, -1] = 1
        a, b = balance.weights(x, 210)
        self.assertTrue((a > 0).all() and (b > 0).all())
        np.testing.assert_allclose(a @ x[:210], b @ x[210:], atol=1e-9)
        np.testing.assert_allclose([a.sum(), b.sum()], [1, 1])
        with self.assertRaises(ValueError):
            balance.weights(x, 0)
