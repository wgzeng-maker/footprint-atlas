"""Direct enumeration of matching counts, symmetry and held separation."""

from itertools import combinations
from math import exp, fsum, log, log2
import unittest

import numpy as np

from footprint_atlas import conditional_forecast as cf
from . import transfer


class Counts(unittest.TestCase):
    def test_from_labelled_rows(self):
        for n in range(8):
            for x in range(n + 1):
                for y in range(n + 1):
                    for odds in (0.25, 1.0, 6.0):
                        lo, coef = cf.base(n, x, y)
                        obs = [0.0] * len(coef)
                        for chosen in combinations(range(n), y):
                            k = sum(j < x for j in chosen)
                            obs[k - lo] += odds**k
                        p = [a / fsum(obs) for a in obs]
                        np.testing.assert_allclose(
                            p, [exp(v) for v in cf.law(coef, log(odds))], atol=1e-14
                        )
                        for i, v in enumerate(p):
                            z = i + lo
                            s = cf.evaluate(
                                (n - x - y + z, y - z, x - z, z), log(odds), -log(odds)
                            )
                            self.assertAlmostEqual(s["bits_matching"], log2(v))
                            if x:
                                err = (
                                    abs(z - sum((lo + j) * p[j] for j in range(len(p))))
                                    * 100
                                    / x
                                )
                                self.assertAlmostEqual(s["error_matching"], err)
                            else:
                                self.assertIsNone(s["error_matching"])

    def test_proper_score(self):
        x, y, n = 7, 8, 13
        lo, coef = cf.base(n, x, y)
        truth = list(map(exp, cf.law(coef, 0.6)))
        gains = []
        for j in range(len(truth)):
            z = j + lo
            r = cf.evaluate((n - x - y + z, y - z, x - z, z), 0.6, -0.5)
            gains.append(r["gain_other"])
        self.assertAlmostEqual(
            sum(a * b for a, b in zip(gains, truth, strict=True)), r["kl_other"]
        )
        self.assertGreater(r["kl_other"], r["kl_shared"])
        self.assertGreater(r["optimal"], 0.5)
        self.assertLessEqual(r["optimal"], 1.0)

    def test_invariance(self):
        a, b, c, d = 2, 7, 1, 5
        direct = cf.evaluate((a, b, c, d), 1.2, -0.4)
        for t, scale in [((a, c, b, d), 1), ((b, a, d, c), -1), ((d, c, b, a), 1)]:
            opposite = cf.evaluate(t, scale * 1.2, scale * -0.4)
            for k in direct:
                if not k.startswith("error"):
                    self.assertAlmostEqual(opposite[k], direct[k])
        self.assertAlmostEqual(cf.log_odds([a, b, c, d]), log(a * d / (b * c)))
        self.assertAlmostEqual(cf.log_odds([0, 0, 4, 7], 0.5), log(7.5 / 4.5))

    def test_limits(self):
        for t in [(0, 0, 0, 0), (7, 4, 0, 0), (0, 0, 1, 8)]:
            r = cf.evaluate(t, -800.0, 800.0)
            self.assertEqual(
                (r["gain_other"], r["kl_shared"], r["optimal"]), (0, 0, 0.5)
            )
        for t in ((1.2, 4, 5, 1), (-2, 4, 5, 1), (1, 2)):
            with self.assertRaises(ValueError):
                cf.evaluate(t, 1.0, 0.0)
        for invalid in ((0, 1, 1, 1), (1,), (-1, 2, 4, 3)):
            with self.assertRaises(ValueError):
                cf.log_odds(invalid)
        with self.assertRaises(ValueError):
            cf.base(2, 2, 3)
        with self.assertRaises(ValueError):
            cf.law([0], float("nan"))

    def test_pair_order(self):
        for q in range(16):
            hist = [int(j == q) for j in range(16)]
            for i, j in combinations(range(4), 2):
                h = transfer.marginal(hist, i, j)
                self.assertEqual(h.index(1), int(f"{q:04b}"[i] + f"{q:04b}"[j], 2))

    def test_held_counts(self):
        x, y = np.random.default_rng(477).integers(0, 2, (2, 448, 2))
        primary, short, long = transfer.predictions(x, y)
        self.assertEqual([len(k[2][1]) for k in (primary, short, long)], [70, 1, 1])
        u = x.copy()
        u[128:256] = 0
        primary2, short2, long2 = transfer.predictions(u, y)
        self.assertEqual(primary, primary2)
        self.assertNotEqual(short2[2][1][0]["bits_other"], short[2][1][0]["bits_other"])
        self.assertEqual(
            long2[2][1][0]["bits_matching"], long[2][1][0]["bits_matching"]
        )
        self.assertEqual(short[2][0][0]["n"], 64)

        # The first 4 blocks train the first split. The other 4 train the last.
        def split(a, b):
            return transfer.forecast(
                [transfer.within.counts(z[a : a + 64]) for z in (x, y)],
                [transfer.within.counts(z[b : b + 64]) for z in (x, y)],
            )

        self.assertEqual([q[0] for q in primary[2]], split(0, 64))
        self.assertEqual([q[-1] for q in primary[2]], split(64, 0))

    def test_group_means_ignore_empty_rate(self):
        a = cf.evaluate((0, 0, 0, 0), 0, -1)
        b = cf.evaluate((1, 2, 3, 4), 0, -1)
        z = transfer.collapse([a, b])
        self.assertEqual((z["defined"], z["variable"], z["tables"]), (1, 1, 2))
        self.assertEqual(z["error_matching"], b["error_matching"])
        self.assertEqual(z["gain_other"], b["gain_other"] / 2)
