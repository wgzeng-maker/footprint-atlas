"""Check validation splits and show that a third position can change pair odds."""

from fractions import Fraction as F
import unittest
import numpy as np
from . import compare as c
from . import run


class Estimators(unittest.TestCase):
    def test_third_site(self):
        def table(probability):
            # Both sites are independent inside either context.
            high = F(9, 10)
            low = F(1, 10)
            return (
                probability * high**2 + (1 - probability) * low**2,
                high * low,
                high * low,
                probability * low**2 + (1 - probability) * high**2,
            )

        def odds(p):
            a, b, d, e = table(p)
            return a * e / (b * d)

        self.assertEqual(odds(1), odds(0))
        self.assertEqual(odds(1), 1)
        self.assertNotEqual(odds(F(1, 2)), odds(F(1, 10)))

    def test_unchanged_and_reversal(self):
        p = np.arange(8) * 70

        def make(reverse):
            x = np.tile(np.array([[0] * 8, [1] * 8]), (96, 1))
            y = x.copy()
            if reverse:
                y[:, ::2] = 1 - y[:, ::2]
            return c.make("W04", "fixture", "chr8", "primary", 1, p, x, y, x)

        r = make(False)
        self.assertTrue(np.all(r.x == 0))
        params = c.fit([r], "chr16")
        self.assertTrue(all(np.all(x == 0) for x in c.predict(r, params).values()))
        with self.assertRaises(ValueError):
            c.fit([r], "chr8")
        r = make(True)
        params = c.fit([r], "chr16")
        f = c.predict(r, params)
        self.assertTrue(np.all(f["sites"] == 0))
        self.assertTrue(np.all(f["original"] == 0))
        self.assertEqual(params["scaled"], 1.0)
        part = next(c.measure(r, f))
        self.assertGreater(part["direct"], 0)
        self.assertGreater(part["combined"], 0)
        candidate = c.candidates(r, f)
        self.assertEqual((candidate["left"], candidate["right"]), (0, 70))
        self.assertGreater(candidate["aligned"], 0)

    def test_moments_equal_region_weight(self):
        def item(w, v):
            return dict(
                view="primary",
                window=w,
                chrom="chr8",
                pairs=10,
                positive=1,
                **{k: v for k in run.KEYS},
            )

        out = list(run.by_window([item("W44", 2), item("W44", 6), item("W54", 10)]))
        self.assertEqual([a["weight"] for a in out], [4, 10])
