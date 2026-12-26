"""Independent integer check of probability tilts and crossed power."""

from fractions import Fraction
from itertools import product
from math import comb
import unittest
import numpy as np
from footprint_atlas.triple_change import conditional_tail
from . import reserve


class TestReserve(unittest.TestCase):
    def test_both_directions(self):
        rng = np.random.default_rng(38126)
        for s, i in product((1, -1), range(35)):
            a, b = rng.multinomial(64, [1 / 8] * 8, 2)
            v = reserve.power(a, b, s)
            tail, minimum, k = conditional_tail(a, b, s)
            self.assertEqual(
                (v["tail"], v["minimum"], v["possibilities"]), (tail, minimum, k)
            )
            self.assertLessEqual(v["power2"], v["power4"])
            self.assertLessEqual(v["power4"], v["power10"])

    def test_tilt(self):
        for n in range(1, 8):
            a = [n, 0, 0, n, 0, n, n, 0]
            b = a[::-1]
            ref = [comb(n, k) ** 8 for k in range(n + 1)]
            vals = reserve.weights(a, b, 1)
            self.assertEqual(set(vals), set(range(-n, 1)))
            self.assertEqual([v // vals[0] for v in vals.values()], ref)
            for level in (Fraction(1, 10), Fraction(1, 20 * 742)):
                ans = reserve.power(a, b, 1, level)
                good = [k for k in range(n + 1) if sum(ref[k:]) <= level * sum(ref)]
                for odds in (2, 4, 10):
                    weights = [r * odds**k for k, r in enumerate(ref)]
                    self.assertAlmostEqual(
                        ans[f"power{odds}"],
                        sum(weights[k] for k in good) / sum(weights),
                    )


if __name__ == "__main__":
    unittest.main()
