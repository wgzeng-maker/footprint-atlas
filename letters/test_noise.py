"""Check finite inference with exact fractions, including clustered sensitivity."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
import unittest

from patches.tables import data
from . import noise
from .recount import OUT


def direct(scores, b, p):
    d = F(p, 100)
    ds = [F(sum(scores[i : i + b]), b) for i in range(0, len(scores), b)]
    return sum(
        prod(1 + F(t, 32) * (s - d) / (1 + d) for s in ds) for t in noise.WEIGHTS
    ) / len(noise.WEIGHTS)


class Noise(unittest.TestCase):
    def test_exact_mixture(self):
        scores = [-1, 0, 0, 1, 1, 1, 0, 1, -1, 0, 1, 1]
        for b in (1, 2, 3, 4, 6):
            hist = Counter(sum(scores[i : i + b]) for i in range(0, 12, b))
            values = []
            for p in (-99, -51, -10, 0, 1, 10, 11, 25, 95, 100):
                x = F(*noise.mt(hist, b, p))
                self.assertEqual(x, direct(scores, b, p))
                values.append(x)
            self.assertEqual(values, sorted(values, reverse=True))

    def test_exact_level(self):
        # Distribution on -1,0,1 whose mean equals 0.1. All draws independent.
        w = {-1: F(1, 5), 0: F(1, 2), 1: F(3, 10)}
        for b in (1, 2, 4):
            mean = F(0)
            for seq in product(w, repeat=4):
                scores = Counter(sum(seq[i : i + b]) for i in range(0, 4, b))
                mean += F(*noise.mt(scores, b, 10)) * prod(w[z] for z in seq)
            self.assertEqual(mean, 1)

    def test_inversion_and_guards(self):
        for seq in ([-1] * 32, [1] * 32, [0] * 32, [-1, 0, 1, 1] * 8):
            for m in (1, 195, 1882780):
                for b in (1, 16):
                    d = noise.lower(seq, b, m)
                    self.assertLess(direct(seq, b, d + 1), 20 * m)
                    if d > -100:
                        self.assertGreaterEqual(direct(seq, b, d), 20 * m)
        with self.assertRaises(ValueError):
            noise.lower([1], 16, 195)
        with self.assertRaises(ValueError):
            noise.mt({2: 1}, 1, 0)
        with self.assertRaises(ValueError):
            noise.mt({0: 1}, 1, -100)

    def test_locked_outputs(self):
        z = data(OUT / "noise.csv")
        checks = [s for s in z if s["stage"] == "checks"]
        self.assertEqual(len(checks), 195)
        self.assertEqual(sum(int(s["row_pilot"]) >= 0 for s in checks), 2)
        self.assertEqual(sum(int(s["row_pilot"]) >= 10 for s in checks), 0)
        self.assertLess(max(int(s["block_pilot"]) for s in z), 0)
        rows = [s for s in z if s["window"] == "R01" and s["site"] == "923"]
        self.assertEqual([int(s["net"]) for s in rows], [31, 132, 101])
        self.assertEqual([int(s["row_all"]) for s in rows], [-9, 12, 11])
        for s in z:
            self.assertEqual(int(s["gain"]) - int(s["loss"]), int(s["net"]))
            for unit in ("row", "block"):
                self.assertLessEqual(int(s[unit + "_all"]), int(s[unit + "_pilot"]))

    def test_contamination_limit(self):
        # Any test of one preassigned contrast at <=.05/195 has <2.76% power
        # at 28 independent blocks when the alternative mean is 30 points,
        # if all within-block dependence and block laws are allowed.
        r = F(110, 130)
        self.assertEqual(r * F(3, 10) - (1 - r), F(1, 10))
        power = F(1, 20 * 195) / r**28
        self.assertTrue(F(275, 10000) < power < F(276, 10000))

    def test_marginal_reversal(self):
        observed = [(15, 206, 9, 90), (55, 83, 31, 151)]
        below = [(24, 197, 0, 99), (0, 138, 86, 96)]
        above = [(0, 221, 24, 75), (86, 52, 0, 182)]

        def margins(z):
            return [(a + b + c + d, c + d, b + d) for a, b, c, d in z]

        def change(z):
            return (z[1][0] + z[1][3]) - (z[0][0] + z[0][3])

        self.assertEqual(margins(observed), margins(below))
        self.assertEqual(margins(observed), margins(above))
        self.assertEqual(list(map(change, [observed, below, above])), [101, -27, 193])
