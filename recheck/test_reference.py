"""Test identifiability, forecast leakage, and actual occupancy of omitted windows."""

from fractions import Fraction as F
from itertools import product
from math import comb, exp
import unittest

import numpy as np

from . import reference, same, witness, span, predict, extra, audit


class Forecasts(unittest.TestCase):
    def test_mass(self):
        for a, b, c, d in product(range(4), repeat=4):
            r, s = c + d, b + d
            n = a + b + c + d
            weights = reference.law((a, b, c, d))
            vals = {k + d: exp(v) for k, v in weights.items()}
            for j in range(max(0, r + s - n), min(r, s) + 1):
                self.assertAlmostEqual(
                    vals[j] / sum(vals.values()),
                    comb(r, j) * comb(n - r, s - j) / comb(n, s),
                )

    def test_support_threshold_and_order(self):
        # Strong joint change across equal margins, exactly ten points.
        h = (3, 7, 7, 3)
        g = (4, 6, 6, 4)
        a, b = extra.limits(h), extra.limits(g)
        self.assertEqual(audit.evaluate(a, b, 10), "3")
        self.assertEqual(audit.evaluate(a, b, 11), "")
        self.assertEqual(audit.evaluate(a, a, 5), "0")
        self.assertEqual(audit.evaluate(extra.limits((5, 0, 0, 0)), b, 5), "")
        self.assertEqual(
            audit.evaluate(extra.limits((0, 0, 10, 0)), extra.limits((0, 0, 9, 1)), 5),
            "1",
        )
        self.assertEqual(
            audit.evaluate(extra.limits((0, 5, 5, 0)), extra.limits((0, 3, 2, 5)), 5),
            "2",
        )

    def test_no_later_edit_leakage(self):
        first, second, before = (2, 3, 5, 1), (5, 1, 4, 3), (1, 5, 2, 7)
        y, z = (1, 8, 8, 1), (8, 1, 1, 8)
        a, b = (predict.forecasts(first, second, before, row) for row in (y, z))
        self.assertNotEqual(predict.conditional(y), predict.conditional(z))
        self.assertEqual(set(a), set(predict.MODELS))
        for k in a:
            self.assertAlmostEqual(a[k], b[k], places=13)

    def test_leave_entire_window_out(self):
        draws = {w: {"WT": {1: 7, 2: 3, 3: 8, 4: 10}} for w in ("A", "B", "C")}
        full = [
            dict(
                window=w,
                left=i,
                right=j,
                both=12,
                n=6,
                rows=12,
                low=0,
                high=1,
                cells=f"{v}|{6 - v}|{6 - v}|{v}|0|0|0|0|0",
            )
            for w, v in (("A", 1), ("B", 4), ("C", 2))
            for i, j in ((1, 2), (3, 4))
        ]
        shifted = [
            dict(r, cells="6|0|0|6|0|0|0|0|0") if r["window"] == "A" else r
            for r in full
        ]
        x, y = [list(reference.held_out(z, draws, 192)) for z in (full, shifted)]
        for j in (0, 1):
            self.assertNotEqual(x[j]["target"], y[j]["target"])
            for name in reference.NAMES:
                self.assertAlmostEqual(x[j][name], y[j][name], places=12)
                self.assertAlmostEqual(
                    x[j][name + "_strength"], y[j][name + "_strength"], places=12
                )
        self.assertNotAlmostEqual(x[2]["paired"], y[2]["paired"])
        with self.assertRaises(ValueError):
            list(reference.held_out(full, draws, 192, dict.fromkeys(draws, "same")))

    def test_cut_preserves_unknowns(self):
        q = [(1, 0), (1, 0), (-1, 1), (-1, -1)]
        x, y = np.array(q).T
        self.assertEqual(same.ledger(x, y), (0, 0, 2, 0, 0, 0, 0, 1, 1))
        self.assertEqual(same.quota(x), 2)
        obs = {1: np.array([0, -1, -1, 0]), 2: x, 3: y, 4: np.array([-1, 1, -1, 0])}
        self.assertEqual(same.spanning(obs, 2, 3).tolist(), [True, True, False, True])

    def test_rounding_guard(self):
        self.assertEqual(witness.fixed("0.4567891"), 4567891)
        for v in ("0.00000001", "-0.1", "1.1"):
            with self.assertRaises(ValueError):
                witness.fixed(v)


class SharedBlank(unittest.TestCase):
    def test_shared_ends(self):
        calls = {1: np.array([1, 0, 1, 0]), 2: np.array([1, 0, -1, -1])}
        group = {(1, 2): (5000000, 10000000)}
        z = same.statistic(*group[1, 2], same.ledger(*calls.values()))
        self.assertEqual(z[:6], (2, 1, 2, -50, 50, 0))
        for sign in (-1, 1):
            out = {(1, 2): dict(n=z[0], low=z[3], high=z[4], cuts=z[-1])}
            self.assertEqual(same.fill(calls, group, out, sign), sign * 50)
            a = witness.solve(calls, group, sign)
            self.assertEqual(witness.confirm(calls, a, group, sign), 5000000)
            a[1][0] = 0
            with self.assertRaisesRegex(ValueError, "Changed observation"):
                witness.check_calls(calls, a)

    def test_two_pairs_cannot_both_win(self):
        # Two identical left columns share one right column. The unknown
        # right cell is needed for incompatible extremes at these forecasts.
        calls = {
            0: np.array([1, 1]),
            1: np.array([1, 1]),
            2: np.array([1, -1]),
            3: np.array([1, 1]),
        }
        group = {(0, 2): (5000000, 10000000), (1, 2): (10000000, 5000000)}
        self.assertIsNone(witness.solve(calls, group, 1))
        for sign in (-1, 1):
            z = span.check(calls, group, sign)
            self.assertEqual(z["certified"], 1)
            self.assertEqual(z["outer_sum"], sign * 100)
            self.assertEqual(z["guarantee_sum"], 0)

    def test_one_group_bound_by_exhaustion(self):
        obs = {
            0: np.ones(5, int),
            1: np.array([1, 1, 0, -1, -1]),
            2: np.array([0, 1, 1, -1, 0]),
            3: np.ones(5, int),
        }
        a, b = 3100000, 8200000
        gains = [
            same.gain(F(1 + i * j, 2 + i + k), a, b)
            for i, j, k in product((0, 1), repeat=3)
        ]
        for sign, which in [(-1, min), (1, max)]:
            z = span.check(obs, {(1, 2): (a, b)}, sign)
            self.assertEqual(z["guarantee_sum"], which(gains))
