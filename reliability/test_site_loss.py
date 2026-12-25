"""Exhaustively check the random-mask comparison on small artificial tables."""

import itertools
import unittest
from collections import Counter
from fractions import Fraction

import numpy as np

from logic import APART, TOGETHER
from project import OUT, panel
from site_loss import chance, mapped
from witness import Moves


def brute(a, b, c, d):
    # Enumerate every hidden set. Try all values for every hidden entry
    # including changes that cannot help to eliminate the initial direction.
    start, swapped = np.r_[a, c], np.r_[b, d]
    masks = list(itertools.product((0, 1), repeat=len(start)))
    passes = Counter()
    for mask in masks:
        selected = np.flatnonzero(mask)
        for replacement in itertools.product((0, 1), repeat=len(selected)):
            state = start.copy()
            flip = selected[np.flatnonzero(replacement)]
            state[flip] = swapped[flip]
            x, y = state[: len(a)], state[len(a) :]
            if not np.any(x) or not np.any(y):
                continue
            if (x == TOGETHER).sum() * (y > 0).sum() <= (y == TOGETHER).sum() * (x > 0).sum():
                passes[len(selected)] += 1
                break
    return passes


class ConditionalRisk(unittest.TestCase):
    def test_all_fills(self):
        rng = np.random.default_rng(5081)
        done = 0
        while done < 60:
            a, b, c, d = rng.integers(0, 3, (4, 3))
            if (a == TOGETHER).sum() * (c > 0).sum() <= (c == TOGETHER).sum() * (a > 0).sum():
                continue
            upper, lower = Moves(a, b, TOGETHER), Moves(c, d, APART)
            expected = brute(a, b, c, d)
            for q in (Fraction(0), Fraction(1, 7), Fraction(3, 5), Fraction(1)):
                ans = sum((q**k) * (1 - q) ** (6 - k) * v for k, v in expected.items())
                self.assertEqual(chance(upper, lower, q), ans)
            done += 1

    def test_empty_group(self):
        a, b = np.array([2]), np.array([0])
        c, d = np.array([1]), np.array([0])
        upper, lower = Moves(a, b, TOGETHER), Moves(c, d, APART)
        self.assertEqual(chance(upper, lower, Fraction(1)), 0)
        self.assertIsNone(chance(upper, lower, None))
        with self.assertRaises(ValueError):
            chance(upper, lower, Fraction(-1))

    def test_matches_observations(self):
        grids = mapped()
        links = panel.read(OUT / "loss_links.csv")
        positions = panel.read(OUT / "loss_sites.csv.gz")
        self.assertEqual(len(grids), 110)
        self.assertEqual(len({r["window"] for r in links}), 14)
        self.assertEqual(len(links), 32)
        self.assertEqual(len(positions), 2124)
        for r in positions:
            w = grids[r["window"]]
            i, j, k = [
                np.flatnonzero(w.p == int(r[key])).item() for key in ("left", "right", "site")
            ]
            paired = (w.x[:, [i, j]] != -1).all(1)
            self.assertEqual(int(paired.sum()), int(r["visible_rows"]))
            self.assertEqual((w.x[paired, k] < 0).sum(), int(r["visible_missing"]))
            self.assertEqual((w.x[:, k] < 0).sum(), int(r["all_missing"]))
            self.assertLessEqual(float(r["loss_10"]), float(r["loss_25"]))
            self.assertEqual(bool(r["minimum"]), float(r["loss_10"]) > 0)
        case = next(r for r in links if r["window"] == "R06")
        self.assertEqual((case["min_site"], case["site_visible"]), ("1178", "1253"))
        self.assertEqual(
            (case["min_missing"], case["missing"], case["visible_rows"]), ("8", "18", "117")
        )
        self.assertEqual(sum(int(r["min_is_max"]) for r in links), 8)
        self.assertEqual(sum(r["chosen_minimum"] != r["minimum"] for r in links), 9)
        self.assertEqual(sum(float(r["max_loss_visible"]) >= 0.1 for r in links), 2)
        self.assertEqual(sum(float(r["max_loss_all"]) >= 0.1 for r in links), 14)
