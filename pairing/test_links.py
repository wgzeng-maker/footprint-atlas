"""Small direct checks of ranking, conditional tails and retaining the blind pairs."""

from fractions import Fraction as F
from itertools import combinations, product
import unittest

import numpy as np

from . import links, nominate


class PairSelection(unittest.TestCase):
    def test_greedy(self):
        ij = np.triu_indices(12, 1)
        ids = np.arange(len(ij[0]))[::-1]
        base = np.zeros(len(ids), dtype=int)
        full = np.full(len(ids), 30, dtype=int)
        full[0] = full[1] = 50
        full[4] = 60
        meas = np.ones(len(ids), dtype=int)
        meas[4] = 0

        def picked(*args):
            seq = nominate.select(ij, ids, base, full, *args)
            return [(ij[0][k], ij[1][k]) for k in seq]

        self.assertEqual(picked(), [(0, 5), (1, 2), (3, 4), (6, 7), (8, 9)])
        self.assertEqual(picked(meas), [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)])

    def test_table(self):
        x = np.array(
            [
                t
                for n, t in enumerate(product((0, 1, -1), repeat=2))
                for _ in range(n + 1)
            ]
        )
        self.assertEqual(links.tabulate(x), [1, 2, 4, 5, 3, 6, 7, 8, 9])

    def test_tail_by_reassignment(self):
        for cells in product(range(3), repeat=4):
            a, b, c, d = cells
            for mid in (F(2, 7), F(1, 2), F(5, 7)):
                # Fix all the left labels, redistribute the right labels directly.
                assignments = combinations(range(sum(cells)), b + d)
                overlaps = [sum(k < c + d for k in right) for right in assignments]
                masses = [(mid / (1 - mid)) ** k for k in overlaps]
                lo = sum(w for k, w in zip(overlaps, masses, strict=True) if k <= d)
                hi = sum(w for k, w in zip(overlaps, masses, strict=True) if k >= d)
                self.assertEqual(
                    links.tails(cells, mid), (lo / sum(masses), hi / sum(masses))
                )

    def test_winner_gaps_and_counts(self):
        answers = (F(1, 4), F(3, 4))
        fixed = [23, 2, 2, 23]
        same = links.compare(fixed + [0] * 5, *answers)
        reverse = links.compare(fixed + [0] * 5, *answers[::-1])
        self.assertEqual(same["support"], 1)
        self.assertEqual(same["sampling"], "full")
        self.assertEqual(same["robust"], "full")
        self.assertEqual(reverse["sampling"], "base")
        self.assertEqual(reverse["robust"], "base")
        self.assertAlmostEqual(same["gain"], -reverse["gain"])
        self.assertAlmostEqual(same["gain"], same["base_loss"] - same["full_loss"])
        mixed = links.compare(fixed + [0] * 4 + [50], *answers)
        self.assertEqual(mixed["sampling"], "full")
        self.assertEqual(mixed["robust"], "unresolved")
        self.assertEqual(mixed["gain"], same["gain"])
        blind = links.compare([0] * 8 + [100], *answers)
        self.assertFalse(blind["support"])
        for key in ("gain", "sampling", "robust", "measured", "p_full", "full_loss"):
            self.assertIsNone(blind[key])
        self.assertEqual((blind["minimum"], blind["maximum"]), (0, 1))
        few = links.compare([9, 0, 0, 10] + [0] * 5, *answers)
        self.assertEqual(few["support"], 0)
        self.assertIsNone(few["sampling"])
        self.assertEqual(few["measured"], 1)
        self.assertEqual(links.CUTOFF, F(1, 40000))
