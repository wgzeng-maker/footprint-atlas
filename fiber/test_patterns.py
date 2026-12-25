"""Check that annotation and visualization preserve the evidence and the gaps."""

import unittest
import numpy as np

import patterns


class PatternTests(unittest.TestCase):
    def test_four_groups_and_half_inclusive(self):
        x = np.array([[0, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [1, 0, 0, 1]])
        left = np.array([True, True, False, False])
        np.testing.assert_equal(patterns.classify(x, left, ~left, 50), np.arange(4))
        np.testing.assert_equal(patterns.classify(x, left, ~left, 51), np.zeros(4))

    def test_decomposition_new_group_and_shared_labels(self):
        # 10 HH and 10 LL on one side, 20 LL on the other.
        state = np.repeat([3, 0, 0], [10, 10, 20])
        ver = np.repeat([0, 1], 20)
        x = np.repeat([1.0, 0.5, 0.1], [10, 10, 20])
        a, rows = patterns.cells(state, x, ver, np.arange(len(x)) % 2)
        self.assertAlmostEqual(a["common"], 0.5)
        self.assertAlmostEqual(a["within"], 0.5 * (0.5 - 0.1))
        self.assertAlmostEqual(a["remaining"], 0.5 * (1 - 0.1))
        self.assertAlmostEqual(a["difference"], 0.65)
        self.assertEqual(rows[3]["outer_alt"], "")
        self.assertEqual(rows[3]["alt"], 0)
        self.assertEqual(rows[1]["shared_mass"], 0)

    def test_variation_survives_when_counts_are_identical(self):
        # Same distribution of labels on both versions, different distant protection.
        state = np.tile(np.repeat(range(4), 10), 2)
        v = np.repeat([0, 1], 40)
        y = 1.0 - v
        a, rows = patterns.cells(state, y, v, np.arange(len(y)) % 2)
        self.assertTrue(all(s["delta"] == 0 for s in rows))
        self.assertAlmostEqual(a["within"], 1)
        self.assertAlmostEqual(a["remaining"], 0)

    def test_sparse_cells_and_label_reversal(self):
        rng = np.random.default_rng(28)
        for n in (8, 16, 100):
            version = np.repeat([0, 1], n)
            state = rng.integers(0, 4, len(version))
            out = rng.random(len(version))
            a, rows = patterns.cells(state, out, version, version)
            b, _ = patterns.cells(state, out, 1 - version, version)
            for k in ("within", "difference", "remaining"):
                self.assertAlmostEqual(a[k], -b[k])
            for r in rows:
                self.assertEqual(r["forward"], "")
                if r["ref"] < 5:
                    self.assertEqual(r["outer_ref"], "")

    def test_grid_exclusion_and_depth(self):
        calls = np.ones((20, 1024), np.int8)
        item = dict(
            seqs=["A" * 2048] * 2,
            calls=calls,
            version=np.arange(20) % 2,
            rev=np.repeat([0, 1], 10),
        )
        table, rows = patterns.describe("tiny", item)
        self.assertEqual(len(rows), 36)
        self.assertTrue(all(r["left"] == r["right"] == r["radius"] - 32 for r in table))
        calls[:, 480:545] = -1
        self.assertEqual(patterns.describe("tiny", item), (table, rows))
        # Losing just one observation at each affected site removes those
        # positions from this complete-case view, never imputing protection.
        calls[0, 545:573] = -1
        table, rows = patterns.describe("tiny", item)
        self.assertEqual(table[0]["right"], 4)
        self.assertEqual(
            [r["radius"] for r in table if r["status"] == "unresolved"], [64] * 3
        )
        self.assertEqual(len(rows), 24)
        self.assertTrue(all(r["radius"] > 64 for r in rows))
