"""Fix directions and pair identities before evaluating subsequent simulated draws."""

import unittest
import numpy as np

from footprint_atlas import pair_repeat as test


def counts(diagonal, size=32):
    return np.array(
        [[1, 1]] * diagonal
        + [[1, 0]] * (size - diagonal)
        + [[0, 1]] * (32 - diagonal)
        + [[0, 0]] * (32 - size + diagonal)
    )


def examine(later):
    a = np.vstack([counts(16)] * 3)
    b = np.vstack([counts(28), counts(28), later])
    return test.inspect(a, b, [8, 32], 10)[0]


class Check(unittest.TestCase):
    def test_fixed(self):
        for later, expected in (
            (counts(28), "linked"),
            (counts(16), "direction"),
            (counts(4), "direction"),
            (counts(19), "smaller"),
        ):
            rows = examine(later)
            self.assertTrue(all(r["outcome"] == expected for r in rows))
            self.assertTrue(all(r["left"] == 8 and r["right"] == 32 for r in rows))

    def test_partly_repeat(self):
        rows = examine(counts(0, 0))
        self.assertEqual(rows[1]["outcome"], "few")
        self.assertEqual(rows[1]["third_n"], 0)
        self.assertIsNone(rows[1]["third_delta"])
        self.assertIsNone(rows[1]["third_stage"])
        self.assertEqual(rows[2]["outcome"], "direction")

    def test_margins_can_be_sufficient(self):
        rows = examine(np.ones((64, 2), dtype=np.int64))
        self.assertEqual(rows[0]["third_stage"], 1)
        self.assertEqual(rows[0]["outcome"], "repeated")
        # Both original margins were 50%. The original conditional could
        # still be 100% until the original pairing is restored.
        self.assertEqual(rows[1]["third_stage"], 2)
        self.assertEqual(rows[1]["third_keep"], "original")
        self.assertEqual(rows[1]["outcome"], "linked")
        self.assertEqual(rows[3]["outcome"], "direction")

    def test_empty_and_original_only(self):
        x = np.zeros((192, 2), dtype=int)
        rows, choices = test.inspect(x, x, [4, 6], 10)
        self.assertFalse(choices)
        self.assertTrue(all(r["outcome"] == "none" for r in rows))
        a = np.tile(counts(1), (3, 1))
        b = np.ones_like(a)
        rows, choices = test.inspect(a, b, [4, 6], 60)
        self.assertEqual(rows[0]["pilot_stage"], 2)
        self.assertEqual(rows[0]["pilot_keep"], "original")
        reversed_rows, _ = test.inspect(b, a, [4, 6], 60)
        self.assertEqual(reversed_rows[0]["pilot_keep"], "alternative")
        self.assertEqual(rows[0]["outcome"], "linked")

    def test_either_or_both(self):
        # Each intersection can range from 0 to 32. At opposite extremes
        # neither packed count alone rules out equality of the two versions.
        x, y = counts(0), counts(32)
        result, _ = test.inspect(np.tile(x, (3, 1)), np.tile(y, (3, 1)), [4, 6], 10)
        self.assertEqual(result[0]["pilot_keep"], "both")
        # Original intersection may be 0 to 22. Alternative may be 20 to 42.
        # At 0 and 42, keeping either one guarantees a shift.
        x = np.array([[0, 0]] * 20 + [[1, 0]] * 22 + [[0, 1]] * 22)
        y = np.array([[1, 1]] * 42 + [[0, 0]] * 22)
        result, _ = test.inspect(np.tile(x, (3, 1)), np.tile(y, (3, 1)), [4, 6], 10)
        self.assertEqual(result[0]["pilot_keep"], "either")

    def test_tied_fractions_and_support(self):
        # Both deltas are exactly one fifth. Either sign may be selected.
        a = np.array([[18, 36, 9, 1], [20, 24, 12, 8]])
        b = np.array([[16, 38, 7, 3], [24, 20, 8, 12]])
        m = test.measure(a, b, "within", 15)
        self.assertEqual(m.choose(5), 0)
        self.assertEqual(m.choose(16), 1)
        self.assertIsNone(m.choose(32))

    def test_bad_input(self):
        x = np.ones((192, 3), dtype=int)
        for y, p, t in [
            (x[:-1], [1, 2, 3], 10),
            (x, [1, 1, 2], 10),
            (x, [1, 2, 3], 0),
            (-x, [1, 2, 3], 5),
        ]:
            with self.assertRaises(ValueError):
                test.inspect(x, y, p, t)
