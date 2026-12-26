"""Mechanism and counterexample tests for the published measurement analyses."""

from fractions import Fraction
from itertools import product
import unittest
import numpy as np

from footprint_atlas import dominance as d
from . import (
    all_pairs,
    edges,
    flanks,
    levels,
    paired,
    reporters,
    source,
    swap,
    terminal,
)


class Projection(unittest.TestCase):
    def test_different_intervals_can_cover_the_two_edges(self):
        landmarks = [((12,), (10, 14)), ((20,), (18, 22)), ((28,), (26, 30))]
        covered = source.coverage(landmarks, [(8, 10), (14, 16), (21, 22), (26, 30)])
        self.assertEqual(covered, (5, 1, 7))
        packed = source.compress(0, *covered)
        self.assertEqual(source.unpack(packed), (0, 5, 1, 7))
        with self.assertRaises(ValueError):
            source.compress(4, *covered)
        with self.assertRaises(ValueError):
            source.compress(0, 2, 0, 1)

    def test_only_both_unmarked_counts_as_yes(self):
        x = np.array(
            [[0, 2, 1, 1, 0, 0, 0], [1, 2, 1, 0, 0, 0, 0], [1, 1, 1, 1, 0, 0, 0]]
        )
        raw = reporters.hist(x, np.array([3, 2, 1]), 2)
        self.assertEqual(raw, ({0: 2, 1: 3, 3: 1}, {1: 3, 2: 2, 3: 1}, {1: 3, 3: 1}))
        self.assertEqual(
            reporters.hist(x, np.array([3, 2, 1]), 2, "count")[1], {2: 5, 3: 1}
        )
        self.assertEqual(
            reporters.hist(x, np.array([3, 2, 1]), 2, "individual")[2], {15: 1}
        )

    def test_same_difference_can_require_different_levels(self):
        a, b = d.counts({"0": 4, "1": 6}), d.counts({"0": 6, "1": 4})
        exact, high = levels.calibrate(
            a,
            b,
            True,
            dict(
                ok=(Fraction(3, 5), Fraction(2, 5)), high=(Fraction(1), Fraction(4, 5))
            ),
        )
        self.assertEqual(exact["error"], 0)
        self.assertEqual(high["from_difference"], 0)
        self.assertAlmostEqual(high["error"], 0.08)

    def test_missing_and_complete_limits_can_disagree(self):
        a, b = d.counts({"0": 1, "1": 3, "?": 6}), d.counts({"0": 3, "1": 1, "?": 6})
        r = edges.capacities(a, b)
        self.assertEqual(
            (r["monotone_low"], r["cc_monotone"], r["monotone"]),
            (0, Fraction(1, 2), Fraction(4, 5)),
        )

    def test_reading_the_footprint_requires_its_flanks(self):
        # One protected inner pair AND at least one accessible outside mark.
        cols = flanks.RULES["one_open"]
        low, high = flanks.limits(cols)
        for k, word in enumerate(product(range(3), repeat=4)):
            possible = []
            for x, b, c, y in product(*[(0, 1) if i == 2 else (i,) for i in word]):
                possible.append(b * c and not x * y)
            self.assertEqual((low[k], high[k]), (min(possible), max(possible)))

    def test_pairing_can_matter_with_identical_pair_summaries(self):
        def hist(words):
            h = np.zeros(81, dtype=int)
            for a, b, c, e in words:
                h[27 * a + 9 * b + 3 * c + e] += 1
            return flanks.vectors(h)

        a = hist([(0, 1, 1, 0), (1, 0, 0, 1)])
        b = hist([(0, 0, 0, 0), (1, 1, 1, 1)])
        for k in ("outer", "inner", "product"):
            np.testing.assert_array_equal(a[k], b[k])
        f = flanks.RULES["two_open"]
        self.assertEqual(
            (a["full"] @ f, b["full"] @ f, a["product"] @ f), (0.5, 0, 0.25)
        )

    def test_shared_prediction_limits(self):
        lo, hi = swap.improvement(0.6, (0.3, 0.5), (0.55, 0.65))
        self.assertAlmostEqual(lo, 0.05)
        self.assertAlmostEqual(hi, 0.3)
        lo, hi = swap.improvement(0.35, (0.3, 0.5), (0.55, 0.65))
        self.assertLess(hi, 0)


class Predictions(unittest.TestCase):
    def test_or_inverts_association_sign(self):
        a, b = (4, 8, 8, 4), (8, 4, 4, 8)
        x, y = paired.assess(a, b, "and", 1), paired.assess(a, b, "or", -1)
        self.assertEqual(x, y)
        self.assertEqual(x["observed"], Fraction(1, 6))
        self.assertEqual(x["expected"], 0)

    def test_wider_grid_includes_another_edit_neighborhood(self):
        class Example:
            positions = {"WT": np.array([4, 9, 14, 17, 23, 25])}
            uncertain = (25,)

        indices, sites = all_pairs.make_grid(Example(), 9)
        self.assertEqual(sites.tolist(), [17, 23])
        self.assertEqual(indices.tolist(), [3, 4])

    def test_focused_example(self):
        r = next(c for c in terminal.gallery()["edits"] if c["edit"] == "R01-G922C")
        z = terminal.manual(r, (882, 956))
        self.assertEqual(z["recorded"], [61, 13, 5, 11, 17, 4, 6, 1, 28])
        self.assertAlmostEqual(z["reserve"]["all_pairs"], 0.0681734622637)
        self.assertEqual(all_pairs.combine(z["reserve"]["ref"]), (546, 74, 106, 106))
        self.assertEqual(all_pairs.combine(z["reserve"]["alt"]), (66, 146, 186, 434))
        for invalid in [(956, 882), (882, 882), (882, 922), (882, 3000)]:
            with self.assertRaises(ValueError):
                terminal.manual(r, invalid)
