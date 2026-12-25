"""The focal letter labels a class but cannot enter the spatial score."""

from itertools import permutations
import unittest

import numpy as np
import targets


def record():
    seq = "A" * 1024 + "C" + "T" * 1023
    x = np.zeros((20, 1024), np.int8)
    v = np.tile(np.repeat([0, 1], 5), 2)
    x[:, 0] = v
    x[:, -1] = 1 - v
    return dict(
        seqs=(seq, seq[:1024] + "G" + seq[1025:]),
        calls=x,
        version=v,
        rev=np.repeat([0, 1], 10),
    )


class FocalTests(unittest.TestCase):
    def test_all_substitution_types(self):
        for a, b in permutations("ACGT", 2):
            k = targets.opportunity(tuple("A" * 1024 + j + "T" * 1023 for j in (a, b)))
            self.assertEqual(
                k, ("neither", "one", "both")[sum(j in ("A", "T") for j in (a, b))]
            )

    def test_center_and_neighbors_do_not_enter(self):
        a = record()
        expected = targets.values(a, np.random.default_rng(43), 50)
        self.assertGreater(expected[0], 0.0)
        a["calls"][:, 480:545] = 1
        np.testing.assert_array_equal(
            expected, targets.values(a, np.random.default_rng(43), 50)
        )
        a["calls"][:, 0] = -1
        a["calls"][5, -1] = -1
        self.assertAlmostEqual(targets.values(a, np.random.default_rng(43), 50)[0], 0.0)

    def test_orientation_and_version_checks(self):
        a = record()
        a["calls"][10:] = 1 - a["calls"][10:]
        score = targets.values(a, np.random.default_rng(9), 20)
        self.assertLess(score[0], 0)
        a["version"] = 1 - a["version"]
        self.assertAlmostEqual(
            targets.values(a, np.random.default_rng(9), 20)[0], score[0]
        )
        a["rev"][0] = 1
        self.assertIsNone(targets.values(a, np.random.default_rng(9), 20))

    def test_single_window_driving_result_stays_unclear(self):
        one = np.r_[1.0, np.zeros(599)]
        other = np.r_[0.0, np.zeros(599)]
        z = targets.by_class("both", [one] + [other] * 4, 5)
        self.assertLess(z["adjusted"], 0.05)
        self.assertEqual(z["decision"], "unclear")
        self.assertEqual(
            targets.by_class("both", [one] * 4, 4)["decision"], "insufficient"
        )
        self.assertEqual(
            targets.by_class("both", [one] * 5, 5)["decision"], "agreement"
        )

    def test_uniform_shifts_and_sign(self):
        a = record()
        x = np.broadcast_to(a["version"][:, None], (20, 3))
        groups = [np.arange(0, 10), np.arange(10, 20)]
        self.assertEqual(targets.direct(x, a["version"], groups), 0)
        fixture = {"neither": [[1]] * 6, "one": [[0]] * 4, "both": [[0]] * 6}
        self.assertEqual(targets.difference(fixture)["decision"], "positive")
        fixture["neither"] = [[0]] * 6
        self.assertEqual(targets.difference(fixture)["decision"], "unclear")
