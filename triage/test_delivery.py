"""Protect the distinction between recovering individual edits and complete bases."""

from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations
import unittest

from .flags import data, OUT
from . import local


class Delivery(unittest.TestCase):
    def test_flip_bound(self):
        for bits in product(range(4), repeat=6):
            x = dict(zip((1, 11, 21), bits[:3]))
            y = dict(zip((1, 11, 21), bits[3:]))
            scores = local.scores({"WT": x, "A50C": y}, "A50C", 0)
            for i, j in combinations(x, 2):
                change = F(
                    abs((x[i] ^ x[j]).bit_count() - (y[i] ^ y[j]).bit_count()), 16
                )
                self.assertLessEqual(change, scores["flip"])
        x = {1: 1, 11: 1}
        y = {1: 2, 11: 1}
        scores = local.scores({"WT": x, "A50C": y}, "A50C", 0)
        self.assertEqual(scores["mean"], 0)
        self.assertEqual(scores["flip"], F(2, 16))

    def test_score_choices(self):
        rows = data(OUT / "local.csv")
        counts = Counter(
            (r["trial"], r["method"], r["metric"])
            for r in rows
            if r["group"] == "R" and r["enough"] == "1"
        )
        for trial in ("first16", "last16"):
            for method in ("absolute", "individual"):
                for measure in ("peak", "flip"):
                    self.assertEqual(counts[trial, method, measure], 11)
        self.assertEqual(counts["first16", "absolute", "mean"], 6)
        self.assertEqual(counts["first16", "individual", "mean"], 3)
        z = next(
            r
            for r in data(OUT / "local_edits.csv.gz")
            if r["edit"] == "R02-A1392T" and r["trial"] == "first16"
        )
        self.assertEqual((z["left"], z["peak"], z["mean"]), ("1435", "3/16", "7/1200"))
        self.assertEqual(z["individual_mean"], "0")
        self.assertEqual(z["individual_peak"], "1")

    def test_map_coverage(self):
        data_rows = data(OUT / "delivery.csv")
        r = [z for z in data_rows if z["group"] == "R"]
        self.assertEqual([int(z["keep_repeated"]) for z in r], [1, 1, 3, 3, 3, 3])
        self.assertEqual(
            [int(z["multi_kept"]) for z in r], [82, 108, 139, 98, 119, 139]
        )
        self.assertEqual([int(z["draws"]) for z in r], [43024, 64560, 64384] * 2)
        for z in data_rows:
            self.assertLessEqual(int(z["draws"]) * 4, int(z["baseline"]) * 3)
            if z["mode"] == "base":
                self.assertEqual(z["partial"], "0")
        cases = data(OUT / "delivery_edits.csv.gz")
        self.assertEqual(len(cases), 742 * 2 * 3)
        held = {
            r["edit"]
            for r in cases
            if r["mode"] == "base"
            and r["trial"] == "first16"
            and r["advanced"] == "0"
            and r["group"] == "R"
        }
        flags = {r["edit"] for r in data(OUT / "followup.csv")}
        self.assertEqual(held & flags, {"R04-G1103A"})
