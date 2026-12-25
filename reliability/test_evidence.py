"""Audit the results used in the short interpretation against read-level evidence."""

import itertools
import subprocess
import sys
import unittest

import numpy as np

from archived import LINKS
from edit_check import minimum
from inspect_case import hidden_break, lost_percentage, window
from project import HERE, OUT, panel
from readout import SiteIndex, scan
from whole_read import metrics
from witness import Moves, count_minimum, example


class Check(unittest.TestCase):
    def test_minimum_subsets(self):
        # At minimum size every mark has to be used. Independently toggle
        # every subset and compare the number attaining the first crossing.
        rng = np.random.default_rng(20261225)
        bits = np.array(list(itertools.product((0, 1), repeat=10)), bool)
        cases = 0
        for _ in range(750):
            a, b, c, d = rng.integers(0, 3, (4, 5))
            if not a.any() or not c.any():
                continue
            if (a == 2).sum() * (c > 0).sum() <= (c == 2).sum() * (a > 0).sum():
                continue
            u = np.where(bits[:, :5], b, a)
            v = np.where(bits[:, 5:], d, c)
            keep = (
                ((u == 2).sum(1) * (v > 0).sum(1) <= (v == 2).sum(1) * (u > 0).sum(1))
                & u.any(1)
                & v.any(1)
            )
            n = minimum(a, b, c, d)[0]
            if not keep.any():
                self.assertIsNone(n)
                continue
            costs = bits[keep].sum(1)
            self.assertEqual(min(costs), n)
            self.assertEqual(
                count_minimum(Moves(a, b, 2), Moves(c, d, 1), n), int((costs == n).sum())
            )
            cases += 1
        self.assertGreater(cases, 100)

    def test_pooled_supports(self):
        for group in ("active", "background"):
            hist = panel.read(OUT / (group + "_supports.csv.gz"))
            for r in panel.read(OUT / (group + "_whole_read.csv")):
                h = {
                    tuple(tuple(map(int, k.split("+"))) for k in z["options"].split("|")): int(
                        z["reads"]
                    )
                    for z in hist
                    if z["cohort"] == r["cohort"]
                }
                self.assertEqual(sum(h.values()), int(r["rows"]))
                verified = metrics(h)
                for k, v in verified.items():
                    self.assertEqual(str(panel.number(v)), r[k])
                for key in ("zero", "one"):
                    self.assertLessEqual(verified["low"] - 1e-11, float(r[key]))
                    self.assertGreaterEqual(verified["high"] + 1e-11, float(r[key]))
                if r["cohort"] == "complete":
                    self.assertEqual(r["low"], r["high"])
                    self.assertEqual(r["low"], r["observed"])

    def test_example(self):
        w = window("active", "chr17:33513079-33515193")
        a, b = np.searchsorted(w.p, [596, 911])
        r = int(np.flatnonzero(w.index == 2)[0])
        self.assertEqual(w.x[r, a : b + 1].tolist(), [0] + [1] * 7 + [0, 1, 1, 0])
        self.assertEqual(
            w.p[a : b + 1].tolist(), [596, 620, 627, 650, 664, 670, 693, 702, 755, 808, 878, 911]
        )
        base = w.x[r : r + 1].copy()
        omit = w.p != 755
        unknown = np.where(omit[None, :], base, -1)

        def check(raw, p):
            return next(scan(raw, p, pair=(702, 808)))

        self.assertEqual(check(base, w.p)["majority"], "separate")
        self.assertEqual(check(base[:, omit], w.p[omit])["majority"], "joined")
        self.assertEqual(check(unknown, w.p)["majority"], "tie_or_unresolved")
        idx = SiteIndex()
        self.assertEqual(len(list(scan(w.x, w.p, site_index=idx))), 1326)
        case = next(row for row in idx.rows() if row["site"] == 755)
        self.assertEqual(case["reads_with_single_break"], 14)
        self.assertEqual(case["pair_occurrences"], 214)
        self.assertIn("14/19", lost_percentage())
        self.assertIn("separate or joined", hidden_break("background", "chr11:54910000-54912114"))

    def test_edits(self):
        comparisons = panel.read(OUT / "edit_links.csv")
        self.assertEqual(len(comparisons), 32)
        self.assertEqual(sum(int(x["positions"]) for x in comparisons), 2124)
        self.assertEqual(sum(int(x["fail"]) for x in comparisons), 282)
        for x in comparisons:
            self.assertEqual(x["positions"], x["removed_same"])
            self.assertGreater(int(x["inside_fail"]), 0)
            self.assertGreater(float(x["holm_p"]), 0.05)
        chosen = next(x for x in comparisons if x["window"] == "R06")
        src = next(x for x in panel.read(LINKS) if x["window"] == "R06")
        proof = example(chosen, src)
        self.assertEqual(proof["subsets"], 462)
        self.assertEqual(proof["total"], 174792640)
        self.assertEqual(proof["wt_evaluation_rows"], "6|17|21|66")
        self.assertEqual((proof["wt_filled_joined"], proof["wt_filled_parent"]), (9, 33))

    def test_display(self):
        # Another project component also has a view.py. Invoke the actual
        # command in a dependency-free interpreter, independent of test order.
        def terminal(*args, check=True):
            return subprocess.run(
                [sys.executable, "-S", str(HERE / "view.py"), *args],
                check=check,
                text=True,
                capture_output=True,
            )

        self.assertIn("755", terminal("example").stdout)
        self.assertIn("9,716", terminal("ranges").stdout)
        self.assertIn("G913T", terminal("network", "--window", "W13").stdout)
        self.assertIn("G913T", terminal("edit", "W13", "G913T").stdout)
        risk = terminal("loss", "R06", "G1299T").stdout
        self.assertIn("8 / 117", risk)
        self.assertIn("18 / 117", risk)
        self.assertIn("12.68%", risk)
        self.assertNotEqual(terminal("edit", "W13", "missing", check=False).returncode, 0)
