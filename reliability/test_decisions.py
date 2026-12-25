"""Verify that the second half does not affect selection and that rates are paired."""

import unittest
from types import SimpleNamespace

import numpy as np

import decisions
from benchmark import evaluate, report
from decisions import RegionCheck, check_selection, choose
from logic import Evidence
from project import panel
from records import DATA, read
from summaries import sample_stats, values


class Holdout(unittest.TestCase):
    def test_replication(self):
        w = SimpleNamespace(p=np.array([5, 25, 30, 45, 70]))
        i, j = np.array([1, 0, 1]), np.array([4, 2, 3])
        part = (np.arange(40) < 20)[:, None]
        low = np.zeros((40, 3), np.uint8)
        low[:10] = 2
        low[20:] = 1
        high = np.full_like(low, 2)
        high[20:] = 1
        g = low == 0
        split = low == 1
        z = Evidence(low, high, split, g | split)
        best = choose(None, w, part, z, i, j)
        record = check_selection(w, best, part)
        self.assertEqual((record["left"], record["right"]), (5, 30))
        self.assertEqual(record["status"], "reversed")
        self.assertEqual(record["select_gap"], 0.5)
        self.assertEqual(record["select_lo"], 1.0)
        z.low[20:] = z.low[:20]
        z.high[20:] = z.high[:20]
        z.split_real[20:] = z.split_real[:20]
        z.split_gap[20:] = z.split_gap[:20]
        again = choose(None, w, part, z, i, j)
        self.assertEqual(again[:2], best[:2])
        self.assertEqual(check_selection(w, again, part)["status"], "exact_only")
        z.low[20:] = 2
        z.split_gap[20:] = False
        again = choose(None, w, part, z, i, j)
        self.assertEqual(check_selection(w, again, part)["status"], "both")
        z.low[20:] = 0
        again = choose(None, w, part, z, i, j)
        self.assertEqual(check_selection(w, again, part)["status"], "too_few")

    def test_scorer(self):
        w = next(read(DATA / "active.bin.gz"))
        ledgers = [decisions.ledger(), decisions.ledger()]
        for ledger, n in zip(ledgers, [2500, 100000]):
            for row, _ in evaluate(w, n, ledger):
                public = report(row)
                got = values(
                    {k: str(panel.number(v)) if v is not None else "" for k, v in public.items()}
                )
                self.assertEqual(got["paper"], row["paper"])
                self.assertEqual(got["sharp"], row["sharp"])
                if row["mode"] == "native":
                    self.assertIsNone(public["paper_wrong"])
        self.assertEqual(ledgers[0]["repeat"], ledgers[1]["repeat"])
        for field in ("errors", "distance"):
            for a, b in zip(ledgers[0][field], ledgers[1][field], strict=True):
                self.assertEqual(a.keys(), b.keys())
                for k in a:
                    if isinstance(a[k], str):
                        self.assertEqual(a[k], b[k])
                    else:
                        self.assertAlmostEqual(a[k], b[k])

    def test_estimators(self):
        truth = np.array([0.5, 1, 0])
        basic = np.array([0.25, 1, np.nan])
        guess = {k: basic for k in decisions.EST}
        guess["sharp"] = np.array([0.6, np.nan, np.nan])
        g = {"lo": np.array([0.3, 0.7, 0]), "hi": np.array([0.9, 1, 1])}
        stats = RegionCheck()
        decisions.loss(stats.losses, guess, truth, g)
        self.assertEqual(stats.losses["common"]["n"], 1)
        self.assertEqual(stats.losses["common_all_joined"]["n"], 0)
        self.assertEqual(stats.losses["all"]["paper_outside"], 1)
        self.assertEqual(stats.losses["all"]["sharp_n"], 1)
        self.assertAlmostEqual(stats.losses["common"]["sharp_minus_paper"], -0.15)

    def test_region_weighting(self):
        def rates():
            return list(
                sample_stats(
                    "g",
                    "m",
                    "trials",
                    [
                        {"trials": 10, "wins": 10},
                        {"trials": 90, "wins": 0},
                        {"trials": 0, "wins": 0},
                    ],
                    ["x", "y", "z"],
                    [("hit", "wins")],
                    rep=100,
                )
            )[0]

        a = rates()
        self.assertEqual(a, rates())
        self.assertEqual(a["windows"], 2)
        self.assertEqual(a["mean"], 0.5)
        self.assertEqual(a["pooled"], 0.1)
        self.assertEqual((a["loo_min"], a["loo_max"]), (0, 1))
        empty = list(sample_stats("g", "m", "n", [], [], [("win", "w")]))[0]
        self.assertIsNone(empty["mean"])
