"""Direct checks of frozen choices, missing calls, allele matching and forecasts."""

from itertools import product, combinations
from math import comb, log2
import json
import unittest

import numpy as np

from footprint_atlas import (
    combination_scan as sc,
    combination_evidence as ev,
    combination_forecast as fc,
    combination_summary as su,
    combination_balance as bal,
    data,
)
from footprint_atlas.combination_search import Hit


class Coverage(unittest.TestCase):
    def test_all_completions(self):
        for f, width, cells in [
            ("site", 1, 2),
            ("pair", 2, 4),
            ("triangle", 3, 4),
            ("short", 4, 2),
        ]:
            partial = list(product((-1, 0, 1), repeat=width))
            hit = Hit(
                f, 1, 1, 1, tuple(range(width)), (1, 20, 3) if f == "short" else ()
            )
            for code in range(1, 2**cells - 1):
                event = tuple(i for i in range(cells) if code >> i & 1)
                result = ev.coverage(np.asarray(partial), hit, event)
                expected = dict(inside=0, outside=0, unknown=0)
                for u in partial:
                    seen = set()
                    for v in product(*[(0, 1) if b < 0 else (b,) for b in u]):
                        k = int("".join(map(str, v)), 2)
                        if f == "triangle":
                            k = min(k, 7 - k)
                        if f == "short":
                            k = int(sum(v) >= 3)
                        seen.add(k in event)
                    label = (
                        "unknown"
                        if len(seen) > 1
                        else "inside"
                        if True in seen
                        else "outside"
                    )
                    expected[label] += 1
                for k, v in expected.items():
                    self.assertEqual(result[k], v)
                self.assertEqual(result["complete"], 2**width)
                self.assertEqual(result["blank"], 1)
            self.assertNotIn("inside", ev.coverage(np.asarray(partial), hit, ()))
            self.assertIsNone(ev.coverage(None, hit, (0,)))

    def test_missing_joint_veto(self):
        # If the first call is protected, a missing second call cannot produce 00.
        hit = Hit("pair", 1, 1, 1, (0, 1))
        self.assertEqual(
            ev.coverage(np.array([[1, -1], [0, -1], [0, 0]]), hit, (0,)),
            dict(n=3, blank=0, complete=1, outside=1, unknown=1, inside=1),
        )


class Freeze(unittest.TestCase):
    def test_no_held_or_double_in_selection(self):
        w = sc.demo()

        def pick():
            result = sc.screen([w], "demo")
            return [
                (r["sites"], r["event"], r.get("tables", [None])[0])
                for _, c in su.records(result)
                for r in c["rules"]
            ]

        chosen = pick()
        for a in w.predictions.values():
            a[64:] = 1 - a[64:]
        w.predictions["A45T+C55A"][:64] = 0
        w.measured["WT"][:] = 0
        self.assertEqual(chosen, pick())

    def test_extra_substitutions(self):
        w = sc.demo()
        w.edits["second"] = (45,)
        w.alleles["second"] = ((45, "G"),)
        w.positions["second"] = w.positions["WT"]
        w.predictions["second"] = w.predictions["WT"]
        self.assertEqual(fc.matches(w), {("A45T", "C55A"): "A45T+C55A"})
        d = fc.attach(sc.screen([w], "demo", combo="demo-A45T+C55A"), [w])
        self.assertEqual(d["tests"], 10)
        self.assertEqual(len(list(su.records(d))), 1)
        d = fc.attach(sc.screen([w], "demo"), [w])
        self.assertEqual(sum("check" in c for _, c in su.records(d)), 1)

    def test_matching_uses_bases(self):
        def sequence(a, b):
            return dict(dna="GCAA" + a + "AAC" + b + "AGCAA" * 2, model=["000"] * 192)

        doc = dict(
            windows=[
                dict(
                    name="l",
                    samples={
                        "WT": sequence("A", "A"),
                        "left": sequence("T", "A"),
                        "right": sequence("A", "T"),
                        "left+right": sequence("C", "T"),
                        "surprise": sequence("T", "T"),
                    },
                )
            ]
        )
        w = next(data.from_records(doc, "fixture"))
        self.assertEqual(fc.matches(w), {("left", "right"): "surprise"})
        w.alleles["left+right"] = w.alleles["surprise"]
        with self.assertRaisesRegex(ValueError, "Repeated double"):
            fc.matches(w)

    def test_short_or_incomplete_double(self):
        for cond in ("short double", "changed double grid", "missing double calls"):
            w = sc.demo()
            t = "A45T+C55A"
            if cond == "short double":
                w.predictions[t] = w.predictions[t][:180]
            if cond == "changed double grid":
                w.positions[t] = w.positions[t][:2]
            if cond == "missing double calls":
                w.predictions[t][100, 1] = -1
            d = fc.attach(sc.screen([w], "demo"), [w])
            _, c = next(su.records(d))
            self.assertEqual(c["unavailable"], cond)
            self.assertNotIn("check", c)
            self.assertEqual(c["rules"][4]["change"], [32, 32, 32])

    def test_demo(self):
        w = sc.demo()
        d = fc.attach(sc.screen([w], "demo"), [w])
        self.assertEqual(su.inventory(d)["triangle"]["passed"], 1)
        _, c = next(su.records(d))
        r = c["rules"][4]
        self.assertEqual(r["valid_pairs"], [[True] * 3] * 3)
        self.assertEqual(r["blocks"], [8] * 8)
        self.assertEqual(r["m"], 64)
        self.assertEqual(c["check"]["selected"], 0.25)
        self.assertAlmostEqual(c["check"]["global_mean"], 1 / 6)
        self.assertEqual(c["check"]["components"]["sites"], 0)
        self.assertEqual(r["double_tables"][0][0], 0)
        self.assertNotIn("ACGT", json.dumps(d, allow_nan=False))
        self.assertNotIn("alleles", json.dumps(d))

    def test_empty_grid(self):
        w = sc.demo()
        d = fc.attach(sc.screen([w], "demo", guard=80), [w])
        _, c = next(su.records(d))
        self.assertEqual(c["unavailable"], "no retained pair")
        self.assertTrue(all(r["status"] == "unresolved" for r in c["rules"]))
        with self.assertRaises(ValueError):
            sc.screen([w], "demo", guard=-1)
        with self.assertRaises(ValueError):
            sc.screen([w], "demo", window="unknown")


class Forecast(unittest.TestCase):
    def test_smoothing(self):
        models = fc.predictions([[2, 0, 0, 0], [0, 2, 0, 0], [0, 0, 2, 0]])
        np.testing.assert_allclose(models["stronger"], [0.125, 0.625, 0.125, 0.125])
        np.testing.assert_allclose(models["add"], np.array([0, 5, 5, 1]) / 11)
        np.testing.assert_allclose(models["product"], np.array([0.2, 5, 5, 1]) / 11.2)
        with self.assertRaises(ValueError):
            fc.predictions([[1] * 4, [1] * 4, [2] * 4])

    def test_score_matches_probabilities(self):
        target = [2, 3, 1, 2]
        train = [[0, 1, 2, 5], [1, 2, 3, 2], [4, 1, 1, 2]]
        out = fc.score(train, target)
        models = fc.predictions(train)
        for label in fc.ASSOCIATION:
            a, b, c, d = models.get(label, [1.0] * 4)
            pmf = [comb(3, k) * comb(5, 5 - k) * (a * d / b / c) ** k for k in range(4)]
            self.assertAlmostEqual(out["bits"][label], log2(pmf[2] / sum(pmf)))
        for name, pred in models.items():
            self.assertAlmostEqual(
                out["loss"][name], sum((u - v / 8) ** 2 for u, v in zip(pred, target))
            )

    def test_fixed(self):
        rng = np.random.default_rng(273)
        raw = rng.dirichlet([0.25, 0.3, 0.6, 0.9], size=(2, 40)) + 0.001
        raw /= raw.sum(axis=-1, keepdims=True)
        z = fc.fixed_models(*raw)["original_odds"]
        np.testing.assert_allclose(bal.margins(z), bal.margins(raw[0]))

        def odds(v):
            return v[:, 0] * v[:, 3] / (v[:, 1] * v[:, 2])

        np.testing.assert_allclose(odds(z), odds(raw[1]), rtol=1e-8)

    def test_global(self):
        rng = np.random.default_rng(192)
        x = rng.integers(0, 2, (4, 24, 8))
        out = fc.evaluate(x, [2, 6], [3])
        selected = []
        losses = []
        for i, j in combinations(range(8), 2):
            tables = [
                [np.bincount(2 * v[:, i] + v[:, j], minlength=4) for v in part]
                for part in np.split(x, 2, axis=1)
            ]
            diff = [p - a - b + z for p, a, b, z in tables]
            score = diff[0] @ diff[1] / 144
            selected.append(score)
            if (i, j) == (2, 6):
                self.assertAlmostEqual(score, out["selected"])
                self.assertAlmostEqual((diff[0][3] + diff[1][3]) / 24, out["realized"])
            losses.append(
                sum(
                    fc.score(tables[k][:3], tables[1 - k][-1].tolist())["loss"]["mean"]
                    for k in (0, 1)
                )
                / 2
            )
        self.assertAlmostEqual(out["global_mean"], np.mean(selected))
        self.assertAlmostEqual(sum(out["components"].values()), np.mean(selected))
        self.assertAlmostEqual(out["all_loss"]["mean"], np.mean(losses))

    def test_fractional_ranks(self):
        self.assertEqual(su.weights([5, 5, 4, 3, 2, 1]), [0.75, 0.75, 0, 0, 0, 0])
        np.testing.assert_allclose(
            su.weights([9, 1, 1, 1, 0]), [1, 1 / 12, 1 / 12, 1 / 12, 0]
        )
        self.assertEqual(su.weights([7] * 48), [0.25] * 48)
        self.assertEqual(su.average([("a", 1), ("b", 3), ("b", 5)], True), 2.5)

    def test_unchanged(self):
        rng = np.random.default_rng(33)
        x = rng.integers(0, 2, (48, 6))
        x[:, 0] = 1
        a, b = np.triu_indices(6, 1)
        paired = bal.paired_original(x, x, a, b)
        expected = (fc.pairs(np.stack([x] * 4))[0] + 0.5) / 50
        np.testing.assert_allclose(paired, expected)
        ab = bal.paired_original(x, 1 - x, a, b)
        np.testing.assert_allclose(ab, expected[:, ::-1])

    def test_paired_is_row_conditional(self):
        rng = np.random.default_rng(33)
        x = rng.integers(0, 2, (51, 4))
        y = rng.integers(0, 2, (51, 4))
        x[:, 1] = 0
        a, b = np.triu_indices(4, 1)
        result = bal.paired_original(x, y, a, b)
        for table, i, j in zip(result, a, b):
            expected = sum(
                y[x[:, i] == r[i], i].mean() * y[x[:, j] == r[j], j].mean() for r in x
            )
            self.assertAlmostEqual(table[3], (expected + 0.5) / 53)

    def test_strata(self):
        rng = np.random.default_rng(19)
        x = rng.integers(0, 2, (4, 192, 6))
        g = list(bal.folds(x, [1, 20, 45, 120, 252, 360], [21, 23]))
        self.assertEqual(len([r for r in g if r["band"] == "all"]), 6)
        for row in g:
            self.assertEqual({row["held"], row["first"], row["second"]}, {1, 2, 3})
            if row["band"] != "all":
                continue
            for bins in (("adjacent", "medium", "far"), ("local", "one", "outside")):
                sub = [
                    r
                    for r in g
                    if r["held"] == row["held"]
                    and r["first"] == row["first"]
                    and r["band"] in bins
                ]
                self.assertEqual(sum(r["pairs"] for r in sub), row["pairs"])
                for col in ("linked", "paired", "matched_odds"):
                    self.assertAlmostEqual(
                        sum(r["pairs"] * r[col] for r in sub), row["pairs"] * row[col]
                    )
