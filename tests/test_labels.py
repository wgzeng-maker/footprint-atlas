"""Exact optimizer, deterministic selection, public adapters and saved reports."""

from collections import Counter
from contextlib import redirect_stdout, redirect_stderr
from itertools import combinations
import io
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from xml.etree import ElementTree as ET

from footprint_atlas import (
    annotation as ann,
    cli,
    dominance as order,
    label_screen as labels,
    label_view,
    shapes,
    store,
)


class Rules(unittest.TestCase):
    def call(self, *args, fail=False):
        stream = io.StringIO()
        with redirect_stdout(stream), redirect_stderr(stream):
            if fail:
                with self.assertRaises(SystemExit) as e:
                    cli.main(list(map(str, args)))
                self.assertEqual(e.exception.code, 2)
            else:
                cli.main(list(map(str, args)))
        return stream.getvalue()

    def test_packing_wide_histograms(self):
        rng = np.random.default_rng(351)
        for w in (1, 6, 8, 9, 32, 63, 64, 65, 201):
            a = rng.integers(0, 2, size=(38, w), dtype=np.uint8)
            self.assertEqual(
                ann.words(a), Counter(int("".join(map(str, r)), 2) for r in a)
            )
        self.assertIsNone(ann.measured(np.empty((0, 5))))
        with self.assertRaises(ValueError):
            ann.words(np.array([[2, 1]]))
        with self.assertRaises(ValueError):
            ann.measured(np.array([[2, -1]]))

    def test_frozen_ties_and_pilot_independence(self):
        rng = np.random.default_rng(5910)
        for w in range(1, 7):
            for _ in range(5):
                x = rng.integers(0, 2, size=(2, 192, w), dtype=np.uint8)
                grid = shapes.Grid("test", ("WT", "X"), 5, np.arange(w), 0, x, None)
                choices = ann.choose(grid, 1)
                self.assertEqual(len(choices), 8)
                singles = [order.Label((1 << i,)) for i in reversed(range(w))]
                pairs = [
                    (1 << i, 1 << j) for i, j in combinations(reversed(range(w)), 2)
                ]
                families = dict(
                    site=singles,
                    count=[order.Label(threshold=k) for k in range(1, w + 1)],
                    pair=singles
                    + [order.Label((i | j,)) for i, j in pairs]
                    + [order.Label((i, j)) for i, j in pairs],
                )
                raw = [[int("".join(map(str, row)), 2) for row in arr] for arr in x]
                for entry in choices:
                    if entry.family == "full":
                        continue
                    ranks = []
                    for f in [order.Label()] + families[entry.family]:
                        a, b = ([int(f(k)) for k in group] for group in raw)
                        changes = [
                            entry.sign * (sum(b[s:t]) - sum(a[s:t]))
                            for s, t in ((0, 64), (64, 192))
                        ]
                        ranks.append((*changes, f))
                    winners = [q for q in ranks if q[0] == max(v[0] for v in ranks)]
                    self.assertEqual(entry.rule, winners[0][2])
                    self.assertEqual(
                        (entry.low, entry.high),
                        (min(t[1] for t in winners), max(t[1] for t in winners)),
                    )
                x[:, 64:] = 0
                self.assertEqual(
                    [r.rule for r in choices], [r.rule for r in ann.choose(grid, 1)]
                )

    def test_opposing_and_sparse(self):
        demo = labels.demo()
        doc = labels.scan([demo], "demo")
        self.assertEqual(label_view.outcome(doc["edits"][0])["status"], "opposing")
        pairs = [v for v in doc["edits"][0]["rules"] if v["family"] == "pair"]
        self.assertEqual([r["label"] for r in pairs], ["12 or 83", "12 & 83"])
        self.assertEqual([r["pair"]["kind"] for r in pairs], ["or", "and"])
        self.assertTrue(all(r["passed"] for r in pairs))
        demo.measured = {}
        rows = labels.scan([demo], "demo")["edits"][0]["rules"]
        self.assertTrue(
            all(
                r["original_yes"] == r["original_no"] == r["original_unknown"] == 0
                for r in rows
            )
        )
        doc = labels.scan([demo], "demo", guard=120)
        self.assertEqual(label_view.outcome(doc["edits"][0])["status"], "unresolved")
        with self.assertRaises(ValueError):
            labels.scan([demo], "demo", edit="missing")

    def test_shared_and_guard(self):
        demo = labels.demo()
        demo.positions["A42T"] = np.array([12, 83, 121])
        with self.assertRaises(ValueError):
            labels.scan([demo], "demo")
        block = labels.scan([demo], "demo", guard=30, shared=True)
        self.assertEqual(block["edits"][0]["positions"], 1)
        self.assertEqual(
            [p["why"] for p in block["inventory"][0]["positions"]],
            ["guard", "retained", "grid differs", "grid differs"],
        )
        demo.predictions["WT"][0, 1] = -1
        with self.assertRaises(ValueError):
            labels.scan([demo], "demo", shared=True)

    def test_published_example(self):
        g, result = ann.archive("R01-G922C")
        self.assertEqual(len(g.sites), 48)
        self.assertEqual(result[2].rule.describe(g.sites), "882 or 956")
        self.assertEqual(result[2].counts[1:], ((23, 56), (18, 56)))
        self.assertEqual((result[3].low, result[3].high), (-45, 93))
        with self.assertRaises(ValueError):
            ann.archive("X-Y")

    def test_serialization(self):
        with tempfile.TemporaryDirectory() as p:
            root = Path(p) / "out"
            self.call("labels", "--demo", "--out", root)
            store.verify(root)
            graph = ET.parse(root / "graphs" / "demo.graphml").getroot()
            self.assertTrue(graph.findall(".//{*}edge"))
            self.assertIn("12 or 83", self.call("show", root, "demo-A42T"))
            sites = self.call("show", root, "demo-A42T", "--explain", "sites")
            self.assertIn("retained", sites)
            self.assertIn("54/64", sites)
            for name, rule in (("less", "12 & 83"), ("more", "12 or 83")):
                text = self.call("show", root, "demo-A42T", "--explain", name)
                self.assertIn(rule, text)
                self.assertIn("Original calls", text)
                self.assertIn("numbered group", text)
            self.call("show", root, "demo-A42T", "--explain", "invalid", fail=True)
            self.call("labels", "--demo", "--out", root, fail=True)
            self.call("show", root, "--pair", 12, 83, fail=True)
            self.call("show", root, "bad", fail=True)
            (root / "index.html").write_text("changed")
            self.call("show", root, fail=True)
            self.call("labels", "--demo", "--edit", "missing", fail=True)
            self.call("labels", "--demo", "--map", "none", fail=True)
            self.call("labels", "--demo", "--guard", -1, fail=True)
            self.assertIn("unresolved", self.call("labels", "--demo", "--guard", 200))

    def test_input(self):
        with tempfile.TemporaryDirectory() as p:
            path = Path(p) / "in.json"
            dna = "GCAA" * 3 + "A" * 100
            samples = {
                "WT": {"dna": dna, "observed": ["0?1"], "model": ["111"] * 192},
                "test": {"dna": dna[:-1] + "T", "model": ["000"] * 192},
            }
            doc = {"windows": [{"name": "mock", "samples": samples}]}
            path.write_text(json.dumps(doc))
            self.assertIn(
                "mock-test", self.call("labels", "--input", path, "--edit", "mock-test")
            )
            samples["test"]["model"].pop()
            path.write_text(json.dumps(doc))
            self.call("labels", "--input", path, fail=True)
