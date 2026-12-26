"""A selected pair stays fixed when the evaluation calls or display change."""

from contextlib import redirect_stdout, redirect_stderr
import csv
from itertools import combinations_with_replacement, product
import gzip
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
from xml.etree import ElementTree as ET

import numpy as np

from footprint_atlas import (
    cli,
    data,
    store,
    within_scan as scan,
    within_view as view,
    web,
)


def custom(length=192):
    ex = scan.example()
    dna = "GCAA" * 4 + "A" * 64
    a, b = [
        ["".join(map(str, row)) for row in np.resize(v, (length, 4))]
        for v in ex.predictions.values()
    ]
    return {
        "windows": [
            {
                "name": "model",
                "samples": {
                    "WT": {
                        "dna": dna,
                        "model": a,
                        "observed": ["?11?", "1000", "?1??", "????"],
                    },
                    "letter": {"dna": dna[:-1] + "T", "model": b},
                },
            }
        ]
    }


def inspect(base):
    with gzip.open(base / view.FILE, "rt") as f:
        return json.load(f)


class Within(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.out = self.folder / "new"
        self.src = self.folder / "panel.json"

    def run_tool(self, *args, invalid=False):
        text = io.StringIO()
        with redirect_stdout(text), redirect_stderr(text):
            if invalid:
                with self.assertRaises(SystemExit) as e:
                    cli.main(list(map(str, args)))
                self.assertEqual(e.exception.code, 2)
            else:
                cli.main(list(map(str, args)))
        return text.getvalue()

    def save(self, v):
        self.src.write_text(json.dumps(v))
        return self.src

    def test_demo_and_plain_replay(self):
        t = self.run_tool("within", "--demo", "--out", self.out)
        self.assertIn("1 single edit in 1 window.", t)
        self.assertIn("illustration", t)
        self.assertNotIn("Adjusted", t)
        doc = inspect(self.out)
        r = doc["edits"][0]
        self.assertEqual((r["x"], r["y"], r["t11"]), (31, 64, 46))
        self.assertEqual(view.limits(r), (16, 48))
        self.assertNotIn("row_p", r)
        self.assertNotIn("adjusted", r)
        self.assertNotIn("row_bound", r["groups"][0])
        with self.assertRaisesRegex(ValueError, "between 16 and 48"):
            view.joint_counts(r, 15)
        for count in range(16, 49):
            a, b, c, d = view.joint_counts(r, count)
            self.assertEqual((a + b + c + d, c + d, b + d, d), (128, 96, 48, count))
        for action, more in (("verify", []), ("show", ["demo-G47T", "--joint", "16"])):
            x = subprocess.run(
                [
                    sys.executable,
                    "-S",
                    "-m",
                    "footprint_atlas",
                    action,
                    str(self.out),
                    *more,
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            self.assertIn("Hypothetical" if more else "match", x.stdout)

    def test_json_reports_and_graph(self):
        v = custom(224)
        self.run_tool(
            "within",
            "--input",
            self.save(v),
            "--out",
            self.out,
            "--rows",
            224,
            "--edit",
            "model-letter",
            "--joint",
            45,
        )
        store.verify(self.out)
        doc = inspect(self.out)
        r = doc["edits"][0]
        self.assertEqual((r["x"], r["y"], r["n"]), (5, 9, 160))
        self.assertEqual(
            (doc["looks"], r["original"]["complete"], r["original"]["measured"]),
            (1, 2, 4),
        )
        self.assertIn("row_adjusted", r["groups"][0])
        self.assertIn(
            "Adjusted technical", self.run_tool("show", self.out, "model-letter")
        )
        self.assertNotIn(
            "Historical follow-up", self.run_tool("show", self.out, "model-letter")
        )
        for p in [self.out / "report.html", self.out / "edits.csv"]:
            text = p.read_text()
            self.assertNotIn(str(self.folder), text)
            self.assertNotIn(v["windows"][0]["samples"]["WT"]["dna"], text)
            self.assertNotIn("??1?", text)
        root = ET.parse(self.out / "networks/model.graphml")
        self.assertEqual(len(root.findall(".//{*}node")), 5)
        edge = [
            {el.attrib["key"]: el.text for el in x} for x in root.findall(".//{*}edge")
        ]
        self.assertEqual(len(edge), 4)
        self.assertEqual(
            sum(int(e["to_count"]) for e in edge if e["cohort"] == "group share"), 160
        )
        self.assertEqual(int(edge[-1]["to_count"]), r["t11"])
        self.assertEqual(float(edge[-1]["edited"]), r["after1"])
        with (self.out / "original.csv").open() as f:
            (wt,) = csv.DictReader(f)
        self.assertEqual(
            [int(wt[x]) for x in ("count_00", "count_11", "count_1x", "count_xx")],
            [1, 1, 1, 1],
        )
        self.assertIn(
            "new output",
            self.run_tool("within", "--demo", "--out", self.out, invalid=True),
        )
        (self.out / "groups.csv").write_text("corrupt")
        self.assertIn("changed", self.run_tool("show", self.out, invalid=True))

    def test_shared_grid_and_missing_calls(self):
        w = scan.example()
        w.positions["G47T"] = w.positions["G47T"][1:]
        w.predictions["G47T"] = w.predictions["G47T"][:, 1:]
        w.uncertain = (92,)
        with self.assertRaisesRegex(ValueError, "shared"):
            scan.run([w], "input")
        res = scan.run([w], "input", shared=True)
        self.assertEqual(res["windows"][0]["grid"], [31, 64])
        self.assertEqual(res["windows"][0]["removed"], 1)
        self.assertEqual(res["windows"][0]["unverified"], 1)
        w.predictions["WT"] = w.predictions["WT"].astype(int)
        w.predictions["WT"][5, 1] = -1
        with self.assertRaisesRegex(ValueError, "incomplete"):
            scan.run([w], "input", shared=True)

    def test_no_support_and_doubles(self):
        z = custom()
        t = z["windows"][0]["samples"]
        t["letter"]["model"] = t["WT"]["model"]
        t["other"] = {"dna": t["WT"]["dna"][:-2] + "TT", "model": t["WT"]["model"]}
        self.run_tool("within", "--input", self.save(z), "--out", self.out)
        doc = inspect(self.out)
        self.assertEqual(doc["windows"][0]["total"], 2)
        self.assertEqual(doc["windows"][0]["singles"], 1)
        self.assertEqual(doc["edits"][0]["status"], "no selection")
        self.assertFalse((self.out / "groups.csv").exists())
        self.assertEqual(
            len(ET.parse(self.out / "networks/model.graphml").findall(".//{*}node")), 1
        )
        self.assertIn("unresolved", self.run_tool("show", self.out, "model-letter"))
        self.assertIn(
            "No selected",
            self.run_tool("show", self.out, "model-letter", "--joint", 0, invalid=True),
        )
        del t["letter"]
        self.assertIn(
            "single-letter",
            self.run_tool("within", "--input", self.save(z), invalid=True),
        )

    def test_pilot_frozen_for_new_outcome(self):
        w = scan.example()
        w.predictions["G47T"][64:] = 0
        w.measured["WT"] = np.full((5, 4), -1)
        r = scan.run([w], "input")["edits"][0]
        self.assertEqual((r["x"], r["y"], r["n"]), (31, 64, 128))
        self.assertEqual(r["qualified"], 1)
        self.assertEqual(r["status"], "did not repeat")
        self.assertIsNone(r["groups"][1]["changed"])
        self.assertFalse(r["original"]["guaranteed"])
        self.assertEqual(r["original"]["complete"], 0)
        self.assertEqual(r["original"]["gap"], 0)
        self.assertEqual(view.limits(r), (0, 0))
        w.predictions["WT"][64:] = 0
        r = scan.run([w], "input")["edits"][0]
        self.assertIsNone(r["composition"])
        self.assertIsNone(r["within"])

    def test_minimum_and_guards(self):
        cases = [
            ("--min-group", 33),
            ("--min-group", 0),
            ("--guard", -1),
            ("--guard", 90),
            ("--rows", 224),
            ("--window", "bogus"),
            ("--joint", 12),
            ("--map", "names.tsv"),
            ("--edit", "wrong"),
            ("--base-only",),
            ("--edit", "demo-G47T", "--joint", 49),
        ]
        for args in cases:
            with self.subTest(args=args):
                self.run_tool(
                    "within", "--demo", "--out", self.out, *args, invalid=True
                )
                self.assertFalse(self.out.exists())
        self.assertIn(
            "no selection", self.run_tool("within", "--demo", "--min-group", 32)
        )

    def test_early_exit_and_safe_html(self):
        self.assertIn(
            "at least 192",
            self.run_tool("within", "--input", self.save(custom(191)), invalid=True),
        )
        t = web.render('{"x":"</script><img src=here>"}', view="within")
        self.assertNotIn("<img src=here>", t)
        self.assertIn("sha256-", t)
        self.assertNotIn("@@SCRIPT@@", t)
        with mock.patch.object(store, "digest", return_value="broken"):
            with self.assertRaisesRegex(ValueError, "Additional predictions"):
                scan.supplements([])
        with self.assertRaises(ValueError):
            web.render("{}", view="../bad")

    def test_missing_bounds_attainable(self):
        outcomes = ("00", "01", "10", "11", "0x", "1x", "x0", "x1", "xx")

        def allowed(t):
            return [
                q
                for q in outcomes[:4]
                if all(v == "x" or v == b for v, b in zip(t, q, strict=True))
            ]

        for rows in combinations_with_replacement(outcomes, 4):
            cells = [rows.count(s) for s in outcomes]
            completed = list(product(*(allowed(r) for r in rows)))
            for g in (0, 1):
                result = view.original_range(cells, g)
                groups = [
                    [q[1] for q in option if q[0] == str(g)] for option in completed
                ]
                rates = [group.count("1") / len(group) for group in groups if group]
                sizes = list(map(len, groups))
                self.assertEqual(result["measured_min_n"], min(sizes))
                self.assertEqual(result["measured_max_n"], max(sizes))
                self.assertEqual(result["measured_low"], min(rates, default=None))
                self.assertEqual(result["measured_high"], max(rates, default=None))

    def test_edited_directions_are_exact(self):
        seen = set()
        n = 6
        categories = {
            (-1,): "must decrease",
            (1,): "must increase",
            (0,): "same only",
            (-1, 0): "no increase",
            (0, 1): "no decrease",
            (-1, 1): "either direction",
        }
        for original in range(1, n + 1):
            for count in range(original + 1):
                for size in range(1, n + 1):
                    for total in range(n + 1):
                        allowed = [
                            v for v in range(size + 1) if 0 <= total - v <= n - size
                        ]
                        shifts = [v * original - count * size for v in allowed]
                        names = {int(a > 0) - int(a < 0) for a in shifts}
                        if min(names) < 0 < max(names):
                            names.discard(0)
                        result = view.implications(n, total, original, count, size)
                        self.assertEqual(
                            result["direction"], categories[tuple(sorted(names))]
                        )
                        self.assertEqual(
                            (result["low"], result["high"]),
                            (min(allowed) / size, max(allowed) / size),
                        )
                        seen.add(result["direction"])
        self.assertEqual(seen, set(categories.values()))
        self.assertEqual(view.implications(5, 5, 0, 0, 3)["direction"], "unresolved")
        self.assertEqual(view.implications(5, 4, 3, 0, 0)["direction"], "unresolved")

    def test_weights_and_tie(self):
        for n in (1, 2, 80, 742):
            total = sum(scan.pilot_weight(i, n) for i in range(1, n + 1))
            self.assertAlmostEqual(total, 1 - 0.5 / (n + 1))
        w = scan.example()
        w.edits["A95T"] = (95,)
        w.positions["A95T"] = w.positions["WT"]
        w.predictions["A95T"] = w.predictions["G47T"].copy()
        doc = scan.run(data.checked([w], "predicted"), "input")
        self.assertEqual(
            [(r["tag"], r["rank"]) for r in doc["edits"]], [("A95T", 1), ("G47T", 2)]
        )
        self.assertEqual(doc["windows"][0]["guarded"], 1)
        self.assertEqual(len(view.locate(doc, edit="demo-G47T")), 1)
        self.assertEqual(len(view.locate(doc, window="demo")), 2)
