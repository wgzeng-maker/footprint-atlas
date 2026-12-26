"""Three-site reports, custom inputs, guard exclusions, and all response choices."""

from contextlib import redirect_stdout, redirect_stderr
import csv
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest
from xml.etree import ElementTree

import numpy as np

from footprint_atlas import (
    cli,
    store,
    triple_scan as scan,
    triple_view as view,
    triple_groups as groups,
    triple_change as effect,
)


def custom(depth=192):
    d = scan.demo()
    dna = "GCAA" * 3 + "A" * 72

    def raw(tag):
        return ["".join(map(str, r)) for r in np.resize(d.predictions[tag], (depth, 3))]

    return {
        "windows": [
            {
                "name": "mock",
                "samples": {
                    "WT": {
                        "dna": dna,
                        "model": raw("WT"),
                        "observed": ["?01", "1??", "?1?", "000", "111"],
                    },
                    "trial": {"dna": dna[:-1] + "T", "model": raw("A40T")},
                },
            }
        ]
    }


class TestTripleReport(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.dest = self.root / "demo"

    def call(self, *args, error=False):
        stream = io.StringIO()
        with redirect_stdout(stream), redirect_stderr(stream):
            if error:
                with self.assertRaises(SystemExit) as cm:
                    cli.main(list(map(str, args)))
                self.assertEqual(cm.exception.code, 2)
            else:
                cli.main(list(map(str, args)))
        return stream.getvalue()

    def doc(self):
        with gzip.open(self.dest / view.FILE, "rt", encoding="utf-8") as f:
            return json.load(f)

    def test_build_read_verify(self):
        text = self.call("triples", "--demo", "--out", self.dest)
        self.assertIn("26/32", text)
        self.assertEqual(len(store.verify(self.dest)["files"]), 9)
        self.assertEqual(self.doc()["tests"], 1)
        self.assertIn("9 files", self.call("verify", self.dest))
        self.assertIn("0/32", self.call("show", self.dest, "demo-A40T", "--joint", 0))
        self.assertIn(
            "Group by 86 and 164",
            self.call("show", self.dest, "demo-A40T", "--response", "left"),
        )
        self.assertIn(
            "impossible",
            self.call("show", self.dest, "demo-A40T", "--joint", 33, error=True),
        )
        self.call("triples", "--demo", "--out", self.dest, error=True)
        self.call("show", self.dest, "bad", error=True)
        self.call("show", self.dest, "demo-A40T", "--site", 12, error=True)
        with (self.dest / "groups.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 12)
        self.assertEqual({t["role"] for t in rows}, set(groups.ROLES))
        path = self.dest / "networks" / "demo.graphml"
        ns = {"g": "http://graphml.graphdrawing.org/xmlns"}
        root = ElementTree.parse(path)
        keys = [k.attrib["id"] for k in root.findall("g:key", ns)]
        self.assertEqual(len(keys), len(set(keys)))
        self.assertEqual(len(root.findall("g:graph/g:edge", ns)), 14)
        path.write_text("changed")
        self.assertIn("changed", self.call("show", self.dest, "demo-A40T", error=True))

    def test_replay(self):
        alt = self.root / "again"
        for dest in (self.dest, alt):
            self.call("triples", "--demo", "--out", dest)
        self.assertEqual(store.contents(self.dest), store.contents(alt))

    def test_custom(self):
        source = self.root / "data.json"
        source.write_text(json.dumps(custom(200)), encoding="ascii")
        msg = self.call(
            "triples",
            "--input",
            source,
            "--edit",
            "mock-trial",
            "--sites",
            1,
            5,
            9,
            "--response",
            "right",
            "--out",
            self.dest,
        )
        self.assertIn("Group by 1 and 5", msg)
        self.assertIn("2 / 5", msg)
        self.assertIn("Group by 1 and 5", self.call("show", self.dest, "mock-trial"))
        d = self.doc()
        self.assertEqual(d["windows"][0]["rows"]["WT"], 200)
        self.assertTrue(d["manual"])
        self.assertNotIn(str(source), (self.dest / "report.html").read_text())
        self.assertNotIn(custom()["windows"][0]["samples"]["WT"]["dna"], json.dumps(d))
        source.write_text(json.dumps(custom(191)), encoding="ascii")
        self.assertIn("192", self.call("triples", "--input", source, error=True))

    def test_filters_and_boundaries(self):
        for options in (
            ("--sites", 12, 86, 164),
            ("--edit", "invalid"),
            ("--window", "x"),
            ("--guard", -2),
            ("--separation", -1),
            ("--map", "test"),
            ("--joint", 1),
            ("--edit", "demo-A40T", "--sites", 12, 17, 164),
        ):
            self.call("triples", "--demo", *options, "--out", self.dest, error=True)
            self.assertFalse(self.dest.exists())
        self.call("triples", "--demo", "--guard", 200, "--out", self.dest)
        d = self.doc()
        self.assertEqual(d["windows"][0]["retained"], 0)
        self.assertTrue(all(t["why"] == "guard" for t in d["windows"][0]["positions"]))
        self.assertTrue(all(r["example"] is None for r in d["panels"]))
        self.assertNotIn("groups.csv", store.verify(self.dest)["files"])

    def test_edited_assay_grid(self):
        ex = scan.demo()
        ex.positions["A40T"] = np.array([12, 86, 164, 177])
        ex.predictions["A40T"] = np.column_stack((ex.predictions["A40T"], np.ones(192)))
        with self.assertRaisesRegex(ValueError, "shared"):
            scan.run([ex], "input")
        doc = scan.run([ex], "input", shared=True)
        self.assertEqual(
            doc["windows"][0]["positions"][-1],
            dict(site=177, why="grid differs", calls=None),
        )
        ex.predictions["A40T"][42, 1] = -1
        with self.assertRaisesRegex(ValueError, "incomplete"):
            scan.run([ex], "input", shared=True)

    def test_default_family_includes_unshown_edits(self):
        a = scan.demo()
        b = scan.demo()
        b.name = "elsewhere"
        b.measured = {}
        res = scan.run([a, b], "input", edit="elsewhere-A40T")
        self.assertEqual(res["tests"], 2)
        self.assertEqual(len(res["windows"]), 1)
        self.assertIsNone(res["panels"][0]["example"]["observed"])

    def test_archived_example(self):
        msg = self.call(
            "triples",
            "--archive",
            "--edit",
            "W22-G850C",
            "--sites",
            513,
            827,
            1228,
            "--response",
            "right",
            "--joint",
            52,
            "--out",
            self.dest,
        )
        for substring in ("51/56", "52/56", "53/58", "65 / 140", "Descriptive"):
            self.assertIn(substring, msg)
        self.assertEqual(self.doc()["tests"], 742)
        self.assertEqual(len(self.doc()["panels"]), 1)

    def test_diagnostic_separate_from_outcome(self):
        msg = self.call(
            "triples", "--archive", "--edit", "W13-G913T", "--out", self.dest
        )
        self.assertIn("single possible answer", msg)
        with (self.dest / "screen.csv").open() as f:
            (row,) = [r for r in csv.DictReader(f) if r["band"] == "spaced"]
        self.assertEqual((row["support_1"], row["support_2"]), ("4", "1"))
        self.assertEqual(row["resolution"], "fixed in at least one check")
        self.assertNotEqual(row["status"], row["resolution"])
        graph = ElementTree.parse(self.dest / "networks" / "W13.graphml")
        root = graph.getroot()
        for k in ("support_1", "support_2", "resolution"):
            self.assertEqual(
                root.find(".//{*}node/{*}data[@key='" + k + "']").text, row[k]
            )

    def test_projected_groups_use_correct_measurements(self):
        rng = np.random.default_rng(12019)
        for _ in range(15):
            x = rng.integers(2, size=(2, 192, 3))
            e = scan.demo()
            e.predictions.update(WT=x[0], A40T=x[1])
            e.measured["WT"] = rng.integers(-1, 2, size=(40, 3))
            r = scan.run([e], "demo", edit="demo-A40T", sites=[12, 86, 164])
            t = r["panels"][0]["example"]
            for role, ix in zip(
                groups.ROLES, ((1, 0, 2), (0, 1, 2), (0, 2, 1)), strict=True
            ):
                p = groups.orient(t, role)
                self.assertEqual(
                    p["observed"], effect.observed(e.measured["WT"][:, ix])
                )
                for name, rows in zip(
                    ("groups_before", "groups_after"), x, strict=True
                ):
                    y = rows[64:, ix]
                    for i, cell in enumerate(p[name]):
                        keep = (2 * y[:, 0] + y[:, 2]) == i
                        self.assertEqual(cell["n"], int(keep.sum()))
                        self.assertEqual(cell["marked"], int(y[keep, 1].sum()))


if __name__ == "__main__":
    unittest.main()
