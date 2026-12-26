"""Run the prediction maps, compare each network edge and protect assay omissions."""

from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from tempfile import TemporaryDirectory
import io
import csv
import gzip
import unittest
from xml.etree import ElementTree as ET

from footprint_atlas import (
    cli,
    data,
    design,
    workflow,
    changes,
    store,
    thresholds,
    coupling_cli,
)


def call(*args, fail=False):
    out = io.StringIO()
    with redirect_stdout(out), redirect_stderr(out):
        try:
            cli.main(list(map(str, args)))
        except SystemExit:
            if not fail:
                raise
        else:
            if fail:
                raise AssertionError("Bad input was accepted")
    return out.getvalue()


class Maps(unittest.TestCase):
    def setUp(self):
        t = TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.root = Path(t.name)

    def test_complete_and_missing(self):
        base = self.root / "demo"
        call("run", "--demo", "--out", base)
        files = store.verify(base)["files"]
        for name in ["changes.csv", "changes.graphml", "changes.html"]:
            self.assertIn(name, files)
        doc = changes.document(store.read_report(base))
        with open(base / "changes.csv") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 8)
        self.assertEqual(len(rows), len(list(changes.records(doc))))
        simple = {r["edit"]: r for r in doc["rows"]}
        self.assertEqual(simple["test-lost"]["status"], "grid_changed")
        self.assertEqual(simple["test-incomplete"]["status"], "missing_calls")
        self.assertEqual(simple["test-reverse"]["within"]["grade"], "both")
        self.assertEqual(simple["test-reverse"]["exception"]["grade"], "crossed")
        self.assertIsNone(simple["test-reverse"]["within"]["original"])
        self.assertIn(
            "test-incomplete", call("show", base, "--changes", "--window", "test")
        )
        self.assertIn("First check", call("show", base, "test-reverse", "--changes"))
        self.assertIn("Model predictions", call("show", base, "--changes"))
        for a in (
            ["--pair", "1", "5"],
            ["blah"],
            ["test-reverse", "--window", "test"],
            ["--site", "0"],
        ):
            call("show", base, "--changes", *a, fail=True)
        html = (base / "changes.html").read_text()
        self.assertIn("default-src 'none'", html)
        root = ET.parse(base / "changes.graphml")
        graph = root.find("{*}graph")
        keys = {k.attrib["id"] for k in graph.findall("{*}node")}
        edges = graph.findall("{*}edge")
        self.assertEqual(len(edges), sum(bool(r["left"]) for r in rows))
        for e in edges:
            self.assertTrue({e.attrib["source"], e.attrib["target"]} <= keys)
        self.assertEqual(
            1, len(set(e.attrib["target"] for e in edges if e.attrib["source"] == "e2"))
        )
        (base / "changes.csv").write_text("changed")
        call("show", base, "--changes", fail=True)

    def test_empty_followup(self):
        root = self.root / "first"
        call("pilot", "--demo", "--out", root)
        self.assertNotIn("changes.csv", store.verify(root)["files"])
        call("show", root, "--changes", fail=True)

    def test_without_browser(self):
        root = self.root / "no"
        call("run", "--demo", "--no-html", "--out", root)
        self.assertFalse(any(root.glob("*.html")))
        self.assertIn(
            "Original measurements unavailable",
            call("show", root, "--changes", "test-reverse"),
        )

    def test_measured_and_supplied(self):
        def run(mode):
            root = self.root / mode
            dna = "GCAA" * 6 + "AAAA"
            observed = [
                "00?0?1",
                "01?011",
                "1?0000",
                "111111",
                "000000",
                "101010",
                "11???0",
            ]
            wt = dict(dna=dna, observed=observed, model=["010101", "101010"] * 96)
            alt = dict(
                dna=dna[:-1] + "T",
                observed=["001111", "011111", "00000?", "?11111", "110000", "000011"],
                model=["111111", "000000"] * 96,
            )
            body = dict(windows=[dict(name="test", samples={"WT": wt, "alt": alt})])
            blocks = data.checked(data.from_records(body, "demo"), mode)
            doc = workflow.run(blocks, design.Settings(mode=mode, guard=0), root)
            r = next(r for r in doc["records"] if r["source"] == "measured")
            with gzip.open(root / r["counts"], "rt") as f:
                values = list(csv.DictReader(f))
            self.assertEqual(len(values), 15)
            for v in values:
                h = [
                    tuple(
                        int(v[k + t])
                        for t in ("00", "01", "10", "11", "0x", "1x", "x0", "x1", "xx")
                    )
                    for k in ("wt", "alt")
                ]
                status, lo, hi = thresholds.export(*h)
                self.assertEqual(status, v["shift_status"])
                self.assertEqual(
                    (lo, hi), (float(v["shift_min"]), float(v["shift_max"]))
                )
            return doc, root

        doc, base = run("both")
        r = changes.document(doc)["rows"][0]
        self.assertEqual(sum(r["exception"]["original"]), 7)
        self.assertIn(
            "Could each site move",
            call("show", base, "test-alt", "--source", "measured", "--pair", "1", "5"),
        )
        doc, base = run("measured")
        self.assertNotIn("changes.csv", store.verify(base)["files"])
        call("show", base, "--changes", fail=True)
        dest = self.root / "network"
        call("coupling", "--reports", base, "--out", dest)
        with gzip.open(dest / "samples.csv.gz", "rt") as f:
            values = list(csv.DictReader(f))
        self.assertEqual(len(values), 15)
        self.assertTrue(all(v["shift_status"] for v in values))
        self.assertEqual(list(coupling_cli.shift_results({}, True))[1][2][0], "absent")

    def test_inputs(self):
        self.assertEqual(thresholds.export([0] * 9, [1] * 9), ("empty", None, None))
        with self.assertRaises(ValueError):
            changes.changes(([1] * 4, [2] * 4))
        with self.assertRaises(ValueError):
            changes.document({"records": []})
        h = {
            "edit": "x",
            "window": "w",
            "changes": [2],
            "grid": "matched",
            "pairs": {"status": "scored", "pairs": 2},
        }
        with self.assertRaises(ValueError):
            changes.entry(h)
