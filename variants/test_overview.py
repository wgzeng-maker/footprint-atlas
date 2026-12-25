"""Bound the archive and the visual layer to exactly the same molecules."""

from contextlib import redirect_stdout
from csv import DictReader, DictWriter
import io
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET

import overview


def attrs(node):
    return {v.get("key"): v.text for v in node.findall("{*}data")}


class Windows(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = overview.HERE / "results/default"
        cls.entries = overview.load(cls.folder)

    def test_one_reference_and_all_sequences_counted(self):
        self.assertEqual(len(self.entries), 110)
        totals = []
        for name, panel in self.entries.items():
            chart = ET.fromstring(overview.graphic(panel))
            self.assertEqual(chart.get("role"), "img")
            graph = ET.fromstring(overview.graphml(panel)).find("{*}graph")
            self.assertEqual(attrs(graph)["window"], name)
            self.assertEqual(graph.get("edgedefault"), "undirected")
            nodes = {n.get("id"): attrs(n) for n in graph.findall("{*}node")}
            versions = {n: v for n, v in nodes.items() if v["kind"] == "DNA version"}
            self.assertEqual(len(versions), len(panel) + 1)
            self.assertEqual(
                {v["label"] for v in versions.values()},
                {"WT", *(e.name for e in panel)},
            )
            self.assertEqual(
                [n for n, v in versions.items() if v["label"] == "WT"], ["wt"]
            )
            for n, v in versions.items():
                links = [e for e in graph.findall("{*}edge") if e.get("source") == n]
                self.assertEqual(
                    sum(int(attrs(e)["count"]) for e in links),
                    128 if v["status"] == "usable" else 0,
                )
                self.assertEqual(len(set(e.get("target") for e in links)), len(links))
                if n != "wt":
                    totals.append(v["status"])
                for e in links:
                    stat = attrs(e)
                    self.assertEqual(int(stat["count"]) / 128, float(stat["fraction"]))
                    self.assertEqual("outside_mean" in stat, int(stat["count"]) >= 5)
                    self.assertIn(e.get("target"), overview.STATES)
        self.assertEqual(totals.count("usable"), 719)
        self.assertEqual(totals.count("unresolved"), 71)

    def test_w13_signed_effect_and_sparse_cell(self):
        rows = self.entries["W13"]
        self.assertEqual(
            [r.name for r in rows], ["C815G", "C908G", "G913T", "C908G+G913T"]
        )
        self.assertEqual(rows[1].changes()[3], 100 * (102 - 43) / 128)
        self.assertIsNone(rows[2].changes()[4])
        self.assertAlmostEqual(rows[-1].changes()[3], 100 * (103 - 43) / 128)
        for e in rows:
            self.assertAlmostEqual(sum(e.changes()[:4]), 0)
        f = io.StringIO()
        with redirect_stdout(f):
            overview.text(rows)
        for t in ("+46.1", "--", "-34.4"):
            self.assertIn(t, f.getvalue())

    def test_changed_shared_original_disallowed(self):
        with TemporaryDirectory() as d:
            d = Path(d)
            shutil.copyfile(self.folder / "edits.csv", d / "edits.csv")
            with (self.folder / "patterns.csv").open(newline="") as f:
                rows = list(DictReader(f))
            rows[0]["outer_ref"] = "0.1"
            with (d / "patterns.csv").open("w", newline="") as f:
                out = DictWriter(f, fieldnames=list(rows[0]))
                out.writeheader()
                out.writerows(rows)
            with self.assertRaisesRegex(ValueError, "original distribution"):
                overview.load(d)

    def test_export_empty_panel_and_protect_existing_directory(self):
        with TemporaryDirectory() as d:
            directory = Path(d) / "graphs"
            with redirect_stdout(io.StringIO()):
                overview.export({"R08": self.entries["R08"]}, directory)
            self.assertEqual(
                ET.parse(directory / "window-R08.graphml").findall(".//{*}edge"), []
            )
            with self.assertRaises(FileExistsError):
                overview.export(self.entries, directory)
