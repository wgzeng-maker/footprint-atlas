"""Check offline SVG, GraphML and coverage records, including a missing region."""

from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET
import unittest

import networks


class MapTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = networks.data()

    def test_every_grid_has_correct_edge_mass(self):
        self.assertEqual(len(self.d), 83 * 9)
        for m, rows in self.d.values():
            g = ET.fromstring(networks.graphml(m, rows)).find("{*}graph")
            self.assertEqual(g.attrib["edgedefault"], "undirected")
            self.assertEqual(len(g.findall("{*}node")), len(rows) + 2)
            counts = {"ref": 0, "alt": 0}
            shares = {"ref": 0, "alt": 0}
            for edge in g.findall("{*}edge"):
                src = edge.attrib["source"]
                r = {x.attrib["key"]: x.text for x in edge}
                n = int(r["count"])
                self.assertGreater(n, 0)
                self.assertEqual("outside_mean" in r, n >= 5)
                self.assertEqual("outside_sd" in r, n >= 5)
                counts[src] += n
                shares[src] += float(r["fraction"])
            for t in shares:
                self.assertEqual(counts[t], int(m["n_" + t]) if rows else 0)
                self.assertAlmostEqual(shares[t], float(bool(rows)))
            doc = ET.fromstring(networks.graphic(m, rows))
            self.assertEqual("Unresolved" in "".join(doc.itertext()), not rows)

    def test_missing_never_draws_edges_and_export_does_not_overwrite(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "gallery"
            self.assertEqual(networks.export(self.d, out, 64, 50, "1-07"), (1, 1))
            self.assertTrue((out / "index.csv").is_file())
            with self.assertRaises(FileExistsError):
                networks.export(self.d, out, 64, 50, "1-07")
            with self.assertRaises(ValueError):
                networks.export(self.d, Path(tmp) / "absent", 64, 50, "unknown")
