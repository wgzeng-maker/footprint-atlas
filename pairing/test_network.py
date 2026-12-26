"""Terminal and GraphML checks with no model installation."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import unittest
from xml.etree import ElementTree as ET
from . import network, terminal


class Reviewer(unittest.TestCase):
    def test_graph(self):
        self.assertEqual(
            network.graph("W00"), Path(__file__).with_name("W00.graphml").read_bytes()
        )
        s = ET.fromstring(network.graph("W00"))
        keymap = {r.get("id"): r.get("for") for r in s.findall("{*}key")}
        panel = s.find("{*}graph")
        self.assertEqual(panel.get("edgedefault"), "undirected")
        nodes = {n.get("id") for n in panel.findall("{*}node")}
        edges = panel.findall("{*}edge")
        self.assertEqual(len(edges), 7)
        for item in edges:
            self.assertTrue(item.get("source") in nodes and item.get("target") in nodes)
            m = {z.get("key"): z.text for z in item}
            self.assertEqual(
                sum(int(v) for k, v in m.items() if k.startswith("count_")),
                int(m["total"]),
            )
            self.assertTrue(all(keymap[k] == "edge" for k in m))
            if item.get("source") == "p849":
                self.assertEqual(m["called"], "0")
                self.assertNotIn("measured", m)
                self.assertEqual(m["has_score"], "false")
                self.assertEqual(m["defined_for_every_completion"], "false")
        self.assertEqual(len(nodes), len({p for k in network.edges("W00") for p in k}))

    def test_terminal(self):
        buf = StringIO()
        with redirect_stdout(buf):
            terminal.overview()
            terminal.region("W00", (1014, 849))
            terminal.region("W65", (851, 992))
            with self.assertRaises(ValueError):
                terminal.region("W01", (500, 511))
            with self.assertRaises(ValueError):
                network.graph("R00")
        text = buf.getvalue()
        for marker in (
            "15.7%",
            "0.36%",
            "Withheld",
            "47.3% to 94.8%",
            "2072 same",
            "324 split",
        ):
            self.assertIn(marker, text)
