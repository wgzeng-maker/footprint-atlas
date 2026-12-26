"""Cross-check every terminal example against the measured evidence."""

from contextlib import redirect_stdout
from io import StringIO
import unittest

from . import terminal as t


class Review(unittest.TestCase):
    def test_all(self):
        choices = [r for r in t.read("human_choices") if r["band"] == "spaced"]
        self.assertEqual(len(choices), 708)
        for r in choices:
            out = t.comparison(r["region"], r["rule"])
            z = out["probabilities"]
            self.assertIn(out["num"][1], z)
            self.assertAlmostEqual(sum(z.values()), 1)
            self.assertAlmostEqual(sum(k * p for k, p in z.items()), out["expected"])
            self.assertGreaterEqual(out["p"], out["minimum"])

    def test_display(self):
        stream = StringIO()
        with redirect_stdout(stream):
            t.show("8-20")
        txt = stream.getvalue()
        for s in (
            "24/52",
            "12/50",
            "96.03067%",
            "11.96",
            "Same sites",
            "Only one count",
        ):
            self.assertIn(s, txt)
        self.assertEqual(txt.count("96.03067%"), 1)
        with self.assertRaises(ValueError):
            t.show("unknown")

    def test_mouse(self):
        for k, expected in enumerate((1161, 2200, 14), 1):
            self.assertEqual(int(t.mouse(str(k))["variable"]), expected)
        self.assertEqual(
            [r["attainable"] for r in t.results().values()], ["1", "3", "0"]
        )
