"""Order comparisons always retain missing symbols, coordinate names and provenance."""

from contextlib import redirect_stdout, redirect_stderr
import io
import json
from pathlib import Path
import tempfile
import unittest

from footprint_atlas import cli


class OrderCommand(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.a, self.b = Path(d.name) / "first.csv", Path(d.name) / "second.csv"

    def call(self, *args, fail=False):
        stream = io.StringIO()
        with redirect_stdout(stream), redirect_stderr(stream):
            if fail:
                with self.assertRaises(SystemExit) as cm:
                    cli.main(["order", *map(str, args)])
                self.assertEqual(cm.exception.code, 2)
            else:
                cli.main(["order", *map(str, args)])
        return stream.getvalue()

    def result(self, *args):
        return json.loads(self.call(*args, "--json"))

    def test_two_ways_and_rule(self):
        d = self.result(
            "--demo",
            "--sites",
            104,
            109,
            "--rule",
            "104,109",
            "--threshold",
            2,
            "--rule",
            "109|104",
        )
        self.assertEqual(d["rules"][0]["min"], d["rules"][2]["min"])
        self.assertEqual(d["rules"][1]["event"], "104 or 109")
        self.assertEqual(d["directions"]["more"]["guaranteed"]["min"], 0.38)
        self.assertEqual(d["directions"]["less"]["guaranteed"]["event"], "109")
        self.assertIn("Empirical bounds", self.call("--demo"))

    def test_polarity_and_limits(self):
        self.a.write_text("pattern,first,second\n00,7,0\n01,0,7\n?1,2,1\n")
        d = self.result("--table", self.a, "--flip", 1, "--rule", "1,2")
        self.assertEqual(d["rules"][0]["min"], 7 / 8 - 2 / 9)
        self.assertEqual(d["rules"][0]["second"]["unknown"], 1)
        self.assertEqual(d["rules"][0]["max"], 1.0)
        self.assertEqual(d["pair"][0]["cells"], [0, 0, 0, 7, 0, 0, 0, 2, 0])
        text = self.result("--table", self.a, "--max-opposing", 0)
        self.assertIsNone(text["pair"][0]["worst"])

    def test_absolute_calibration(self):
        self.a.write_text("pattern,first,second\n0,1,3\n1,3,1\n")
        c = self.result("--table", self.a, "--targets", 1, ".5")["calibration"]
        self.assertEqual(c["increasing_error"], 0.125)
        self.assertEqual(c["arbitrary_lower_bound"], 0.125)
        c = self.result("--table", self.a, "--targets", "1/4", "3/4")["calibration"]
        self.assertEqual(c["increasing_error"], 0.25)
        self.assertEqual(c["arbitrary_lower_bound"], 0)
        self.assertIn(
            "rate error", self.call("--table", self.a, "--targets", "1/4", "3/4")
        )

    def test_pilot_ties(self):
        self.a.write_text("pattern,first,second\n00,9,1\n11,1,9\n")
        self.b.write_text("pattern,first,second\n01,8,2\n10,2,8\n")
        r = self.result("--table", self.a, "--held", self.b)
        later = r["directions"]["more"]["guaranteed"]["held"]
        self.assertEqual((later["min"], later["max"]), (0, 0))
        self.assertEqual((later["all_tied_min"], later["all_tied_max"]), (-0.6, 0.6))
        self.assertIn("All tied rules", self.call("--table", self.a, "--held", self.b))
        self.call("--table", self.a, "--held", self.a, fail=True)
        self.b.write_text("pattern,first,second\n0,2,2\n")
        self.call("--table", self.a, "--held", self.b, fail=True)

    def test_bad_inputs(self):
        for case in (
            ("--demo", "--rule", "1,2|"),
            ("--demo", "--rule", "1,1"),
            ("--demo", "--rule", 3),
            ("--demo", "--sites", 4, 3),
            ("--demo", "--threshold", 3),
            ("--demo", "--guard", 1),
            ("--demo", "--held", self.b),
            ("--demo", "--max-opposing", -1),
            ("--demo", "--flip", 2, 2),
            ("--demo", "--flip", 3),
            ("--demo", "--targets", "NaN", 1),
            ("--demo", "--targets", 0, "1/0"),
            ("--demo", "--targets", 0, "1e-1000000000"),
        ):
            with self.subTest(case=case):
                self.call(*case, fail=True)
        for data in (
            "",
            "01,a,0",
            "11,2,0\n11,0,1",
            "x,2,1",
            "10,2,0",
            "01,1,2\n0,1,3",
            "10,1,-1",
            "01,1,1,0",
        ):
            self.a.write_text("pattern,first,second\n" + data)
            self.call("--table", self.a, fail=True)

    def test_actually_measured(self):
        dna = "GCAA" * 3 + "A" * 72
        samples = {
            "WT": {"dna": dna, "observed": ["1??", "000", "111"]},
            "trial": {"dna": dna[:-1] + "T", "model": ["111"] * 3},
        }
        doc = {"windows": [{"name": "mock", "samples": samples}]}
        self.a.write_text(json.dumps(doc))
        flags = ("--input", self.a, "--edit", "mock-trial")
        self.call(*flags, fail=True)
        samples["trial"]["observed"] = ["100", "0?1"]
        self.a.write_text(json.dumps(doc))
        d = self.result(*flags, "--sites", 1, 5, "--rule", "1,5")
        self.assertEqual(d["source"], "measured")
        self.assertEqual(d["rules"][0]["first"]["unknown"], 1)
        self.assertEqual(d["rules"][0]["second"]["n"], 2)
        self.assertEqual(self.result(*flags)["sites"], [1, 5, 9])
        self.call(*flags, "--sites", 10, fail=True)
        self.call(*flags, "--guard", 90, fail=True)
        self.b.write_text(json.dumps(doc))
        self.assertIn(
            "held",
            self.result(*flags, "--held", self.b)["directions"]["more"]["guaranteed"],
        )
        samples["trial"]["dna"] = dna[:-1] + "C"
        self.b.write_text(json.dumps(doc))
        self.call(*flags, "--held", self.b, fail=True)
