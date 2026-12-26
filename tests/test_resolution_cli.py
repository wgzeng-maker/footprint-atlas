"""Exercises the offline preflight and keeps molecule calls separate from forecasts."""

from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
import tempfile
import unittest

from footprint_atlas import cli

SAMPLE = ("--counts", "0,2,2,0,2,0,0,2", "2,0,0,2,0,2,2,0")


class Command(unittest.TestCase):
    def call(self, *args, error=False):
        stream = io.StringIO()
        with redirect_stderr(stream), redirect_stdout(stream):
            if error:
                with self.assertRaises(SystemExit) as cm:
                    cli.main(["resolution", *map(str, args)])
                self.assertEqual(cm.exception.code, 2)
            else:
                cli.main(["resolution", *map(str, args)])
        return stream.getvalue()

    def summary(self, *args):
        return json.loads(self.call(*args, "--json"))

    def test_depth(self):
        flags = ("--tests", 742, "--direction", "up")
        for n in (0, 12, 13):
            r = self.summary("--depth", n, n, *flags)
            self.assertEqual(r["first_balanced_depth"], 13)
            self.assertEqual(r["depth_sufficient"], n >= 13)
            self.assertNotIn("p", r)
        self.assertIn("cannot pass", self.call("--depth", 12, 12, *flags))
        for k in (1, 2, 4):
            row = self.summary("--depth", 11, 4, "--order", k, "--depth", 12, 5)
            self.assertEqual(row["sizes"], [[11, 4], [12, 5]])
            self.assertEqual(row["order"], k)

    def test_exhausted_margins(self):
        result = self.summary("--counts", "4,0,0,4,0,0,0,0", "4,0,0,4,0,0,0,0")
        self.assertEqual(result["status"], "fixed by margins")
        self.assertEqual(result["possible"], 1)
        self.assertTrue(result["depth_sufficient"])
        self.assertFalse(result["passed"])
        self.assertEqual(result["log_interval_95"], [None, None])
        self.assertIn("one answer", self.call("--counts", "10,0", "10,0"))

    def test_counts(self):
        # Conditional integer weights 1, 256, 1 at the ideal eight-row example.
        result = self.summary(*SAMPLE)
        self.assertAlmostEqual(float(result["p"]), 2 / 258)
        self.assertEqual(result["minimum"], result["best_by_depth"])
        self.assertTrue(result["passed"])
        self.assertEqual(result["possible"], 3)
        self.assertEqual(result["observed_excess"], -1)
        self.assertIsNone(result["log_interval_95"][0])
        self.assertLess(result["log_interval_95"][1], 0)
        self.assertFalse(self.summary(*SAMPLE, "--tests", 7)["passed"])
        up = self.summary(*SAMPLE, "--direction", "up")
        self.assertEqual(float(up["p"]), 1)
        self.assertTrue(up["depth_sufficient"])
        self.assertEqual(up["status"], "testable")
        down = self.summary(*SAMPLE, *SAMPLE, "--direction", "down")
        self.assertEqual(down["possible"], 5)
        self.assertAlmostEqual(float(down["p"]), 1 / 258**2)
        self.assertIn("Passed", self.call(*SAMPLE))

    def test_fisher(self):
        r = self.summary(
            "--counts", "6,0", "0,4", "--direction", "up", "--alpha", "1/210"
        )
        self.assertEqual(r["order"], 1)
        self.assertAlmostEqual(float(r["p"]), 1 / 210)
        self.assertTrue(r["passed"])
        self.assertFalse(
            self.summary(
                "--counts", "6,0", "0,4", "--direction", "up", "--alpha", "1/211"
            )["passed"]
        )
        self.assertIn(
            "e-", self.summary("--depth", 1000, 1000, "--order", 1)["best_by_depth"]
        )

    def test_bad(self):
        for arg in (
            ("--counts", "-1,9", "5,4"),
            ("--counts", "0,0,0", "1,0,0"),
            ("--depth", -1, 6),
            ("--depth", 1, 1, "--order", 17),
            (*SAMPLE, "--order", 3),
            (*SAMPLE, "--guard", 3),
            (*SAMPLE, "--depth", 1, 1),
            (*SAMPLE, "--tests", 0),
            (*SAMPLE, "--alpha", "1/0"),
            (*SAMPLE, "--alpha", "1"),
            (*SAMPLE, "--alpha", "1e-10000000000"),
            (*SAMPLE, "--alpha", "0"),
            (*SAMPLE, "--counts", "3,3", "4,2"),
        ):
            with self.subTest(arg=arg):
                self.call(*arg, error=True)

    def test_measured(self):
        with tempfile.TemporaryDirectory() as d:
            a, b = Path(d) / "one.json", Path(d) / "two.json"
            dna = "GCAA" * 3 + "A" * 72
            records = {
                "WT": {"dna": dna, "observed": ["?01", "1??", "?1?", "000", "111"]},
                "trial": {"dna": dna[:-1] + "T", "model": ["001"] * 12},
            }
            doc = {"windows": [{"name": "mock", "samples": records}]}
            a.write_text(json.dumps(doc))
            common = ("--input", a, "--edit", "mock-trial", "--sites", 1, 5, 9)
            self.assertIn("both required", self.call(*common, error=True))
            records["trial"]["observed"] = ["??0", "000", "000", "111", "111", "?11"]
            a.write_text(json.dumps(doc))
            r = self.summary(*common)
            self.assertEqual(r["available"], [[5, 6]])
            self.assertEqual(r["sizes"], [[2, 4]])
            self.assertEqual(r["status"], "too few for any exchange")
            records["trial"]["observed"] = ["??1", "0?0"]
            b.write_text(json.dumps(doc))
            both = (*common, "--input", b)
            self.assertEqual(self.summary(*both)["sizes"], [[2, 4], [2, 0]])
            self.assertIn("no comparison", self.call(*both))
            self.assertIn(
                "separate inputs", self.call(*common, "--input", a, error=True)
            )
            records["trial"]["dna"] = records["trial"]["dna"][:-1] + "G"
            b.write_text(json.dumps(doc))
            self.assertIn("agree across strata", self.call(*both, error=True))
            for extra in [
                ("--guard", 100),
                ("--sites", 5, 1),
                ("--sites", 4),
                ("--sites", 1, 1),
                ("--map", "x"),
                ("--edit", "other"),
            ]:
                self.call(*common, *extra, error=True)


if __name__ == "__main__":
    unittest.main()
