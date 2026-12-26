"""End-to-end check of the threshold calculator, including missing calls."""

from contextlib import redirect_stdout, redirect_stderr
from io import StringIO
import json
from pathlib import Path
import tempfile
from unittest import TestCase

from footprint_atlas.cli import main


class PatchCommand(TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.path = Path(d.name) / "data"
        self.path.write_text(
            "pattern,first,second\n?11,2,1\n?00,1,3\n01?,3,1\n001,1,2\n011,1,1\n"
        )

    def call(self, *args, fail=False):
        stream = StringIO()
        command = ["patch", *map(str, args)]
        with redirect_stdout(stream), redirect_stderr(stream):
            if fail:
                with self.assertRaises(SystemExit) as context:
                    main(command)
                self.assertEqual(context.exception.code, 2)
            else:
                main(command)
        return stream.getvalue()

    def result(self, *args):
        return json.loads(self.call(*args, "--json"))

    def test_two_extremes(self):
        info = self.result("--demo", "--anchor", 1, "--exact", "--witness")
        self.assertEqual(info["separate_change"], [-0.5, 0.5])
        self.assertEqual(info["linked_change"], [0.5, 0.5])
        self.assertEqual(
            info["groups"][0]["witnesses"][1], {"110": 1, "101": 1, "011": 1, "000": 1}
        )
        self.assertEqual(info["anchor"]["fraction"], "1/2")
        self.assertEqual(info["all_sites"]["fraction"], "1/4")
        self.assertIn(
            "Constructed examples",
            self.call("--demo", "--witness", "--anchor", 1, "--exact"),
        )
        self.assertIn(
            "state budget", self.call("--demo", "--exact", "--max-states", 1, fail=True)
        )

    def test_huge_counts(self):
        n = 10**12
        q = self.result("--totals", n, n // 2, n // 2, n // 2, "--witness")["groups"][0]
        self.assertEqual(q["separate"], [n // 4, 3 * n // 4])
        for h, yes in zip(q["witnesses"], q["separate"]):
            self.assertEqual(sum(h.values()), n)
            self.assertEqual(sum(v for w, v in h.items() if w.count("1") >= 2), yes)

    def test_unknown_labels_and_complete_rows(self):
        info = self.result(
            "--table", self.path, "--sites", 2, 5, 6, "--anchor", 5, "--exact"
        )
        a, b = info["groups"]
        self.assertEqual([a["complete"], b["complete"]], [2, 3])
        self.assertEqual(info["anchor"]["cells"], [[1, 0, 0, 1], [2, 0, 0, 1]])
        self.assertEqual(a["linked"], [3, 6])
        self.assertEqual(b["linked"], [2, 3])
        self.assertEqual(a["site_counts"], [[0, 3], [6, 6], [4, 7]])
        self.assertEqual(info["linked_change"], [-0.5, 0])
        self.assertEqual(
            self.result("--table", self.path, "--threshold", 1)["groups"][0]["linked"],
            [7, 8],
        )

    def test_measured_adapter(self):
        dna = "GCAA" * 3 + "A" * 72
        samples = {
            "WT": {"dna": dna, "observed": ["1??", "000", "111"]},
            "trial": {"dna": dna[:-1] + "T", "model": ["111"] * 3},
        }
        doc = {"windows": [{"name": "toy", "samples": samples}]}
        self.path.write_text(json.dumps(doc))
        flags = ("--input", self.path, "--edit", "toy-trial")
        self.call(*flags, fail=True)
        samples["trial"]["observed"] = ["100", "0?1"]
        self.path.write_text(json.dumps(doc))
        out = self.result(*flags, "--anchor", 1, "--exact")
        self.assertEqual(out["sites"], [1, 5, 9])
        self.assertEqual(out["groups"][0]["linked"], [1, 2])
        self.assertEqual(out["groups"][1]["linked"], [0, 1])
        self.call(*flags, "--sites", 9, 10, fail=True)
        self.call(*flags, "--guard", 90, fail=True)

    def test_errors(self):
        for args in (
            ("--demo", "--threshold", 4),
            ("--demo", "--sites", 1, 4, 3),
            ("--demo", "--edit", "x"),
            ("--demo", "--anchor", 22),
            ("--demo", "--guard", 2),
            ("--demo", "--max-states", 1),
            ("--totals", 4),
            ("--totals", 5, 7),
            ("--totals", 4, 1, 2, "--sites", 1),
            ("--totals", 5, 2, "--exact"),
            ("--totals", 4, 3, "--anchor", 1),
        ):
            self.call(*args, fail=True)
        self.path.write_text("pattern,first,second\n??,2,2\n")
        self.call("--table", self.path, "--exact", fail=True)
        self.assertEqual(self.result("--table", self.path)["linked_change"], [-1, 1])
        self.path.write_text("pattern,first,second\n01,10000,1\n10,0,1\n")
        self.call("--table", self.path, "--exact", "--threshold", 2, fail=False)
