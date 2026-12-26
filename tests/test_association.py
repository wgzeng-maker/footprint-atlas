"""End-to-end prediction checks. Cover missing information, ties and direct table inspection."""

from contextlib import redirect_stdout, redirect_stderr
from dataclasses import replace
import csv
import gzip
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET

import numpy as np
from footprint_atlas import (
    association as a,
    association_report as export,
    data,
    cli,
    store,
)


def run(*args, bad=False):
    output = io.StringIO()
    with redirect_stdout(output), redirect_stderr(output):
        if bad:
            with unittest.TestCase().assertRaises(SystemExit) as err:
                cli.main(list(map(str, args)))
            unittest.TestCase().assertEqual(err.exception.code, 2)
        else:
            cli.main(list(map(str, args)))
    return output.getvalue()


def record():
    x = ["00", "11"] * 96
    y = ["10", "01"] * 96

    def sample(dna, rows):
        return dict(dna=dna, model=rows, observed=["00", "11", "??", "01", "1?"] * 8)

    return dict(
        windows=[
            dict(
                name="pair",
                samples={
                    "WT": sample("GCT" + "A" * 96 + "GCT", x),
                    "swap": sample("GCT" + "A" * 47 + "T" + "A" * 48 + "GCT", y),
                },
            )
        ]
    )


def block():
    return data.checked(data.from_records(record(), "fixture"), "predicted")[0]


class CheckAssociations(unittest.TestCase):
    def test_change(self):
        rec, nodes, table = a.compute(block(), "swap", a.Options())
        self.assertEqual(rec["squared_points"], 10000)
        self.assertEqual(rec["supported"], 1)
        probe = rec["probes"][0]
        self.assertEqual(probe["direction"], "both follow")
        self.assertEqual((probe["pilot"], probe["later"]), (-1, -1))
        self.assertEqual(
            (probe["observed"], probe["original_called"], probe["original_total"]),
            (1, 24, 40),
        )
        self.assertLess(probe["low"], probe["observed"])
        self.assertEqual(rec["recorded"], 1)
        self.assertEqual(nodes[0]["observed"], 32)
        np.testing.assert_array_equal(table[0, 12:], [8, 8, 0, 8, 0, 8, 0, 0, 8])
        pair = export.pair(table, [100, 1])
        self.assertEqual(pair, probe)

    def test_missing_and_depth(self):
        for offset in (2, 88, 134):
            w = block()
            w.predictions["swap"][offset, 0] = -1
            rec, _, ledger = a.compute(w, "swap", a.Options())
            if offset < 64:
                self.assertEqual(rec["probes"], [])
                self.assertEqual(rec["squared_points"], 10000)
                self.assertEqual(a.detail(ledger[0])["pilot_status"], "missing")
            else:
                self.assertEqual(rec["comparison"], "missing_predictions")
                self.assertIsNone(rec["squared_points"])
                self.assertEqual(rec["probes"][0]["direction"], "unresolved")
        w = block()
        w.predictions["WT"] = w.predictions["WT"][:64]
        rec, _, _ = a.compute(w, "swap", a.Options())
        self.assertEqual(rec["comparison"], "few_draws")
        self.assertEqual(rec["probes"][0]["pilot"], -1)
        self.assertIsNone(rec["probes"][0]["later"])

    def test_holdout_does_not_choose_highlights(self):
        w = next(data.files("demo"))
        r, nodes, t = a.compute(w, "reverse", a.Options())
        self.assertEqual(len(r["probes"]), 5)
        self.assertEqual(
            len({k for p in r["probes"] for k in (p["left"], p["right"])}), 10
        )
        changed = replace(
            w, predictions={k: v.copy() for k, v in w.predictions.items()}
        )
        changed.predictions["reverse"][64:] = -1
        other, _, q = a.compute(changed, "reverse", a.Options())
        self.assertEqual(other["comparison"], "missing_predictions")
        np.testing.assert_array_equal(q[:, :5], t[:, :5])
        self.assertEqual(len(other["probes"]), 5)
        self.assertTrue(all(p["later"] is None for p in other["probes"]))

    def test_grids(self):
        w = next(data.files("demo"))
        r, nodes, t = a.compute(w, "lost", a.Options())
        self.assertEqual(r["comparison"], "changed_grid")
        self.assertEqual(sum(n["status"] == "lost" for n in nodes), 1)
        self.assertEqual(len(t), 0)
        rec, _, _ = a.compute(w, "reverse", a.Options(common=True))
        self.assertEqual(rec["comparison"], "changed_grid")
        common = []
        for tag in w.edits:
            r, ns, t = a.compute(w, tag, a.Options(common=True, shared=True))
            common.append({q["position"] for q in ns if q["status"] == "retained"})
        self.assertTrue(common[0] and all(v == common[0] for v in common))
        rec, _, t = a.compute(w, "same", a.Options(separation=999))
        self.assertEqual(rec["comparison"], "no_eligible_pair")
        self.assertGreater(len(t), 0)
        rec, _, t = a.compute(w, "same", a.Options(guard=1024))
        self.assertEqual(len(t), 0)
        self.assertEqual(rec["comparison"], "no_eligible_pair")

    def test_constant(self):
        w = block()
        w.predictions["WT"][:] = 1
        rec, _, t = a.compute(w, "swap", a.Options())
        self.assertEqual(rec["comparison"], "no_informative_pair")
        self.assertIsNone(rec["squared_points"])
        self.assertEqual(a.detail(t[0])["third_status"], "uninformative")
        self.assertIsNone(a.detail(t[0])["third"])

    def test_import_and_verify(self):
        with TemporaryDirectory() as temp:
            src = Path(temp) / "input.json"
            src.write_text(json.dumps(record()))
            out = Path(temp) / "out"
            visible = run(
                "association",
                "--input",
                src,
                "--out",
                out,
                "--links",
                "0",
                "--all-links",
            )
            self.assertIn("No pilot highlights", visible)
            self.assertIn("match the manifest", run("verify", out))
            self.assertIn(
                "both follow", run("show", out, "pair-swap", "--pair", 1, 100)
            )
            self.assertIn(
                "below the distance",
                run(
                    "association",
                    "--input",
                    src,
                    "--edit",
                    "pair-swap",
                    "--separation",
                    110,
                    "--pair",
                    1,
                    100,
                ),
            )
            g = ET.parse(out / "networks/pair-swap.graphml")
            keys = [k.get("id") for k in g.findall(".//{*}key")]
            self.assertEqual(len(keys), len(set(keys)))
            self.assertEqual(len(g.findall(".//{*}edge")), 1)
            self.assertEqual(len(g.findall(".//{*}node")), 2)
            self.assertTrue(all(d.get("key") in keys for d in g.findall(".//{*}data")))
            with gzip.open(out / "pairs/pair-swap.csv.gz", "rt") as f:
                self.assertEqual(next(csv.DictReader(f))["rank"], "0")
            run("association", "--input", src, "--out", out, bad=True)
            run("show", out, "pair-swap", "--site", 1, bad=True)
            run("show", out, "pair-swap", "--pair", 2, 3, bad=True)
            run(
                "association",
                "--input",
                src,
                "--out",
                Path(temp) / "fail",
                "--edit",
                "pair-swap",
                "--pair",
                0,
                1,
                bad=True,
            )
            self.assertFalse((Path(temp) / "fail").exists())
            (out / "changes.csv").write_text("changed")
            with self.assertRaises(ValueError):
                store.verify(out)
            run("show", out, bad=True)

    def test_no_predictions(self):
        with TemporaryDirectory() as temp:
            src = Path(temp) / "data.json"
            info = record()
            for obj in info["windows"][0]["samples"].values():
                obj.pop("model")
            src.write_text(json.dumps(info))
            run("association", "--input", src, bad=True)
        for flags in (
            ["--pair", "1", "2"],
            ["--links", "-1"],
            ["--all-links"],
            ["--map", "unused"],
            ["--guard", "-2"],
            ["--separation", "0"],
        ):
            run("association", "--demo", *flags, bad=True)

    def test_archive(self):
        case = run(
            "association", "--archive", "--edit", "W13-G913T", "--pair", 604, 1261
        )
        for label in ("-60.5", "-36.0", "+40.4", "disagree", "77/117"):
            self.assertIn(label, case)
