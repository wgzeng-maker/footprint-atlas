"""End-to-end checks against small deterministic inputs, including bad data."""

from contextlib import redirect_stdout, redirect_stderr
import csv
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest
from xml.etree import ElementTree as ET

import numpy as np

from footprint_atlas import data, design, store, workflow, cli, web, pairs, review
from footprint_atlas.confirmation import assess


def sample(edit=42, rows=192, partial=False, n=64):
    ref = "GCAA" * n
    alt = ref[:edit] + "T" + ref[edit + 1 :]

    def record(dna, one):
        length = dna.count("G")
        full = ["1" * length if one else "0" * length for _ in range(rows)]
        measured = [str((i + (7 if one else 0)) % 10 < 8) for i in range(10)]
        measured = [("1" if c == "True" else "0") * length for c in measured]
        if partial:
            measured = [
                ("?" if i < 7 else r[0]) + r[1:] for i, r in enumerate(measured)
            ]
        return dict(dna=dna, model=full, observed=measured)

    return {
        "windows": [
            dict(
                name="region",
                samples={"WT": record(ref, False), "version": record(alt, True)},
            )
        ]
    }


def blocks(source=None, mode="both"):
    return data.checked(data.from_records(source or sample(), "Aligned"), mode)


def invoke(*args, bad=False):
    buf = io.StringIO()
    with redirect_stdout(buf), redirect_stderr(buf):
        if bad:
            with unittest.TestCase().assertRaises(SystemExit) as e:
                cli.main(list(map(str, args)))
            if e.exception.code != 2:
                raise AssertionError("Expected explicit input rejection")
        else:
            cli.main(list(map(str, args)))
    return buf.getvalue()


def records(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as f:
        return list(csv.DictReader(f))


class Run(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.loc = self.root / "results"
        self.src = self.root / "input.json"

    def save(self, doc):
        self.src.write_text(json.dumps(doc))
        return self.src

    def test_both_grids_and_measurement_selection(self):
        self.save(sample(partial=True))
        target = self.root / "labels.tsv"
        target.write_text(
            "window\tlabel\tstart\tstop\nregion\tleft\t0\t2\nregion\tgap\t2\t4\n"
        )
        text = invoke(
            "run",
            "--input",
            self.src,
            "--source",
            "both",
            "--out",
            self.loc,
            "--guard",
            "-1",
            "--radius",
            "22",
            "--targets",
            target,
            "--confirm",
            "--sensitivity",
        )
        self.assertIn("INDEPENDENT CHECK", text)
        self.assertIn("files match", invoke("verify", self.loc))
        report = store.read_report(self.loc)
        a, b = report["records"]
        self.assertEqual(a["source"], "predicted")
        self.assertEqual(b["source"], "measured")
        self.assertEqual(a["map"]["status"], "complete")
        self.assertEqual(
            a["map"]["breakdown"], dict(shared=0, total=1, within=0, remainder=1)
        )
        self.assertEqual(b["map"]["status"], "bounded")
        self.assertEqual(
            [row["status"] for row in b["targets"]], ["no_target", "one_at_most"] * 2
        )
        self.assertEqual(a["pairs"]["pairs"], 2016)
        self.assertEqual(b["pairs"]["supported"], 1953)
        self.assertIsNone(a["pairs"]["examples"][0]["paired_wt"]["q"])
        self.assertEqual(b["pairs"]["examples"][0]["paired_wt"]["q"], 1)
        self.assertEqual(b["pairs"]["examples"][0]["paired_alt"]["split"], 0)
        self.assertEqual(a["context"][0]["focus"], 1)
        self.assertEqual(a["context"][0]["low"], 1)
        self.assertTrue(b["context"][0]["low"] < b["context"][0]["high"])
        self.assertEqual(a["sensitivity"][0]["varied"], "default")
        self.assertEqual(len(records(self.loc / "confirmation.csv")), 3)
        self.assertEqual(len(records(self.loc / "sites.csv.gz")), 128)
        self.assertEqual(len(records(self.loc / "coverage.csv")), 16)
        self.assertEqual(len(records(self.loc / "profiles.csv.gz")), 2 * 4 * 64)
        self.assertIn(
            "43", invoke("show", self.loc, b["edit"], "--group", "hh", "--site", 43)
        )
        self.assertIn(
            "Group HH",
            invoke("show", self.loc, b["edit"], "--group", "HH", "--site", 1),
        )
        self.assertIn(
            "Definite members", invoke("show", self.loc, b["edit"], "--group", "LL")
        )
        self.assertIn("one edit", invoke("show", self.loc, "--group", "LL", bad=True))
        self.assertEqual(len(records(self.loc / "context.csv")), 8)
        details = invoke(
            "show", self.loc, a["edit"], "--source", "measured", "--pair", "1", "5"
        )
        self.assertIn("Fewer than five", details)
        self.assertIn("2 same, 0 split", details)
        self.assertIn("100.0% observed", details)
        self.assertIn("possibly no support", details)
        self.assertIn(
            "No two draws can differ",
            invoke(
                "show", self.loc, a["edit"], "--source", "predicted", "--pair", "1", "5"
            ),
        )
        original = invoke(
            "show", self.loc, a["edit"], "--source", "predicted", "--pair", "5", "1"
        )
        self.assertIn("MEASURED ORIGINAL ONLY", original)
        self.assertIn("100.0% observed", original)
        self.assertIn("2 same, 0 split", original)
        self.assertIn(
            "Pilot nominations",
            invoke("show", self.loc, b["edit"], "--source", "measured"),
        )
        self.assertIn(
            "No assay target", invoke("show", self.loc, b["edit"], "--site", "2")
        )
        self.assertIn(
            "Footprint placement",
            invoke("show", self.loc, b["edit"], "--span", "0", "15"),
        )
        self.assertIn("Window region", invoke("show", self.loc, "--window", "region"))
        self.assertIn("No matching", invoke("show", self.loc, "unknown", bad=True))
        for r in report["records"]:
            self.assertEqual(len(records(self.loc / r["counts"])), 2016)
            tree = ET.parse(self.loc / r["graph"])
            root = tree.getroot()
            names = [q.attrib["id"] for q in root.findall("{*}key")]
            self.assertEqual(len(names), len(set(names)))
            self.assertTrue(
                all(t.attrib["key"] in names for t in root.findall(".//{*}data"))
            )
            self.assertEqual(len(root.findall(".//{*}node")), 70)
        rows = records(self.loc / b["counts"])
        self.assertEqual(tuple(rows[0]), pairs.MEASURED_COLUMNS)
        self.assertEqual(tuple(records(self.loc / a["counts"])[0]), pairs.PAIR_COLUMNS)
        self.assertEqual(
            (rows[0]["wtx1"], rows[0]["altx1"], rows[0]["wtxx"]), ("7", "5", "0")
        )
        self.assertTrue(all(row["large"] == "" for row in rows if row["left"] == "1"))
        self.assertTrue(all(row["pilot_delta"] == "" for row in rows))
        html = (self.loc / "report.html").read_text()
        self.assertNotIn(str(self.root), html)
        self.assertNotIn("GCAA" * 6, html)
        self.assertNotIn("@@SCRIPT@@", html)
        self.assertIn("default-src 'none'", html)

    def test_archived_pair_without_partial_columns(self):
        path = self.root / "pairs"
        path.mkdir()
        with gzip.open(path / "old.csv.gz", "wt", newline="") as f:
            out = csv.writer(f)
            out.writerow(pairs.PAIR_COLUMNS)
            out.writerow((1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "", "", "", "0", "", ""))
        row = dict(
            counts="pairs/old.csv.gz", source="measured", pairs=dict(n_ref=20, n_alt=34)
        )
        buf = io.StringIO()
        with redirect_stdout(buf):
            review.pair(self.root, row, (2, 1))
        self.assertEqual(buf.getvalue().count("older file"), 1)
        self.assertIn("70 same, 72 split", buf.getvalue())

    def test_partial_pairs(self):
        x = np.random.default_rng(7).integers(-1, 2, (101, 11))
        ij = np.triu_indices(x.shape[1], 1)
        complete = pairs.counts(x, ij)
        partial = pairs.partial_counts(x, ij, complete)
        for k, (i, j) in enumerate(zip(*ij, strict=True)):
            self.assertEqual(
                partial[k].tolist(),
                [
                    int(((x[:, i] == a) & (x[:, j] == b)).sum())
                    for a, b in [(0, -1), (1, -1), (-1, 0), (-1, 1), (-1, -1)]
                ],
            )
            self.assertEqual(complete[k].sum() + partial[k].sum(), len(x))

    def test_guard_and_grid(self):
        doc = sample(edit=40)
        w = blocks(doc)[0]
        settings = design.Settings(radius=25, min_sites=2)
        a = workflow.comparison(w, "version", settings, "predicted")[0]
        self.assertEqual(a["grid"], "grid_changed")
        self.assertEqual(a["lost"], [41])
        self.assertIsNone(a["pairs"]["large"])
        self.assertFalse(any(x["pair_grid"] for x in a["sites"]))
        self.assertEqual(assess(w, "version", settings, 3)["status"], "grid_changed")
        doc["windows"][0]["samples"]["keep"] = sample()["windows"][0]["samples"][
            "version"
        ]
        w = blocks(doc)[0]
        shared = design.Settings(radius=25, min_sites=2, shared=True, guard=-1)
        ma, mb = [design.grid(w, k, shared, groups=True).retained for k in w.edits]
        self.assertTrue(np.array_equal(ma, mb))
        self.assertNotIn(41, ma)
        rec = workflow.comparison(w, "keep", shared, "predicted")[0]
        affected = next(x for x in rec["sites"] if x["position"] == 41)
        self.assertEqual(affected["group_reason"], "other_version")
        self.assertTrue(affected["pair_grid"])
        self.assertEqual(affected["pair_reason"], "included")
        self.assertEqual(
            design.grid(w, "keep", settings).retained.tolist(),
            [i for i in range(1, 256, 4) if abs(i - 42) > 5],
        )

    def test_measurement_safeguards(self):
        w = blocks()[0]
        cfg = design.Settings(mode="both")
        t = assess(w, "version", cfg, 3)
        self.assertEqual(t["tests"][0]["status"], "tested")
        w.measured["version"] = w.measured["WT"].copy()
        self.assertEqual(assess(w, "version", cfg, 3)["status"], "identical_versions")
        w.measured["version"] = w.predictions["version"].copy()
        self.assertEqual(assess(w, "version", cfg, 3)["status"], "matches_predictions")
        w.measured["version"] = w.measured["version"][:0]
        self.assertEqual(assess(w, "version", cfg, 3)["status"], "missing_version")
        w.predictions["version"][0, 0] = -1
        self.assertEqual(assess(w, "version", cfg, 3)["status"], "incomplete_pilot")
        self.assertIn(
            "requires",
            invoke("run", "--demo", "--out", self.loc, "--confirm", bad=True),
        )
        self.assertFalse(self.loc.exists())

    def test_pilot_resume_and_missing(self):
        self.save(sample(rows=64))
        pilot = self.root / "p"
        invoke(
            "pilot",
            "--input",
            self.src,
            "--out",
            pilot,
            "--budget",
            "0",
            "--audit",
            "1",
        )
        self.assertIn("PREDICTION PILOT", invoke("show", pilot))
        self.assertIn("pilot only", invoke("show", pilot, "region-version", bad=True))
        self.assertFalse((pilot / "report.html").exists())
        doc = sample()
        doc["windows"][0]["samples"]["version"]["model"] = doc["windows"][0]["samples"][
            "version"
        ]["model"][:64]
        self.save(doc)
        result = self.root / "partial"
        invoke(
            "run", "--input", self.src, "--out", result, "--resume", pilot, "--no-html"
        )
        report = store.read_report(result)
        self.assertFalse((result / "report.html").exists())
        self.assertEqual((report["audit"]["missing"], report["audit"]["high"]), (1, 1))
        r = report["records"][0]
        self.assertEqual(r["pairs"]["n_ref"], 0)
        self.assertEqual(r["pairs"]["status"], "few_draws")
        self.assertEqual(r["map"]["status"], "few_draws")
        self.assertEqual(r["context"], [])
        self.assertIsNone(r["pairs"]["large"])
        doc = sample()
        v = doc["windows"][0]["samples"]["version"]
        v["model"][1] = "0" * 64
        self.save(doc)
        self.assertIn(
            "Pilot changed",
            invoke(
                "run",
                "--input",
                self.src,
                "--out",
                self.loc,
                "--resume",
                pilot,
                bad=True,
            ),
        )
        self.assertFalse(self.loc.exists())
        v["model"][1] = "1" * 64
        v["model"][-1] = "0" * 64
        self.save(doc)
        self.assertIn(
            "Pilot changed",
            invoke(
                "run",
                "--input",
                self.src,
                "--out",
                self.loc,
                "--resume",
                pilot,
                "--guard",
                "0",
                bad=True,
            ),
        )
        invoke(
            "run",
            "--input",
            self.src,
            "--out",
            self.loc,
            "--resume",
            pilot,
            "--source",
            "both",
            "--confirm",
        )
        self.assertTrue(store.read_report(self.loc)["checked_against_plan"])

    def test_bad_inputs(self):
        for name in ("../x", "=unsafe", "a/b", "💌", "<script>", "a b", "b" * 180):
            doc = sample()
            doc["windows"][0]["name"] = name
            with self.assertRaises(ValueError):
                blocks(doc)
        self.src.write_text('{"windows":[],"windows":[]}')
        self.assertIn(
            "Duplicate JSON",
            invoke("run", "--input", self.src, "--out", self.loc, bad=True),
        )
        for val in ("-2", "2000"):
            self.assertIn(
                "Guard",
                invoke("run", "--demo", "--guard", val, "--out", self.loc, bad=True),
            )
        self.assertIn(
            "audit",
            invoke("pilot", "--demo", "--audit", "nan", "--out", self.loc, bad=True),
        )
        self.assertIn(
            "No measured",
            invoke(
                "run",
                "--input",
                self.save(data.demo()),
                "--source",
                "measured",
                "--out",
                self.loc,
                bad=True,
            ),
        )
        self.assertFalse(self.loc.exists())
        w = blocks()
        for row in (
            "region\tdup\t3\t2",
            "region\tbad\t0\t260",
            "bad\tX\t6\t10",
            "region\tZ\t1\t4\nregion\tz\t2\t3",
        ):
            self.src.write_text("window\tlabel\tstart\tstop\n" + row + "\n")
            with self.assertRaises(ValueError):
                data.read_targets(self.src, w)
        self.assertNotIn(
            "</script><script>alert", web.render('"</script><script>alert"')
        )

    def test_transaction_integrity(self):
        with self.assertRaisesRegex(ValueError, "cancel"):
            with store.transaction(self.loc) as folder:
                (folder / "started").touch()
                raise ValueError("cancel")
        self.assertFalse(self.loc.exists())
        invoke("example", "--out", self.src)
        self.assertIn("exists", invoke("example", "--out", self.src, bad=True))
        invoke("run", "--input", self.src, "--out", self.loc)
        self.assertIn("protected", invoke("run", "--demo", "--out", self.loc, bad=True))
        duplicate = self.root / "copy"
        invoke("run", "--input", self.src, "--out", duplicate)
        self.assertEqual(store.verify(self.loc), store.verify(duplicate))
        (self.loc / "new").symlink_to(self.src)
        with self.assertRaisesRegex(ValueError, "symlinks"):
            store.verify(self.loc)
        (duplicate / "scores.csv").write_bytes(b"tamper")
        with self.assertRaisesRegex(ValueError, "scores"):
            store.verify(duplicate)
        self.assertIn("changed", invoke("show", duplicate, bad=True))


if __name__ == "__main__":
    unittest.main()
