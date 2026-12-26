"""Independent checks of native v2 coordinates for all three upstream assays."""

import unittest
import tempfile
from pathlib import Path
import itertools
import numpy as np

try:
    import h5py
except ImportError:
    h5py = None

from footprint_atlas import data, design, workflow, store


@unittest.skipIf(h5py is None, "Optional native HDF5 input requires h5py")
class H5(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.path = self.root / "samples.h5"
        self.mapping = self.root / "map.tsv"
        self.mapping.write_text(
            "window\tversion\tregion_id\nX\tWT\treference-private\nX\tvariant\tcomparison-private\n"
        )

    def sample(self, seq, other, positions, assay="cg_gc_accessibility", obs=None):
        ids = ["comparison-private", "reference-private"]
        with h5py.File(self.path, "w") as f:
            f.attrs.update(
                dict(
                    schema="smfnet.samples",
                    schema_version=2,
                    assay_type=assay,
                    num_regions=2,
                )
            )
            f.create_dataset(
                "region_ids", data=np.asarray(ids, dtype=h5py.string_dtype("utf-8"))
            )
            for i, dna in enumerate((other, seq)):
                g = f.create_group(f"regions/{i:08d}")
                g.attrs.update(
                    dict(
                        window_start=102,
                        model_input_length=2 * len(dna) + 20,
                        model_output_offset=10,
                        region_id=ids[i],
                    )
                )
                g.create_dataset(
                    "dna", data=np.array(["ACGT".index(k) for k in dna], dtype="i1")
                )
                for record, p, n in (
                    ("predicted", positions, 192),
                    ("observed", positions if obs is None else obs, 14),
                ):
                    g.create_dataset(
                        record + "/positions", data=np.array(p, dtype=np.int32)
                    )
                    calls = np.full((n, len(p)), i, dtype=np.int8)
                    if n == 14:
                        calls[0, :] = -1
                    g.create_dataset(record + "/smf", data=calls)

    def readfile(self, mode="both"):
        return data.checked(data.files("native", self.path, self.mapping, mode), mode)[
            0
        ]

    def test_rules_keep_non_targets_and_missing_calls_separate(self):
        from footprint_atlas import cli, label_screen, order_cli

        self.sample("CAGCAAGCTC", "CTGCAAGCTC", [0, 3, 7, 9], obs=[3])
        args = cli.parser().parse_args(
            [
                "order",
                "--input",
                str(self.path),
                "--map",
                str(self.mapping),
                "--edit",
                "X-variant",
                "--guard",
                "0",
                "--rule",
                "13,17",
            ]
        )
        doc = order_cli.compare(args)
        self.assertEqual(doc["sites"], [13, 17])
        self.assertEqual(doc["rules"][0]["first"]["unknown"], 14)
        self.assertEqual(doc["rules"][0]["second"]["unknown"], 1)
        labels = label_screen.scan([self.readfile()], "input", guard=0)
        self.assertEqual(labels["edits"][0]["positions"], 2)
        self.assertEqual(
            [r["why"] for r in labels["inventory"][0]["positions"]],
            ["uncertain", "retained", "retained", "uncertain"],
        )

    def test_sparse_cytosines(self):
        self.sample("CAGCAAGCTC", "CTGCAAGCTC", [0, 3, 6 + 1, 9], obs=[3])
        w = self.readfile()
        self.assertEqual(w.positions["WT"].tolist(), [10, 13, 17, 19])
        self.assertEqual(w.uncertain, (10, 19))
        self.assertEqual(w.edits["variant"], (11,))
        self.assertEqual(w.measured["WT"][1].tolist(), [-1, 1, -1, -1])
        self.assertEqual(w.predictions["variant"][0].tolist(), [0, 0, 0, 0])
        cfg = design.Settings(guard=-1, mode="both")
        self.assertEqual(design.grid(w, "variant", cfg).retained.tolist(), [13, 17])
        out = self.root / "analysis"
        workflow.run([w], cfg, out, confirm=True)
        self.assertNotIn("-private", (out / "report.html").read_text())
        self.assertEqual(
            store.read_report(out)["records"][1]["pairs"]["status"], "few_joint_reads"
        )

    def test_resolution_reads_measurements_only(self):
        from footprint_atlas import cli
        import json
        import io
        from contextlib import redirect_stdout, redirect_stderr

        self.sample("CAGCAAGCTC", "CTGCAAGCTC", [0, 3, 7, 9], obs=[3])
        common = [
            "resolution",
            "--input",
            str(self.path),
            "--map",
            str(self.mapping),
            "--edit",
            "X-variant",
            "--json",
        ]
        stream = io.StringIO()
        with redirect_stdout(stream):
            cli.main([*common, "--guard", "0", "--sites", "13"])
        r = json.loads(stream.getvalue())
        self.assertEqual(r["available"], [[14, 14]])
        self.assertEqual(r["sizes"], [[13, 13]])
        self.assertEqual(r["observed_excess"], -6.5)
        self.assertEqual(r["source"], "measured")
        self.assertNotIn("-private", stream.getvalue())
        for flags, reason in [
            (["--sites", "13"], "edit guard"),
            (["--guard", "0", "--sites", "10"], "uncertain"),
            (["--guard", "0", "--sites", "15"], "measurable"),
        ]:
            stream = io.StringIO()
            with redirect_stderr(stream), self.assertRaises(SystemExit):
                cli.main([*common, *flags])
            self.assertIn(reason, stream.getvalue())

    def test_within_replays_native_wt_without_edit_observations(self):
        from contextlib import redirect_stdout
        import io
        from footprint_atlas import cli, within_scan

        self.sample("CAGCAAGCTC", "CTGCAAGCTC", [0, 3, 7, 9])
        demo = within_scan.example()
        with h5py.File(self.path, "a") as f:
            for idx, tag in enumerate(("G47T", "WT")):
                rec = f[f"regions/{idx:08d}"]
                rec["predicted/smf"][:] = demo.predictions[tag]
                if idx == 0:
                    del rec["observed"]
        out = self.root / "new"
        txt = io.StringIO()
        with redirect_stdout(txt):
            cli.main(
                [
                    "within",
                    "--input",
                    str(self.path),
                    "--map",
                    str(self.mapping),
                    "--guard",
                    "0",
                    "--out",
                    str(out),
                ]
            )
        self.assertIn("2 retained positions", txt.getvalue())
        self.assertIn("of 14 have both calls", txt.getvalue())
        self.assertNotIn("private", (out / "report.html").read_text())
        self.assertIn("13|17", (out / "windows.csv").read_text())

    def test_triple_screen_keeps_native_original_only(self):
        from contextlib import redirect_stdout
        import io
        from footprint_atlas import cli, triple_scan

        dna = "AGCAAGCAAGCAAA"
        self.sample(dna, dna[:-1] + "T", [2, 6, 10])
        demo = triple_scan.demo()
        with h5py.File(self.path, "a") as f:
            for idx, tag in enumerate(("A40T", "WT")):
                rec = f[f"regions/{idx:08d}"]
                rec["predicted/smf"][:] = demo.predictions[tag]
                if idx == 0:
                    del rec["observed"]
        out = self.root / "saved"
        txt = io.StringIO()
        with redirect_stdout(txt):
            cli.main(
                [
                    "triples",
                    "--input",
                    str(self.path),
                    "--map",
                    str(self.mapping),
                    "--guard",
                    "0",
                    "--separation",
                    "4",
                    "--out",
                    str(out),
                ]
            )
        self.assertIn("Group by 12 and 20", txt.getvalue())
        self.assertIn("13 / 14", txt.getvalue())
        self.assertNotIn("private", (out / "report.html").read_text())
        self.assertIn("groups.csv", store.verify(out)["files"])

    def test_gch_both_strands(self):
        dna = "".join(map("".join, itertools.product("ACGT", repeat=4))) + "A"
        positions = [
            i
            for i in range(2, len(dna) - 1)
            if dna[i - 2] in "AGT"
            and dna[i - 1 : i + 1] == "GC"
            and dna[i + 1] in "ACT"
        ]
        self.sample(dna, dna[:-1] + "T", positions, "gch_accessibility")
        w = self.readfile()
        self.assertEqual(w.positions["WT"].tolist(), [i + 10 for i in positions])
        self.sample("ACGCAGCTA", "ACGCAGCTT", [3], "gch_accessibility")
        with self.assertRaisesRegex(ValueError, "disagree"):
            self.readfile()

    def test_at(self):
        self.sample("GATCGA", "GTTCGA", [1, 2, 5], "fiberseq_m6a")
        w = self.readfile("measured")
        self.assertFalse(w.predictions)
        self.assertEqual(w.positions["variant"].tolist(), [11, 12, 15])
        self.assertFalse(w.uncertain)
        with h5py.File(self.path, "a") as f:
            del f["regions/00000000/predicted"]
        self.readfile("measured")
        with self.assertRaisesRegex(ValueError, "predicted"):
            self.readfile("predicted")

    def test_missing_alternative_observations_cannot_be_wt_evidence(self):
        self.sample("GATCGA", "GTTCGA", [1, 2, 5], "fiberseq_m6a")
        with h5py.File(self.path, "a") as f:
            del f["regions/00000000/observed"]
        w = self.readfile()
        self.assertEqual(w.measured["variant"].shape, (0, 3))
        out = self.root / "partial"
        result = workflow.run(
            [w], design.Settings(guard=-1, mode="both"), out, confirm=True
        )
        measured = result["records"][1]
        self.assertEqual(measured["input_rows"], [14, 0])
        self.assertEqual(measured["confirmation"]["status"], "missing_version")
        self.assertEqual(measured["pairs"]["status"], "no_rows")
        self.assertIsNone(measured["pairs"]["large"])
        self.assertEqual(measured["sites"][0]["wt"], [13, 13, 14])
        self.assertEqual(measured["sites"][0]["alt"], [0, 0, 0])

    def test_previously_equal_grid_cannot_hide_changed_chemistry(self):
        self.sample("AGCTAAGCTA", "AGCTATGCTA", [2, 7])
        w = self.readfile("predicted")
        cfg = design.Settings(guard=-1)
        original = self.root / "pilot"
        workflow.run([w], cfg, original, pilot_only=True)
        with h5py.File(self.path, "a") as f:
            f.attrs["assay_type"] = "gch_accessibility"
        new = self.readfile("predicted")
        self.assertEqual(w.positions["WT"].tolist(), new.positions["WT"].tolist())
        with self.assertRaisesRegex(ValueError, "Pilot changed"):
            workflow.run([new], cfg, self.root / "changed", resume=original)

    def test_wrong_index_or_bad_coordinates(self):
        for pos in ([0, 1], [3, 3], [6], [3, 1], [-1, 1]):
            self.sample("GCGCAT", "GCGCTT", pos)
            with self.assertRaises(ValueError):
                self.readfile()
        self.sample("GCGCAT", "GCGCTT", [1, 3])
        with h5py.File(self.path, "a") as f:
            f["regions/00000000"].attrs["window_start"] = 99
        with self.assertRaisesRegex(ValueError, "origins"):
            self.readfile()
        with h5py.File(self.path, "a") as f:
            f.attrs["num_regions"] = 3
        with self.assertRaisesRegex(ValueError, "region count"):
            self.readfile()
        with h5py.File(self.path, "a") as f:
            f.attrs["num_regions"] = 2
            f["regions/00000000/predicted/smf"][4, 1] = 2
        with self.assertRaisesRegex(ValueError, "SMF values"):
            self.readfile()

    def test_crosswalk(self):
        self.sample("GCGCAT", "GCGCTT", [1, 3])
        self.mapping.write_text(
            "window\tversion\tregion_id\nX\tWT\treference-private\nX\tY\treference-private\n"
        )
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            self.readfile()
        self.mapping.write_text(
            "window\tversion\tregion_id\nX\tWT\treference-private\n"
        )
        with self.assertRaisesRegex(ValueError, "match every"):
            self.readfile()
        with self.assertRaisesRegex(ValueError, "--map"):
            list(data.files("native", self.path))


if __name__ == "__main__":
    unittest.main()
