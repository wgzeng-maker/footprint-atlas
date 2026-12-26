"""End-to-end controls for the two-substitution command and supplied data."""

from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from xml.etree import ElementTree as ET
import gzip
import io
import json
import tempfile
import unittest
import numpy as np
from footprint_atlas import cli, combination_scan as sc, combination_report as rep

try:
    import h5py
except ImportError:
    h5py = None


class Report(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.out = self.root / "out"

    def run_cli(self, *args, fail=False):
        stream = io.StringIO()
        with redirect_stdout(stream), redirect_stderr(stream):
            if fail:
                with self.assertRaises(SystemExit) as info:
                    cli.main(list(map(str, args)))
                self.assertEqual(info.exception.code, 2)
            else:
                cli.main(list(map(str, args)))
        return stream.getvalue()

    def read(self):
        with gzip.open(self.out / "combinations.json.gz") as stream:
            return json.load(stream)

    def test_demo(self):
        text = self.run_cli("combine", "--demo", "--out", self.out)
        self.assertIn("all equal", text)
        self.assertIn("-50.0%", text)
        d = self.read()
        self.assertEqual(d["tests"], 5)
        self.assertEqual((self.out / "index.html").read_text(), rep.html(d))
        self.run_cli("verify", self.out)
        self.assertIn(
            "16 unresolved",
            self.run_cli("show", self.out, "demo-A45T+C55A", "--family", "triangle"),
        )
        self.run_cli("combine", "--demo", "--out", self.out, fail=True)
        self.run_cli("show", self.out, "demo-A45T+C55A", "--window", "demo", fail=True)
        self.run_cli("show", self.out, "--site", "12", fail=True)
        (self.out / "index.html").write_text("changed")
        self.run_cli("show", self.out, fail=True)

    def test_archive(self):
        text = self.run_cli(
            "combine", "--archive", "--combo", "W04-C1211G+G1216A", "--out", self.out
        )
        for s in ["-64.8%", "68 inside", "21/105", "54/54", "48,725 tests", "0/128"]:
            self.assertIn(s, text)
        d = self.read()
        self.assertEqual(d["windows"][0]["motifs"]["C1211G"]["start"], 1202)
        self.assertEqual(
            d["windows"][0]["combinations"][0]["check"]["pair_count"], 2926
        )
        self.assertIn(
            "Combinations 1", self.run_cli("show", self.out, "--window", "W04")
        )
        ns = "{http://graphml.graphdrawing.org/xmlns}"
        graph = ET.parse(self.out / "graphs/W04.graphml").getroot().find(ns + "graph")
        self.assertEqual(len(graph.findall(ns + "edge")), 1)
        labels = {
            a.get("key"): a.text for a in graph.find(ns + "edge").findall(ns + "data")
        }
        self.assertEqual(labels["pair_status"], "passed")
        self.assertEqual(labels["pair_unknown"], "28")
        self.assertEqual(labels["pair_event"], "both accessible")
        self.assertEqual(labels["ctcf"], "true")
        self.assertIn(
            "W22-C937G+G942C",
            self.run_cli("combine", "--archive", "--combo", "W22-G942C+C937G"),
        )

    def test_bad(self):
        for inputs in [
            ("--guard", "-1"),
            ("--combo", "missing"),
            ("--short", "5", "6"),
            ("--long", "10", "0"),
            ("--fraction", "1.5"),
            ("--fraction", "0/1"),
            ("--fraction", "1/0"),
            ("--fraction", "bad"),
            ("--map", "no.tsv"),
        ]:
            self.run_cli("combine", "--demo", *inputs, fail=True)

    def test_tuned(self):
        self.run_cli(
            "combine",
            "--demo",
            "--short",
            "11",
            "3",
            "--fraction",
            "3/4",
            "--out",
            self.out,
        )
        d = self.read()
        short = d["windows"][0]["combinations"][0]["rules"][2]
        self.assertEqual(short["span"], [10, 20, 3])
        self.assertEqual(d["short"]["fraction"], [3, 4])

    def test_sparse(self):
        self.run_cli("combine", "--demo", "--guard", "100", "--out", self.out)
        d = self.read()
        self.assertTrue(
            all(not g["event"] for g in d["windows"][0]["combinations"][0]["rules"])
        )
        self.assertIn("unresolved", self.run_cli("show", self.out, "demo-A45T+C55A"))

    def samples(self):
        wt = "GCAA" * 3 + "A" * 40

        def version(s, t, bits):
            return dict(dna=wt[:36] + s + wt[37:40] + t + wt[41:], model=[bits] * 192)

        return {
            "WT": version("A", "A", "000"),
            "alpha": version("T", "A", "110"),
            "beta": version("A", "T", "101"),
            "both": version("T", "T", "111"),
        }

    def test_external(self):
        path = self.root / "X.json"
        path.write_text(
            json.dumps(dict(windows=[dict(name="supplied", samples=self.samples())]))
        )
        self.run_cli("combine", "--input", path, "--out", self.out)
        d = self.read()
        c = d["windows"][0]["combinations"][0]
        self.assertEqual(c["double"], "both")
        self.assertNotIn("GCAAGCAA", json.dumps(d))
        self.assertNotIn("motif", c)
        self.assertIn(
            "No original measurements", self.run_cli("show", self.out, c["key"])
        )

    @unittest.skipIf(h5py is None, "HDF5 extra")
    def test_native(self):
        src = self.root / "versions.h5"
        mapping = self.root / "labels.tsv"
        meta = self.samples()
        ids = ["internal_" + str(i) for i in range(4)]
        mapping.write_text(
            "window\tversion\tregion_id\n"
            + "".join(f"block\t{t}\t{v}\n" for t, v in zip(meta, ids))
        )
        with h5py.File(src, "w") as f:
            f.attrs.update(
                dict(
                    schema="smfnet.samples",
                    schema_version=2,
                    assay_type="cg_gc_accessibility",
                    num_regions=4,
                )
            )
            f.create_dataset(
                "region_ids", data=np.asarray(ids, dtype=h5py.string_dtype("utf-8"))
            )
            for j, (name, obj) in enumerate(meta.items()):
                g = f.create_group(f"regions/{j:08d}")
                g.attrs.update(
                    dict(
                        window_start=1200,
                        model_input_length=80,
                        model_output_offset=12,
                        region_id=ids[j],
                    )
                )
                g.create_dataset("dna", data=["ACGT".index(b) for b in obj["dna"]])
                g.create_dataset("predicted/positions", data=[1, 5, 9])
                g.create_dataset(
                    "predicted/smf",
                    data=np.asarray([list(map(int, r)) for r in obj["model"]]),
                )
                if name == "WT":
                    g.create_dataset("observed/positions", data=[1, 5, 9])
                    g.create_dataset(
                        "observed/smf", data=np.array([[0, 0, 0], [0, -1, 1]])
                    )
        self.run_cli("combine", "--input", src, "--map", mapping, "--out", self.out)
        d = self.read()
        c = d["windows"][0]["combinations"][0]
        self.assertEqual(c["double"], "both")
        self.assertEqual(c["changes"], [48, 52])
        self.assertEqual(c["rules"][1]["coverage"]["n"], 2)
        self.assertNotIn("internal_", json.dumps(d))
        self.assertNotIn(str(src), json.dumps(d))

    def test_duplicate_key(self):
        w = sc.demo()
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            sc.screen([w, w], "input")
