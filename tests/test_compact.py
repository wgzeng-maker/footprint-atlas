"""End-to-end checks of full scans, compressed displays, missing calls and funding."""

from collections import Counter
import csv
import gzip
from itertools import product
import json
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET

import numpy as np

from footprint_atlas import compact as view, compact_report, compact_scan as scan, store
from compact.terminal import read
from tests.test_budget import fixture
from tests.test_letters import panel, block, run, h5py, native_panel


def mixed():
    doc = panel()
    samples = doc["windows"][0]["samples"]
    samples["a"]["model"] = ["???"] * 12
    # A sequence change removes the first site. This version must be skipped by default.
    samples["c"] = dict(dna="GT" + samples["WT"]["dna"][2:], model=["01"] * 12)
    return doc


def screen(doc=None, **kw):
    return scan.screen([block(doc)], skip=0, size=6, **kw)


class Scan(unittest.TestCase):
    def test_direction_logic(self):
        # For every possible original and edited count at n=4, including missing
        # rows, enumerate every way the unknown rows could affect agreement.
        n = 4
        tables = [(a, n - a - m, 0, 0) for a in range(n + 1) for m in range(n + 1 - a)]
        x, y = map(np.array, zip(*product(tables, repeat=2)))
        lo, hi = scan.bounds(x, y, n)
        for low, high, a, b in zip(lo, hi, x, y, strict=True):
            values = {
                j - i
                for i in range(a[0], n - a[1] + 1)
                for j in range(b[0], n - b[1] + 1)
            }
            self.assertEqual((low, high), (min(values), max(values)))
        # Compare every pair of intervals from the two batches at a boundary.
        z = np.array(list(product(range(len(x)), repeat=2)))
        batches = [(x[t], y[t]) for t in z.T]
        for points in (25, 26, 100):
            flags, num = scan.flags(batches, n, points)
            lower, upper = lo[z], hi[z]
            up = lower.min(1) * 100 >= points * n
            down = -upper.max(1) * 100 >= points * n
            possible = (upper.min(1) * 100 >= points * n) | (
                -lower.max(1) * 100 >= points * n
            )
            self.assertEqual(list(flags), list(up.astype(int) - down))
            self.assertEqual(num, int((possible & ~up & ~down).sum()))

    def test_exhaustive_visible(self):
        doc = screen()
        w = doc["windows"][0]
        self.assertEqual(w["selected"], [[1, 5], [1, 9], [5, 9]])
        self.assertEqual(w["required"], w["selected"])
        self.assertEqual(w["targets"], 4)
        self.assertEqual(w["measured"], 3)
        self.assertEqual(view.totals(w)["links"], 5)
        counts = list(compact_report.ledgers(doc))
        self.assertEqual(len(counts), 5)
        for r in counts:
            self.assertIn(r["original_both"], [2, 3])
            self.assertEqual(r["check_size"], 6)
        g = ET.fromstring(compact_report.graph(doc))
        self.assertEqual(len(g.findall(".//{*}node")), 5)
        self.assertEqual(len(g.findall(".//{*}edge")), 5)
        self.assertEqual(Counter(z["status"] for z in counts), {"required": 5})
        self.assertEqual(
            view.classify(view.read(w, w["edits"][0], [1, 5])[0], 10), "below"
        )

    def test_unknown_and_grid(self):
        doc = screen(mixed())
        w = doc["windows"][0]
        by = {r["version"]: r for r in w["edits"]}
        self.assertEqual(by["c"]["status"], "changed")
        self.assertEqual(by["a"]["status"], "unknown")
        self.assertEqual(by["a"]["uncertain"], 3)
        self.assertEqual(by["a"]["ambiguous"], w["selected"])
        self.assertEqual(
            view.classify(view.read(w, by["a"], [1, 9])[0], 10), "unresolved"
        )
        self.assertEqual(view.read(w, by["a"], [1, 9])[0][0][1][-1], 6)
        self.assertEqual(by["c"]["excluded"], [[1, "absent", "10"], [5, "guard", "11"]])
        with self.assertRaises(ValueError):
            view.read(w, by["c"], (5, 9))
        doc = screen(mixed(), shared=True, guard=-1)
        r = next(r for r in doc["windows"][0]["edits"] if r["version"] == "c")
        self.assertEqual((r["sites"], r["pairs"]), ([5, 9], 1))
        self.assertEqual(r["excluded"], [[1, "absent", "10"]])
        self.assertEqual(r["status"], "flag")
        self.assertTrue(
            screen(mixed(), shared=True)["windows"][0]["edits"][0]["status"]
            == "few_sites"
        )

    def test_flag_and_unresolved(self):
        z = panel()
        s = z["windows"][0]["samples"]
        s["a"]["model"] = ["01?"] * 12
        s["b"]["model"] = ["000"] * 12
        s["b"]["model"][0] = "0??"
        # Missing a call in one check is allowed when all completions pass.
        doc = screen(z)
        r = doc["windows"][0]["edits"][1]
        self.assertEqual(r["status"], "flag")
        d = next(
            r
            for r in compact_report.ledgers(doc)
            if r["edit"] == "tiny-b" and r["left"] == 1
        )
        self.assertEqual(d["first_product_pp"], "")
        self.assertTrue(d["second_product_pp"])
        self.assertNotEqual(d["need"], "none")
        self.assertEqual(sum(int(r["uncertain"]) for r in compact_report.edits(doc)), 2)

    def test_unscored_and_empty(self):
        doc = panel()
        s = doc["windows"][0]["samples"]
        for tag, r in s.items():
            r.pop("observed")
            r["model"] = ["000"] * 12
        s["two"] = {"dna": s["a"]["dna"][:-2] + "AA", "model": ["111"] * 12}
        z = screen(doc)
        w = z["windows"][0]
        self.assertIsNone(w["observed"])
        self.assertEqual((w["skipped"], w["targets"]), (1, 0))
        self.assertEqual({r["status"] for r in w["edits"]}, {"below"})
        with TemporaryDirectory() as d:
            p = Path(d) / "test"
            compact_report.save(p, z)
            with gzip.open(p / "links.csv.gz", "rt") as f:
                self.assertEqual(list(csv.DictReader(f)), [])
            self.assertEqual(view.load(p), z)
            self.assertIn("No joint display", run("show", p, "--window", "tiny"))
        for opts in ({"guard": 18}, {"size": 8}, {"skip": 1, "size": 6}):
            w = scan.screen([block(doc)], **opts)["windows"][0]
            self.assertEqual(sum(len(r.get("blocks", [])) for r in w["edits"]), 0)
        del s["a"], s["b"]
        with self.assertRaisesRegex(ValueError, "No single"):
            screen(doc)

    def test_reject_duplicate_and_invalid(self):
        doc = panel()
        s = doc["windows"][0]["samples"]
        s["dup"] = s["b"]
        with self.assertRaisesRegex(ValueError, "Duplicated"):
            screen(doc)
        for opts in (
            {"guard": -2},
            {"points": 0},
            {"points": 101},
            {"skip": -1},
            {"size": 0},
        ):
            with self.assertRaises(ValueError):
                scan.screen([block()], **opts)

    def test_random_ledgers(self):
        # Fixed, small software fixtures exercise both packing modes and all pair offsets.
        rng = np.random.default_rng(15)
        for masked in (False, True):
            for n in (8, 290):
                w = block()
                nsites = 9
                for t in w.positions:
                    w.positions[t] = np.arange(nsites)
                    w.predictions[t] = rng.integers(-int(masked), 2, (2 * n, nsites))
                    w.measured[t] = rng.integers(-1, 2, (11, nsites))
                doc = scan.screen([w], skip=0, size=n, points=1)
                v = doc["windows"][0]
                for r in v["edits"]:
                    self.assertEqual(r["pairs"], comb(nsites, 2))
                    for i in range(nsites):
                        for j in range(i + 1, nsites):
                            stages, reference = view.read(v, r, (i, j))
                            original = view.reference(v, (i, j))
                            measured = w.measured["WT"]
                            spans = sum(
                                (row[: i + 1] >= 0).any() and (row[j:] >= 0).any()
                                for row in measured
                            )
                            self.assertEqual(original["original_span"], spans)
                            self.assertEqual(
                                original["original_agree"], reference[0] + reference[3]
                            )
                            self.assertNotIn("prefix_size", original)
                            for h, x in [(reference, w.measured["WT"])] + [
                                (h, w.predictions[t][k * n : (k + 1) * n])
                                for k, q in enumerate(stages)
                                for h, t in zip(q, ("WT", r["version"]))
                            ]:
                                expected = Counter(map(tuple, x[:, [i, j]]))
                                ordered = (
                                    (0, 0),
                                    (0, 1),
                                    (1, 0),
                                    (1, 1),
                                    (0, -1),
                                    (1, -1),
                                    (-1, 0),
                                    (-1, 1),
                                    (-1, -1),
                                )
                                self.assertEqual(h, tuple(expected[k] for k in ordered))
                            label = view.classify(stages, 1)
                            self.assertEqual(
                                [i, j, 1] in r["links"], label == "increase"
                            )
                            self.assertEqual(
                                [i, j, -1] in r["links"], label == "decrease"
                            )


class Commands(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.src = self.root / "private.json"

    def test_query_save_reload(self):
        self.src.write_text(json.dumps(mixed()))
        args = ["compact", "--input", self.src, "--batch-size", 6, "--skip", 0]
        out = self.root / "links"
        run(*args, "--out", out)
        self.assertEqual(view.load(out), read(out / "network.html"))
        raw = (out / "network.html").read_text()
        self.assertNotIn("private.json", raw)
        self.assertNotIn("GCTTGCT", raw)
        self.assertNotIn("@@COUNT_READER", raw)
        self.assertIn("? unresolved", run("show", out, "--window", "tiny"))
        self.assertIn("unresolved", run("show", out, "tiny-a", "--pair", 1, 9))
        self.assertIn(
            "Independent estimate", run("show", out, "tiny-b", "--pair", 1, 5)
        )
        self.assertIn("Different measurement", run("show", out, "tiny-c"))
        for opts in (
            ("--pair", 1, 4),
            ("--out", out),
            ("--map", self.src),
            ("--edit", "tiny-a", "--pair", 9, 1),
        ):
            run(*args, *opts, error=True)
        for opts in (
            ("tiny-c", "--pair", 5, 9),
            ("tiny-a", "--pair", 1, 2),
            ("--window", "Z"),
            ("--site", 1),
            ("--pair", 1, 5),
            ("--source", "measured"),
            ("unknown",),
        ):
            run("show", out, *opts, error=True)
        (out / "edits.csv").write_text("modified")
        run("show", out, error=True)

    def test_budget_isolation(self):
        seed = fixture(16)
        self.src.write_text(json.dumps(seed))
        plan, follow, replay = [self.root / f for f in ("plan", "resume", "replay")]
        args = ("budget", "--input", self.src)
        run(*args, "--percent", 80, "--out", plan)
        self.assertFalse((plan / "compact").exists())
        full = fixture()
        self.src.write_text(json.dumps(full))
        run(*args, "--percent", 80, "--out", replay, "--replay")
        expected = view.load(replay / "compact")
        w = expected["windows"][0]
        self.assertEqual(view.totals(w)["scanned"], 1)
        deferred = next(r for r in w["edits"] if r["status"] == "deferred")
        self.assertFalse(deferred.get("blocks"))
        self.assertNotIn("prefix", w)
        # Keep only the pilot rows of the deferred DNA.
        version = deferred["version"]
        full["windows"][0]["samples"][version] = seed["windows"][0]["samples"][version]
        self.src.write_text(json.dumps(full))
        run(*args, "--resume", plan, "--out", follow)
        self.assertEqual(expected, view.load(follow / "compact"))
        store.verify(follow)
        self.assertIn("funded", run("show", follow / "compact"))
        for where in (follow, replay):
            self.assertEqual(
                (follow / "compact" / "manifest.json").read_bytes(),
                (where / "compact" / "manifest.json").read_bytes(),
            )
        (follow / "compact" / "network.graphml").write_text("bad")
        run("show", follow, error=True)

    @unittest.skipIf(h5py is None, "Requires h5py")
    def test_native_reference(self):
        src = self.root / "private.h5"
        mapping = self.root / "samples.tsv"
        native_panel(src, mapping)
        args = (
            "compact",
            "--input",
            src,
            "--map",
            mapping,
            "--skip",
            0,
            "--batch-size",
            6,
        )
        out = self.root / "from_model"
        run(*args, "--out", out)
        z = view.load(out)
        self.assertNotIn("private", store.encode(z))
        w = z["windows"][0]
        self.assertEqual(w["sites"], [5, 9, 13])
        self.assertIsNone(w["observed"])
        with h5py.File(src, "r+") as f:
            wt = f["regions/00000000"]
            wt.create_dataset("observed/positions", data=np.array([1, 5], np.int32))
            wt.create_dataset(
                "observed/smf", data=np.array([[1, 1], [0, -1], [1, 0]], np.int8)
            )
        out = self.root / "with_reference"
        run(*args, "--out", out)
        w = view.load(out)["windows"][0]
        self.assertEqual(w["measured"], 3)
        self.assertEqual(view.reference(w, [9, 13])["original_span"], 0)
        self.assertIn("no rows", run("show", out, "tiny-b", "--pair", 9, 13))
        self.assertEqual(sum(view.read(w, w["edits"][0], [5, 9])[1][:4]), 2)
        self.assertEqual(sum(view.read(w, w["edits"][0], [9, 13])[1][:4]), 0)
        self.assertNotIn("private", store.encode(w))
        self.assertEqual(z["windows"][0]["edits"], w["edits"])

    def test_whole_base_funding(self):
        self.src.write_text(json.dumps(fixture()))
        run(
            "budget",
            "--input",
            self.src,
            "--unit",
            "base",
            "--percent",
            100,
            "--replay",
            "--out",
            self.root / "base",
        )
        z = view.load(self.root / "base" / "compact")
        self.assertTrue(z["grouped"])
        self.assertEqual(z["windows"][0]["edits"][0]["tags"], ["WT", "a", "b"])


if __name__ == "__main__":
    unittest.main()
