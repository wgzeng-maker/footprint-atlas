"""Prove missingness limits on small ledgers and replay the letter screen end to end."""

from contextlib import redirect_stdout, redirect_stderr
from fractions import Fraction as F
from itertools import product, combinations, permutations, combinations_with_replacement
import io
import csv
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET
import numpy as np

from footprint_atlas import (
    cli,
    data,
    letter_report as report,
    letter_scan as scan,
    letters as v,
    rank_grid,
    pairs,
    store,
)
from letters.terminal import read
from letters.audit import normalized

try:
    import h5py
except ImportError:
    h5py = None


def run(*args, error=False):
    f = io.StringIO()
    with redirect_stdout(f), redirect_stderr(f):
        try:
            cli.main(list(map(str, args)))
        except SystemExit as e:
            if not error or e.code != 2:
                raise
        else:
            if error:
                raise AssertionError(f.getvalue())
    return f.getvalue()


def panel():
    # Positions 1,5,9. Only base 15 varies, with no change to the grid.
    samples = {}
    for t, base, calls in [
        ("WT", "T", ["100", "010"]),
        ("a", "A", ["010", "101"]),
        ("b", "C", ["110", "001"]),
    ]:
        seq = "GCTTGCTTGCTTTTT" + base
        samples[t] = dict(dna=seq, model=calls * 6, observed=calls + ["1?1"])
    return dict(windows=[dict(name="tiny", samples=samples)])


def block(payload=None):
    return list(data.from_records(payload or panel(), "fixture"))[0]


def table(code):
    row = [0] * 9
    for p in code:
        row[v.KEYS.index(p)] += 1
    return row


def complete(calls):
    return list(product(*[("0", "1") if x == "x" else (x,) for x in calls]))


class Limits(unittest.TestCase):
    def test_all_three_row_masks(self):
        # Try every completion, then all ways of reconnecting the two columns.
        for code in combinations_with_replacement(v.KEYS, 3):
            x, y = zip(*code)
            a, b = complete(x), complete(y)

            def bounds(q):
                same = [
                    sum(x == y for x, y in zip(lft, rgt)) for lft, rgt in product(a, q)
                ]
                return F(min(same), 3), F(max(same), 3)

            self.assertEqual(v.agreement(table(code)), bounds(b))
            self.assertEqual(
                v.separate(table(code)), bounds({p for z in b for p in permutations(z)})
            )

    def test_store_width_and_order(self):
        cells = list(product((-1, 0, 1), repeat=3))
        for n in (1, 27, 255, 256, 65535, 65536):
            x = np.array([cells[k % len(cells)] for k in range(n)], np.int8)
            ij = np.triu_indices(x.shape[1], 1)
            h = pairs.counts(x, ij)
            f = scan.frame(x, h)
            self.assertEqual(f["width"], 1 if n < 256 else (2 if n < 65536 else 4))
            for k, (i, j) in enumerate(combinations(range(3), 2)):
                q = v.table(f, i, j)
                self.assertEqual(sum(q), n)
                self.assertEqual(q[:4], tuple(h[k]))
                self.assertEqual(q[4:], tuple(pairs.partial_counts(x, ij, h)[k]))

    def test_invalid_ledger(self):
        with self.assertRaises(ValueError):
            v.pack(256, [0, 1], [0, 0], b"0", 1)
        with self.assertRaises(ValueError):
            v.pack(7, [0, 1], [0, 0], b"", 1)
        with self.assertRaises(ValueError):
            v.agreement([0] * 9)
        f = v.pack(7, [0, 1], [0, 0], b"\x02", 1)
        for i, j in [(1, 0), (0, 2), (0, 1)]:
            with self.assertRaises(ValueError):
                v.table(f, i, j)
        with self.assertRaises(ValueError):
            v.expand(f["cells"], 2)
        with self.assertRaises(ValueError):
            v.expand(f["cells"], 0)
        with self.assertRaises(ValueError):
            v.expand("XXXX", 1)

    def test_rank_known_rectangle(self):
        def at(x, y, z):
            return (10 - x - y + z, y - z, x - z, z)

        rows = [at(4, 4, 1), at(4, 6, 3), at(6, 4, 3), at(6, 6, 3)]
        self.assertEqual(rank_grid.fit(rows), (F(0), F(1, 20)))
        for p in permutations(rows):
            self.assertEqual(rank_grid.fit(p[:3]).extra, 0)
            self.assertEqual(rank_grid.fit(p).extra, F(1, 20))
        with self.assertRaises(ValueError):
            rank_grid.fit([rows[0]])
        self.assertIsNone(rank_grid.fit([rows[1], (*rows[0], 0, 0, 1, 0, 0)]))
        with self.assertRaises(ValueError):
            rank_grid.intervals([[1, 1, 0, 1]] * 2)
        with self.assertRaises(ValueError):
            rank_grid.intervals([[1, 1.0, 1, 1]] * 2)

    def test_integer_columns(self):
        cells = [h for h in product(range(3), repeat=4) if sum(h) == 2]
        for n in (2, 3, 4):
            mats = list(combinations_with_replacement(cells, n))
            out = rank_grid.columns(np.array(mats).transpose((1, 0, 2)))
            for network, score in zip(mats, zip(*out), strict=True):
                self.assertEqual(
                    tuple(F(int(x), 8) for x in score), rank_grid.fit(network)
                )
        for bad in [
            np.ones((2, 1, 4), float),
            np.zeros((2, 1, 4), int),
            np.ones((5, 2, 4), int),
            np.ones((2, 0, 4), int),
            np.array([[[1, 1, 0, 0]], [[0, 3, 1, 0]]]),
        ]:
            with self.assertRaises(ValueError):
                rank_grid.columns(bad)

    def test_unequal_depth_and_large_lcm(self):
        for depths in [(3, 7, 11), (50021, 50023, 50033, 50047)]:
            cells = [
                np.array([[n - 2, 1, 0, 1], [n, 0, 0, 0]], dtype=np.int64)
                for n in depths
            ]
            stats, lead = scan.rank_test(cells, depths, ([2, 4], [10, 10]))
            f = rank_grid.fit([h[0] for h in cells])
            self.assertEqual(
                stats,
                dict(
                    valid=2,
                    pair=int(f.pair > 0),
                    extra=int(f.extra > 0),
                    new=int(f.pair == 0 and f.extra > 0),
                ),
            )
            self.assertIsNone(lead)


class Screen(unittest.TestCase):
    def setUp(self):
        d = TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.root = Path(d.name)
        self.path = self.root / "private.json"
        self.path.write_text(json.dumps(panel()))

    def test_pilot_only(self):
        w = block()
        doc = scan.screen([w], batch_size=4, points=100)
        z = doc["rows"][0]
        self.assertEqual(
            (z["lead"], z["contrast"], z["status"]), ([1, 5], ["a", "b"], "repeated")
        )
        # Selecting again after the pilot could find another pair. The lead must fail.
        w.predictions["b"][4:, 0] = w.predictions["a"][4:, 0]
        r = scan.screen([w], batch_size=4)["rows"][0]
        self.assertEqual((r["lead"], r["status"]), ([1, 5], "failed"))
        w.predictions["b"][:4, :] = -1
        r = scan.screen([w], batch_size=4)["rows"][0]
        self.assertEqual((r["status"], r["rank"]["pilot"]["valid"]), ("unknown", 0))

    def test_first_and_other_ties(self):
        t = np.array([[2, 1, 0, 1], [2, 1, 0, 1]])
        u = np.array([[0, 7, 0, 0], [0, 7, 0, 0]])
        self.assertEqual(scan.select([t, t, u, t], [4, 4, 7, 4]), (1, 2, 0))
        case = panel()
        s = case["windows"][0]["samples"]
        s["c"] = dict(s["b"], dna=s["b"]["dna"][:-1] + "G")
        z = scan.screen([block(case)], batch_size=4)["rows"][0]
        self.assertEqual(z["contrast"], ["a", "b"])
        self.assertEqual(len(z["versions"]), 4)

    def test_uncertain_missing_positions_and_ids(self):
        w = block()
        w.uncertain = (1,)
        r = scan.screen([w], batch_size=4)["rows"][0]
        self.assertEqual(r["sites"], [5, 9])
        self.assertEqual(r["excluded"], [[1, "border", "111"]])
        w.uncertain = ()
        w.positions["b"] = w.positions["b"][:-1]
        w.predictions["b"] = w.predictions["b"][:, :-1]
        self.assertEqual(scan.screen([w], batch_size=4)["rows"][0]["status"], "changed")
        r = scan.screen([w], batch_size=4, shared=True)["rows"][0]
        self.assertTrue(r["changed"])
        self.assertEqual(r["excluded"], [[9, "absent", "110"]])
        self.assertEqual(r["pairs"], 1)
        w.alleles["a"] = w.alleles["b"]
        with self.assertRaisesRegex(ValueError, "Duplicated"):
            scan.screen([w])

    def test_blocked(self):
        w = block()
        self.assertEqual(scan.screen([w])["rows"][0]["status"], "few_rows")
        self.assertEqual(scan.screen([w], guard=11)["rows"][0]["status"], "few_sites")
        p = panel()
        del p["windows"][0]["samples"]["a"]
        self.assertEqual(scan.screen([block(p)])["rows"][0]["status"], "single")
        w.edits = {"a": (1, 2)}
        with self.assertRaisesRegex(ValueError, "No single"):
            scan.screen([w])

    def test_measured_omissions(self):
        w = block()
        w.measured["b"] = w.measured["b"][:2]
        w.measured["WT"][:] = -1
        r = scan.screen([w], source="measured")["rows"][0]
        self.assertEqual(r["status"], "observed")
        self.assertEqual(r["rank"]["measured"]["valid"], 0)
        self.assertEqual(v.table(r["blocks"]["measured"][0], 0, 1)[-1], 3)
        self.assertEqual(r["depths"], [3, 3, 2])
        self.assertNotIn("reserve", r)

    def test_cli(self):
        folder = self.root / "run"
        txt = run(
            "letters",
            "--input",
            self.path,
            "--out",
            folder,
            "--batch-size",
            4,
            "--points",
            90,
        )
        self.assertIn("Repeated in both checks", txt)
        r = v.load(folder)
        self.assertFalse(r["reference"])
        self.assertEqual(r, read(folder / "explore.html"))
        self.assertNotIn("GCTTGCTT", store.encode(r))
        self.assertNotIn("private", store.encode(r))
        m = run("show", folder, "--window", "tiny", "--site", "15", "--pair", 1, 9)
        self.assertIn("Manual inspection", m)
        self.assertIn("6 files", run("verify", folder))
        for more in [
            ("--site", 15),
            ("--window", "bad"),
            ("--pair", 1, 5),
            ("--source", "measured"),
            ("tiny-a",),
            ("--window", "tiny", "--site", 15, "--pair", 1, 8),
        ]:
            run("show", folder, *more, error=True)
        for extra in [
            ("--map", self.path),
            ("--points", 101),
            ("--guard", -5),
            ("--batch-size", 0),
            ("--out", folder),
            ("--source", "measured", "--batch-size", 4),
        ]:
            run("letters", "--input", self.path, *extra, error=True)
        run("letters", "--archive", "--source", "measured", error=True)
        (folder / "calls.csv").write_text("oops")
        self.assertIn("changed", run("show", folder, error=True))

    def test_export(self):
        out = self.root / "obs"
        self.assertIn(
            "Measured difference",
            run("letters", "--input", self.path, "--source", "measured", "--out", out),
        )
        doc = v.load(out)
        h = (out / "explore.html").read_text()
        self.assertIn("default-src 'none'", h)
        self.assertIn(
            "Measured calls", run("show", out, "--window", "tiny", "--site", 15)
        )
        with gzip.open(out / "sites.csv.gz", "rt") as f:
            sites = list(csv.DictReader(f))
        self.assertEqual([r["present"] for r in sites], ["p111"] * 3)
        with open(out / "calls.csv") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(sum(int(r["n"]) for r in rows), 9)
        graph = ET.fromstring(report.graph(doc)).find("{*}graph")
        ids = {n.attrib["id"] for n in graph.findall("{*}node")}
        observations = 0
        for e in graph.findall("{*}edge"):
            self.assertTrue({e.attrib["source"], e.attrib["target"]} <= ids)
            d = {f.attrib["key"]: f.text for f in e.findall("{*}data")}
            observations += int(d.get("count", 0))
        self.assertEqual(observations, 9)

    @unittest.skipIf(h5py is None, "Requires h5py")
    def test_native(self):
        src = self.root / "private.h5"
        mapping = self.root / "samples.tsv"
        with h5py.File(src, "w") as f:
            samples = panel()["windows"][0]["samples"]
            ids = [f"private-id{i}" for i in range(3)]
            f.attrs.update(
                dict(
                    schema="smfnet.samples",
                    schema_version=2,
                    assay_type="cg_gc_accessibility",
                    num_regions=3,
                )
            )
            f.create_dataset(
                "region_ids", data=np.array(ids, dtype=h5py.string_dtype("utf-8"))
            )
            lines = ["window\tversion\tregion_id"]
            for i, (t, s) in enumerate(samples.items()):
                z = f.create_group(f"regions/{i:08d}")
                z.attrs.update(
                    dict(
                        window_start=127,
                        model_input_length=32,
                        model_output_offset=4,
                        region_id=ids[i],
                    )
                )
                z.create_dataset(
                    "dna", data=np.array(["ACGT".index(k) for k in s["dna"]], np.int8)
                )
                z.create_dataset(
                    "predicted/positions", data=np.array([1, 5, 9], np.int32)
                )
                z.create_dataset(
                    "predicted/smf",
                    data=np.array([list(map(int, x)) for x in s["model"]], np.int8),
                )
                lines.append(f"tiny\t{t}\t{ids[i]}")
            mapping.write_text("\n".join(lines) + "\n")
        out = self.root / "test"
        run(
            "letters", "--input", src, "--map", mapping, "--out", out, "--batch-size", 4
        )
        z = v.load(out)
        self.assertEqual(z["rows"][0]["lead"], [5, 9])
        self.assertNotIn("private", store.encode(z))


class Archive(unittest.TestCase):
    def test_all_saved_cells(self):
        fresh = scan.screen(data.checked(data.files("archive"), "predicted"))
        self.assertTrue(normalized(fresh) == normalized(read()))
        r = v.select(fresh, "R01", 923)
        self.assertEqual(
            v.additional(r), [(17, 223, 8, 72), (15, 206, 9, 90), (55, 83, 31, 151)]
        )
        h = v.additional(r)[1:]
        self.assertEqual(v.difference(*h), (F(101, 320),) * 2)
        self.assertEqual(
            v.difference(*h, metric=v.separate), (F(-27, 320), F(193, 320))
        )
        self.assertEqual(rank_grid.fit(v.additional(r)).shared, 0)
        self.assertEqual(
            sum(1 for t in fresh["rows"] if t.get("reserve", {}).get("n")), 29
        )
