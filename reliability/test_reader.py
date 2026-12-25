"""Public command, fast pass and omitted-column controls."""

import contextlib
import io
import tempfile
import unittest
from pathlib import Path

import numpy as np

from gaps import analyze, largest, retained
from logic import Analysis, bounds
from project import Rules, panel
from readout import Links, scan
from records import DATA, read
from screen import hdf, main
from test_reliability import all_words, site_fixture

try:
    import h5py
except ImportError:
    h5py = None


class Client(unittest.TestCase):
    def test_table(self):
        p, x = site_fixture()
        x = all_words((-1, 0, 1), len(p))
        for cutoff in (60, 70, 80):
            rules = Rules(cutoff, 50)
            ref = Analysis(x, p, rules)
            public = Links(x, p, rules)
            for direct in (True, False):
                rows = list(scan(x, p, rules, visible=direct, batch=2 * len(x)))
                self.assertEqual(len(rows), 21)
                for r in rows:
                    a, b = np.searchsorted(p, [r["left"], r["right"]])
                    i, j = np.array([a]), np.array([b])
                    cert = public.at(i, j)
                    z, q = ref.evidence(i, j)
                    predicted, masks = ref.claims(i, j, z, q)
                    np.testing.assert_array_equal(cert.confirmed, masks["sharp"])
                    np.testing.assert_array_equal(
                        cert.proposed, np.where(masks["paper"], predicted, 0)
                    )
                    f = bounds(z, ref.label.direct(i, j) if direct else None)
                    for k, t in [
                        ("low", "lo"),
                        ("high", "hi"),
                        ("both_min", "parent_min"),
                        ("both_max", "parent_max"),
                    ]:
                        if np.isnan(f[t][0]):
                            self.assertIsNone(r[k])
                        else:
                            self.assertEqual(r[k], f[t][0])
                    self.assertEqual(r["longest_gap_bp"], max(np.diff(p[a : b + 1])) - 1)
                    self.assertEqual(r["continuous_coverage"], (x[:, a : b + 1] >= 0).all(1).sum())
                    self.assertEqual(r["held_for_review"], (masks["paper"] & ~masks["sharp"]).sum())

    def test_fast_and_single(self):
        p, x = site_fixture()
        one = list(scan(x, p, pair=(10, 190)))[0]
        self.assertEqual(one["held_for_review"], 1)
        self.assertEqual((one["low"], one["high"]), (1 / 3, 2 / 3))
        fast = list(scan(x, p, proposals_only=True, pair=(10, 190)))[0]
        self.assertTrue(all(v == one[k] for k, v in fast.items()))
        self.assertNotIn("high", fast)
        invalid = [
            dict(pair=(66, 100)),
            dict(pair=(100, 65)),
            dict(pair=(-1, 255)),
            dict(lo=0),
            dict(inside=-1),
            dict(batch=0),
            dict(hi=8, lo=10),
        ]
        for kw in invalid:
            with self.assertRaises(ValueError):
                list(scan(x, p, **kw))
        with self.assertRaises(ValueError):
            list(scan(x[0:0], p))
        with self.assertRaises(ValueError):
            list(scan(x, p, Rules(20, 40)))
        a = Links(x, p)
        for i, j in ((0, 8), (-1, 5), ([3], [4, 5]), ([3], [1]), (1.1, 4)):
            with self.assertRaises(ValueError):
                a.at(i, j)
        none = list(scan(np.zeros_like(x), p))[0]
        self.assertTrue(none["may_be_empty"])
        self.assertIsNone(none["low"])
        self.assertEqual(none["majority"], "no_qualifying_row")

    def test_cli(self):
        p, x = site_fixture()
        with (
            tempfile.TemporaryDirectory() as folder,
            contextlib.redirect_stdout(io.StringIO()) as text,
        ):
            source = Path(folder) / "test.npz"
            output = Path(folder) / "network.csv"
            np.savez(source, p=p, x=x)
            args = ["--npz", str(source), "--csv", str(output), "--show", "3"]
            main(args)
            self.assertEqual(len(panel.read(output)), 21)
            self.assertIn("Held", text.getvalue())
            with self.assertRaises(FileExistsError):
                main(args)
            self.assertEqual(len(panel.read(output)), 21)
            main(["--fast", "--pair", "704", "797"])
            self.assertIn("143 rows", text.getvalue())

    @unittest.skipUnless(h5py, "Optional HDF5 boundary")
    def test_hdf(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "synthetic.h5"
            p, x = site_fixture()
            with h5py.File(path, "w") as f:
                f.create_dataset("smf_mat/item", data=x.T)
                f.create_dataset("smf_pos/item", data=p)
            s = hdf(path, "item")
            np.testing.assert_array_equal(s.x, x)
            np.testing.assert_array_equal(s.p, p)
            with self.assertRaises(ValueError):
                hdf(path, "item", audit=True)
            with self.assertRaises(ValueError):
                hdf(path, "unknown")
            second = Path(folder) / "v2.h5"
            with h5py.File(second, "w") as f:
                f.attrs.update(schema="smfnet.samples", schema_version=2, num_regions=1)
                f.create_dataset("region_ids", data=[b"item"])
                g = f.create_group("regions/00000000")
                g.attrs.update(
                    region_id="item", window_start=0, model_input_length=10, model_output_offset=0
                )
                g.create_dataset("dna", data=[2, 1, 2, 1, 2, 1, 2, 1, 0, 3])
                g.create_dataset("predicted/positions", data=[1, 3, 7])
                g.create_dataset("predicted/smf", data=[[1, 0, 1], [-1, 1, 1]])
            s = hdf(second, "item", "predicted", audit=True)
            np.testing.assert_array_equal(s.p, [1, 3, 5, 7])
            np.testing.assert_array_equal(s.x, [[1, 0, -1, 1], [-1, 1, -1, 1]])
            with self.assertRaises(ValueError):
                hdf(second, "item", "observed")


class Thinning(unittest.TestCase):
    def test_context(self):
        it = read(DATA / "active.bin.gz")
        w = next(it)
        for _ in range(2):
            w = next(it)
        label = Analysis(w.x, w.p).label
        for mode in ("random", "context"):
            self.assertEqual(retained(w, mode).sum(), w.gc.sum())
            a, case = analyze(w, label, mode)
            b, new = analyze(w, label, mode, capacity=1900)
            self.assertEqual(a, b)
            self.assertEqual(case, new)
            for row in a:
                self.assertGreaterEqual(row["claims"] - row["survives"], row["wrong"])
                self.assertEqual(row["pad_miss"], 0)
        i, j = np.triu_indices(len(w.p), k=1)
        expect = [max(np.diff(w.p[a : b + 1])) - 1 for a, b in zip(i, j)]
        np.testing.assert_array_equal(largest(w.p, i, j), expect)
