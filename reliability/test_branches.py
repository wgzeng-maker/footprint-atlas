"""Check distinct denominators by enumerating completions and by direct counting."""

import contextlib
import io
import itertools
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

import numpy as np

from branch_check import cross_check, direct, study
from branches import analyze, classify, main, saved, supplied
from project import ROOT, panel, published
from readout import scan

try:
    import h5py
except ImportError:
    h5py = None


def complete(raw, p):
    rr, cc = np.where(raw < 0)
    # Directly enumerate all complete tables and use the publication's
    # caller, retaining the same two fixed assay positions throughout.
    options = list(itertools.product((0, 1), repeat=len(rr)))
    all_rows = np.tile(raw, (len(options), 1, 1))
    all_rows[:, rr, cc] = np.asarray(options, dtype=int)
    y = published(all_rows.reshape(-1, len(p)), p).reshape(all_rows.shape)
    both = (y[:, :, 1] == 3) & (y[:, :, -2] == 3)
    joined = both & (all_rows[:, :, 2:-2] == 1).all(2)
    return [
        (Fraction(int(a), len(raw)), Fraction(int(a), int(b)) if b else None)
        for a, b in zip(joined.sum(1), both.sum(1), strict=True)
    ]


def truth(a, b):
    if any(all(w is None for _, w in side) for side in (a, b)):
        return "no_group"
    if any(w is None for _, w in a + b):
        return "may_be_empty"

    def sign(u, v):
        return int(u > v) - int(u < v)

    signs = {(sign(z, x), sign(w, y)) for (x, y), (z, w) in itertools.product(a, b)}
    if len(signs) > 1:
        return "unresolved"
    u, v = signs.pop()
    if not u:
        return "within_only" if v else "both_flat"
    if not v:
        return "overall_only"
    return "same_direction" if u == v else "opposite"


class BranchTests(unittest.TestCase):
    def test_sharp(self):
        rng = np.random.default_rng(1576)
        p = np.arange(5) * 82
        for t in range(140):
            sides = []
            keys = []
            for n in (2, 3):
                x = rng.choice([0, 1], size=(n, len(p)), p=[0.25, 0.75])
                x.flat[rng.choice(x.size, size=t % 4, replace=False)] = -1
                sides.append(complete(x, p))
                keys.append(next(scan(x, p, pair=(82, 246))))
            self.assertEqual(classify(*keys), truth(*sides))

    def test_archive(self):
        original = {
            (r["window"], r["version"]): r
            for r in panel.read(ROOT / "support/results/pairs.csv")
            if r["consistent"] == "1"
        }
        outcomes = []
        for item in saved():
            z = next(analyze(item, pair=item.focus))
            recorded = original[z["window"], z["version"]]
            outcomes.append(z["result"])
            self.assertAlmostEqual(z["overall_low"], float(recorded["same_delta"]))
            self.assertAlmostEqual(z["group_low"], float(recorded["parent_delta"]))
            self.assertAlmostEqual(z["within_low"], float(recorded["delta"]))
        self.assertEqual(outcomes.count("opposite"), 2)
        self.assertEqual(outcomes.count("within_only"), 1)

    def test_study(self):
        a, b = study()
        self.assertEqual((sum(r["pairs"] for r in a), sum(r["opposing"] for r in a)), (80968, 9266))
        self.assertEqual((sum(r["at_10"] for r in a), sum(r["at_10"] > 0 for r in a)), (507, 24))
        cases = [z for z in b if z["mode"] == "additional"]
        self.assertEqual(len(cases), 15)
        self.assertTrue(all(z["repeats"] for z in cases))
        for minimum, expected in ((1, 10), (12, 2)):
            sub = [z for z in b if z["mode"] == f"half_min{minimum}"]
            self.assertEqual(sum(r["repeats"] for r in sub), 20)
            self.assertEqual(sum(r["selected_ten"] and r["repeats_ten"] for r in sub), expected)
        w = next(saved())
        counts = cross_check(w, direct(*w.grid))
        self.assertEqual(sum(counts.values()), 1378)
        for a in saved(True):
            z = next(analyze(a, pair=(882, 956)))
            original = next(r for r in cases if r["version"] == z["version"] and r["cutoff"] == 70)
            self.assertEqual(z["result"], "opposite")
            self.assertEqual(z["wt_same_min"], original["x"])
            self.assertEqual(z["alt_same_min"], original["y"])

    def test_external(self):
        path = ROOT / "whole/demo.json"
        with contextlib.redirect_stdout(io.StringIO()) as text, tempfile.TemporaryDirectory() as d:
            out = Path(d) / "branches"
            args = ["--input", str(path), "--source", "predicted", "--out", str(out)]
            main(args)
            self.assertEqual(panel.read(out / "summary.csv")[0]["status"], "grid_changed")
            self.assertEqual(panel.read(out / "links.csv.gz"), [])
            with self.assertRaises(FileExistsError):
                main(args)
            args[-1] = str(Path(d) / "shared")
            main(args + ["--project"])
            results = panel.read(Path(args[-1]) / "links.csv.gz")
            self.assertEqual(len(results), 15)
            self.assertTrue(all(w["status"] == "projected" for w in results))
            main(["--selected", "--window", "W44", "--edit", "G913A"])
            self.assertIn("The overall share stays fixed", text.getvalue())
            main(["--additional", "--edit", "G922T", "--pair", "882", "956"])
            self.assertIn("40.9%", text.getvalue())

    @unittest.skipUnless(h5py, "h5py optional")
    def test_v2(self):
        with tempfile.TemporaryDirectory() as folder:
            names = Path(folder) / "names.tsv"
            names.write_text("window\tversion\tregion_id\nw\tWT\tref\nw\tvariant\talt\n")
            path = Path(folder) / "samples.h5"
            with h5py.File(path, "w") as f:
                f.attrs.update(schema="smfnet.samples", schema_version=2, num_regions=2)
                f.create_dataset("region_ids", data=[b"alt", b"ref"])
                for i, name in enumerate(("alt", "ref")):
                    g = f.create_group(f"regions/{i:08d}")
                    g.attrs.update(
                        region_id=name, window_start=0, model_input_length=10, model_output_offset=0
                    )
                    g.create_dataset("dna", data=[2, 1, 2, 1, 2, 1, 2, 1, 0, i * 3])
                    g.create_dataset("predicted/positions", data=[1, 3, 5, 7])
                    g.create_dataset("predicted/smf", data=np.ones((i + 1, 4), int))
            (w,) = supplied(path, "predicted", names)
            z = list(analyze(w))
            self.assertEqual(len(z), 6)
            self.assertEqual((z[0]["wt_rows"], z[0]["alt_rows"]), (2, 1))
            with self.assertRaises(ValueError):
                list(supplied(path, "observed", names))
