"""Checks of information available to each model, split, weights and controls."""

import unittest
import numpy as np
from footprint_atlas import triples as tr
from . import features, panel, study


def fixture():
    rng = np.random.default_rng(4431)
    coords = np.array(
        [2, 11, 52, 95, 132, 145, 180, 219, 233, 300, 352, 400, 440, 445, 496, 520]
    )
    out = []
    for i in range(7):
        p = len(coords)
        draws = rng.integers(2, size=(70, p))
        observed = rng.choice([-1, 0, 1], p=[0.08, 0.47, 0.45], size=(82, p))
        out.append(
            panel.Region(
                f"W{i:02d}" if i < 6 else "R01",
                panel.CHROMS[i % 2],
                coords,
                draws,
                observed,
            )
        )
    return out


class TestPanel(unittest.TestCase):
    def test_four_row_invariance(self):
        # Invert two positions on four complete rows while keeping all pairs.
        rng = np.random.default_rng(315)
        base = rng.integers(2, size=(80, 9))
        vals = []
        for which in (tr.EVEN, tr.ODD):
            tail = np.array(
                [(*tr.WORDS[j], 1 - tr.WORDS[j][0], 0, 1, 1, 1, 0) for j in which]
            )
            draws = np.vstack((base, tail))
            profile = features.pair_map(np.arange(9) * 50, draws)
            idx = next(tr.indices(9))
            counts = tr.cells(tr.binary(draws), idx)
            vals.append(features.columns(profile, idx, counts, tr.conditional(counts)))
        a, names, models = vals[0]
        b = vals[1][0]
        np.testing.assert_array_equal(a[:, models["pairs"]], b[:, models["pairs"]])
        self.assertGreater(
            abs(a[0, names.index("conditional")] - b[0, names.index("conditional")]),
            0.1,
        )
        self.assertGreater(
            abs(a[0, names.index("smoothed")] - b[0, names.index("smoothed")]), 0.01
        )
        self.assertEqual(
            set(models["score"]) - set(models["pairs"]), {names.index("conditional")}
        )
        self.assertEqual(len(names), len(set(names)))

    def test_training_split(self):
        regions = fixture()
        fit = panel.fit(regions)
        for (chrom, band), ids in fit.training.items():
            self.assertEqual(
                tuple(
                    t.window for t in regions if t.window[0] == "W" and t.chrom != chrom
                ),
                ids,
            )
        out = study.results(regions, fit)
        self.assertEqual(len(out["windows"]), len(regions) * len(study.VIEWS))
        for r in out["windows"]:
            self.assertEqual(r["coin"], 0.25)
        # Change measurements on chromosome 8 only. Its own test coefficients must be identical.
        for r in regions:
            if r.chrom == "chr8":
                r.measured[r.measured != -1] = 1 - r.measured[r.measured != -1]
        other = panel.fit(regions)
        for band in panel.BANDS:
            for m, v in fit.ridge["chr8", band].items():
                np.testing.assert_array_equal(v, other.ridge["chr8", band][m])

    def test_reservoir(self):
        a = panel.Accumulator(1, 73)
        for x, y, w in ((1, 0.2, 5), (2, 0.4, 1), (3, 0.9, 4)):
            a.add(
                np.array([[x]], dtype=float), np.array([y]), np.array([w], dtype=float)
            )
        np.testing.assert_allclose(a.stats().x, [1.9])
        self.assertAlmostEqual(a.stats().y, 0.5)
        self.assertAlmostEqual(a.stats().xy[0], 1.26)
        self.assertLess(abs(a.rows[:, 0].mean() - 1.9), 0.09)
        self.assertEqual(set(a.rows[:, 0]), {1.0, 2.0, 3.0})

    def test_reference_criteria(self):
        ref = study.compare(
            np.full(20, 0.25), np.full(20, 0.24), np.array(["chr8", "chr16"] * 10)
        )
        self.assertEqual(ref["positive"], 1)
        self.assertAlmostEqual(ref["relative"], 0.04)
        self.assertAlmostEqual(ref["omit_min"], 0.01)
        null = study.compare(
            np.full(20, 0.25),
            np.array([0.27, 0.22] * 10),
            np.array(["chr8", "chr16"] * 10),
        )
        self.assertEqual(null["positive"], 0)


if __name__ == "__main__":
    unittest.main()
