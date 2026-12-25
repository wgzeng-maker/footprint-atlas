"""Cross-check counts using independent kinds of aggregation."""

import itertools
import unittest

import numpy as np

from boundaries import count
from deletion_controls import CONDITIONS, feasible, flanks, score
from geometry import probabilities, weights
from logic import APART, Label
from one_site import SETS
from readout import SiteIndex, scan
from records import DATA, read
from test_reliability import all_words


class Validation(unittest.TestCase):
    def test_masked_totals(self):
        w = next(read(DATA / "active.bin.gz"))
        index = SiteIndex()
        rows = list(scan(w.x, w.p, site_index=index))
        _, nsite, pairs, _ = count(w)
        for k, r in enumerate(index.rows()):
            self.assertEqual(r["reads_with_single_break"], nsite[k])
            self.assertEqual(r["pair_occurrences"], pairs[k])
        self.assertEqual(sum(r["one_break"] for r in rows), sum(pairs.values()))
        for r in rows:
            self.assertEqual(r["gap_warning"], r["longest_gap_bp"] >= 15)
            self.assertLessEqual(r["one_break"], r["bracketed_split"])
            self.assertLessEqual(r["top_break_count"], r["one_break"])
            if r["top_break_site"] is not None:
                self.assertLess(r["left"], r["top_break_site"])
                self.assertLess(r["top_break_site"], r["right"])

    def test_positions(self):
        p = np.array([10, 25, 29, 60, 104, 150, 249, 280, 300, 329])
        for i, j in itertools.combinations(range(1, len(p) - 1), 2):
            if j - i < 2:
                continue
            left = np.arange(i)
            right = np.arange(j + 1, len(p))
            tests = np.array([(a, b) for a in left for b in right])
            x = np.ones((len(tests), len(p)), np.int8)
            for m, (a, b) in enumerate(tests):
                x[m, a] = x[m, b] = 0
            b = flanks(x, p)
            for k in range(i + 1, j):
                trial = x.copy()
                trial[:, k] = 0
                truth = Label.prepare(trial, p).classes([i], [j]) == APART
                np.testing.assert_array_equal(
                    feasible(b, np.array([i]), np.array([j]), np.array([k])), truth
                )

    def test_spacing_control(self):
        p = np.array([0, 2, 8, 15, 17, 21])
        measured = {t: 0 for t in range(1, len(p) - 1)}
        for a in range(1, p[-1]):
            for b in range(a, p[-1]):
                hit = np.flatnonzero((p >= a) & (p <= b))
                if len(hit) == 1:
                    measured[hit[0]] += 1
        for t, c in measured.items():
            self.assertEqual(weights(p, t)[1], c)
        self.assertAlmostEqual(
            probabilities(p, np.array([2]), np.array([4]))["segment"][0], 42 / 50
        )

    def test_random_priority(self):
        w = next(read(DATA / "active.bin.gz"))
        a, b = score(w, 4000), score(w)
        self.assertEqual(a, b)
        self.assertEqual(len(a), len(SETS) * len(CONDITIONS))
        for r in a:
            self.assertLessEqual(r["picked_wide"] + r["picked_narrow"], r["reads"])
            self.assertLessEqual(r["reads"], r["n"])

    def test_census_exhaustive(self):
        from types import SimpleNamespace

        p = np.arange(10) * 80
        x = all_words((0, 1), len(p))
        w = SimpleNamespace(
            p=p, x=x, info={k: "dummy" for k in ("group", "region", "chrom", "source_split")}
        )
        _, ref, pairs, _ = count(w)
        idx = SiteIndex()
        list(scan(x, p, site_index=idx))
        for j, item in enumerate(idx.rows()):
            self.assertEqual(ref[j], item["reads_with_single_break"])
            self.assertEqual(pairs[j], item["pair_occurrences"])
