"""Independent checks on the sparse-grid and single-deletion controls."""

import unittest

import numpy as np

from gaps import frequency
from logic import APART, TOGETHER, Analysis, Label, bounds
from one_site import design
from readout import Links
from test_reliability import all_words


class GridChange(unittest.TestCase):
    def test_one_deletion(self):
        positives = negatives = 0
        for p in (
            np.array([0, 9, 71, 87, 96, 145, 151, 212, 235]),
            np.array([0, 22, 79, 84, 86, 114, 151, 176, 223]),
        ):
            x = all_words((0, 1), len(p))
            i, j = np.triu_indices(len(p), 3)
            y = Label.prepare(x, p)
            for kill in range(1, len(p) - 1):
                keep = np.arange(len(p)) != kill
                ok = (i < kill) & (j > kill)
                a, b = i[ok], j[ok]
                active = y.complete(a, b) & (y.classes(a, b) == APART)
                q = Links(x[:, keep], p[keep]).at(a, b - 1)
                expected = active & (x[:, kill, None] == 0) & ((y.zeros[:, b] - y.zeros[:, a]) == 1)
                actual = active & q.confirmed & (q.proposed == TOGETHER)
                np.testing.assert_array_equal(expected, actual)
                positives += actual.sum()
                negatives += (active & ~actual).sum()
        self.assertGreater(positives, 0)
        self.assertGreater(negatives, 0)

    def test_geometry(self):
        p = np.array([1, 2, 18, 20, 40, 45, 62, 155, 156, 200, 202])
        i, j = np.triu_indices(len(p), 3)
        model = design(p, i, j)
        for index, (a, b) in enumerate(zip(i, j)):

            def criterion(k):
                new = np.delete(p[a : b + 1], k - a)
                return max(np.diff(new)) - 1, p[k + 1] - p[k - 1] - 1

            candidates = list(range(a + 1, b))
            hi = max(candidates, key=criterion)
            lo = min(candidates, key=criterion)
            self.assertEqual(
                tuple(x[index] for x in model), (hi, lo, criterion(hi)[0], criterion(lo)[0])
            )

    def test_grid_counts(self):
        p = [5, 50, 60, 90, 180, 222]
        raw = all_words((-1, 0, 1), len(p))
        i, j = np.triu_indices(len(p), 1)
        z, q = Analysis(raw, p).evidence(i, j)
        for seed in range(4):
            m = np.random.default_rng(seed).random(z.low.shape) < 0.5
            f = bounds(z, m)
            for v, key in zip(frequency(q, m), ("lo", "hi", "parent_min", "parent_max")):
                np.testing.assert_allclose(v, f[key])
