"""Checks for arrangement, annotation and disjoint measurement models."""

from itertools import combinations
import unittest

import numpy as np
from numpy.testing import assert_allclose
from scipy.special import softmax

from . import alternate, availability as avail, availability_source as archive
from . import probe_source, probes, spatial


class Layout(unittest.TestCase):
    def test_adjacency_range(self):
        for n in range(2, 9):
            valid, score = spatial.tendency(n)
            for k in range(n + 1):
                subset = score[alternate.count_map(n) == k]
                self.assertEqual(valid[k], 2 <= k < n)
                self.assertEqual(min(subset), 0.0)
                self.assertEqual(max(subset), float(valid[k]))

    def test_model_gradients(self):
        rng = np.random.default_rng(90)
        h = rng.integers(0, 90, 32)
        member, x, _ = spatial.structure(5)
        for design in x.values():
            args = design, alternate.count_map(5), member, h, h @ member, 0.7
            beta = rng.normal(size=design.shape[1])
            _, grad, hess, _ = spatial.evaluate(beta, *args)
            step = 1e-5
            v = rng.normal(size=len(beta))
            a, g, *_ = spatial.evaluate(beta + v * step, *args)
            b, f, *_ = spatial.evaluate(beta - v * step, *args)
            assert_allclose((a - b) / (2 * step), grad @ v, atol=1e-6)
            assert_allclose((g - f) / (2 * step), hess @ v, atol=1e-6)
            self.assertGreaterEqual(np.linalg.eigvalsh(hess)[0], 0.7 - 1e-7)

    def test_known_model(self):
        member, x, _ = spatial.structure(6)
        for model, design in x.items():
            logits = design @ np.linspace(-0.4, 0.7, design.shape[1])
            p = np.zeros(len(logits))
            for mask in member.T.astype(bool):
                p[mask] = softmax(logits[mask])
            logq, _, res = spatial.fit(1e5 * p, model, penalty=0.001)
            assert_allclose(np.exp2(logq), p, atol=2e-7)
            self.assertLess(res, 1e-4)

    def test_uniform_and_poisoned_input(self):
        for name in spatial.FEATURES:
            pred, beta, _ = spatial.fit(np.ones(8), name)
            assert_allclose(beta, 0.0)
            assert_allclose(pred, -np.log2(np.array([1, 3, 3, 3, 3, 3, 3, 1])))
        for h in (np.zeros(8), np.ones(7), np.array([1, 1, -1, 1]), np.full(8, np.nan)):
            with self.assertRaises(ValueError):
                spatial.fit(h)

    def test_matched_at_fixed_counts(self):
        a, b = np.zeros(16), np.zeros(16)
        a[[1, 3, 15]] = [50, 200, 250]
        b[[0, 5]] = [200, 300]
        d = spatial.standardize({"a": a, "b": b})
        self.assertAlmostEqual(d["a"]["overlap"], 0.4)
        self.assertAlmostEqual(d["a"]["score"], 1.0)
        self.assertAlmostEqual(d["b"]["score"], 0.0)
        d = spatial.standardize({"a": a, "b": b}, min_reads=201)
        self.assertIsNone(d["a"]["score"])
        self.assertEqual(d["b"]["overlap"], 0.0)


class Assignment(unittest.TestCase):
    def test_interval_parser(self):
        cells = (b"True", b"-31.0", b"142") + (b"",) * 15
        self.assertEqual(archive.intervals(cells), [(-31, 142)])
        for malformed in (
            (b"", b"1", b"2"),
            (b"True", b"13", b"12"),
            (b"True", b"13.5", b"14"),
        ):
            with self.assertRaises(ValueError):
                archive.intervals(malformed + cells[3:])

    def test_inclusive_coordinates_and_orientation(self):
        pos = [
            (
                (k + 10,),
                (k, k + 21),
                (k - 4, k, k + 21, k + 27),
                (k - 3, k, k + 21, k + 24),
            )
            for k in (30, 70, 110)
        ]
        mask = archive.encode(pos, [(0, 26), (91, 127)])
        self.assertEqual(archive.decode((mask << 8) | 4), (4, 1, 3, 7, 3))

    def test_subsets_versus_closed_form(self):
        for n in range(2, 9):
            u = avail.enumerate_layouts(n)
            for blocked in range(1 << n):
                sites = [j for j in range(n) if not (1 << j) & blocked]
                m = len(sites)
                pairs = sum(b == a + 1 for a, b in zip(sites, sites[1:]))
                for k in range(m + 1):
                    indices = [
                        u.index[blocked, sum(1 << j for j in subset)]
                        for subset in combinations(sites, k)
                    ]
                    i = indices[0]
                    self.assertEqual(u.layouts[i], len(indices))
                    self.assertEqual(u.varying[i], len(set(u.observed[indices])) > 1)
                    expected = pairs * k * (k - 1) / (m * (m - 1)) if m >= 2 else 0.0
                    self.assertAlmostEqual(u.available[i], expected)

    def test_same_count_different_available_space(self):
        grid = avail.enumerate_layouts(5)
        h = np.zeros(3**5)
        h[grid.index[28, 3]] = 60  # only two available sites, both neighbors
        result = avail.metrics(h, grid)
        self.assertEqual(result["fixed_layout"], 1)
        self.assertEqual(result["forced_given_choice"], 1)
        self.assertEqual(result["share"], 1)
        self.assertAlmostEqual(result["uniform"], 0.4)
        self.assertAlmostEqual(result["remaining"], 0.0)
        self.assertEqual(grid.index[3, 3], -1)

    def test_available_subsets_have_separate_normalization(self):
        u = avail.enumerate_layouts(5)
        rng = np.random.default_rng(51)
        h = rng.integers(0, 100, len(u.count))
        for x in u.features.values():
            q, b, _ = spatial.fit_grouped(h, x, u.groups, u.member, 1.0)
            for j in np.unique(u.groups):
                selected = u.groups == j
                assert_allclose(
                    np.exp2(q[selected]), softmax(x[selected] @ b), atol=1e-10
                )

    def test_masks_match_tf_counts(self):
        data = avail.load()
        self.assertEqual(sum(int(n.sum()) for _, _, n in data.values()), 3404595)
        for item in data.values():
            self.assertGreater(avail.histogram(item, "flank").sum(), 0)


class Disjoint(unittest.TestCase):
    def test_missing_excluded_and_context_separate(self):
        x = np.zeros((3, 7, 4), dtype=np.uint8)
        x[0, 0, 1:3] = 1
        x[0, -1, 3] = 1
        x[1, 0, [0, 3]] = 1
        x[1, 2, 1] = 1
        x[2, 3, 0] = 2
        z = probe_source.codes(x)
        assert_allclose(z["both", "either"], [128 + 64, 64 * 128])
        assert_allclose(z["left", "both"], [64, 64 * 128 + 16])
        assert_allclose(z["right", "both"], [64, 64 * 128])
        with self.assertRaises(ValueError):
            probe_source.codes(x[:, :, 1:])

    def test_cyclic_shift_preserves_context_amount(self):
        a = probes.design(0)[0][0]
        b = probes.design(3)[0][0]
        # At the all-positive target every context bit is visible.
        assert_allclose(a[127::128, 7:].sum(1), b[127::128, 7:].sum(1))
        assert_allclose(a[:, :7], b[:, :7])
        self.assertGreater(abs(a - b).sum(), 0)

    def test_context_normalization(self):
        h = np.ones(16384)
        for v in probes.CONDITIONS:
            fitted, _ = probes.estimate(h, v)
            member = probes.design(0)[2]
            for row in fitted:
                assert_allclose(np.exp2(row) @ member, 1.0, atol=1e-10)
            assert_allclose(*fitted)

    def test_prevalence_bounds_show_missing_reads(self):
        h = np.zeros(16384)
        h[3] = 3
        h[5] = 5
        key = ("full", "spike", 2, 1, "ON", "both", "either")
        (r,) = probes.prevalence({key: (10, h)})
        self.assertEqual(r["observed"], 3 / 8)
        self.assertEqual(r["lo"], 0.3)
        self.assertEqual(r["hi"], 0.5)


if __name__ == "__main__":
    unittest.main()
