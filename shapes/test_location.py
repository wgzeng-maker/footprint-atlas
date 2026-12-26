"""Checks of base-level exclusion, response geometry and later transfer."""

import unittest
import numpy as np
from numpy.testing import assert_allclose
from footprint_atlas import directions as d, stretch as st
from . import location as loc


class Location(unittest.TestCase):
    def setUp(self):
        self.base = np.array([2, 2, 3, 4, 7, 8, 8, 9])
        self.side = (self.base > 5).astype(int)
        self.change = np.array(["AT", "AC", "AT", "GC", "AG", "CG", "GA", "AT"])

    def test_balanced_weights(self):
        w = st.balance(self.base, self.side)
        for i in np.unique(self.base):
            self.assertAlmostEqual(w[self.base == i].sum(), 1 / 6)
        self.assertAlmostEqual(w.sum(), 1)
        self.assertAlmostEqual(w[0], 1 / 12)
        with self.assertRaises(ValueError):
            st.balance(self.base, self.side + 1)

    def test_right_and_left_orthogonal(self):
        x = np.zeros((9, 192, 5), int)
        x[1:, :, 0] = (self.side == 0)[:, None]
        x[1:, :, 4] = (self.side == 1)[:, None]
        m = st.moments(d.raw_products(x)[0])
        actual = st.learn(m, self.base, self.side, self.change)
        for k in ["early_half", "late_half", "correct"]:
            assert_allclose(actual[k], 1.0)
        for k in ["signal", "same", "both"]:
            assert_allclose(actual[k], 0.2)
        for k in ["other", "pooled"]:
            assert_allclose(actual[k], 0, atol=1e-14)
        assert_allclose(actual["magnitude"], 0.5)
        # Reversing direction changes neither the assigned class nor magnitude.
        m.cross[:, :, -1] *= -1
        after = st.learn(m, self.base, self.side, self.change)
        for key in after:
            assert_allclose(actual[key], after[key])

    def test_response_versus_explicit_svd(self):
        x = np.random.default_rng(1471).integers(0, 2, (9, 192, 12), dtype=np.uint8)
        pilot = x[:, :64].mean(1)
        a = (pilot[1:] - pilot[0]) / np.sqrt(12)
        check = x[:, 64:].reshape(9, 8, 16, 12).mean(2)
        b = (check[1:] - check[0]) / np.sqrt(12)
        m = st.moments(d.raw_products(x)[0])
        assert_allclose(m.gram, a @ a.T, atol=1e-14)
        act = st.learn(m, self.base, self.side, self.change)
        for z, pos in enumerate(self.base):
            for name, s, k in [
                ("pooled", None, 1),
                ("both", None, 2),
                ("same", self.side[z], 1),
                ("other", 1 - self.side[z], 1),
            ]:
                use = self.base != pos
                if s is not None:
                    use &= self.side == s
                weights = st.balance(self.base[use], self.side[use])
                _, _, v = np.linalg.svd(
                    a[use] * np.sqrt(weights[:, None]), full_matrices=False
                )
                y = b[z] @ v[:k].T
                expected = sum(y[i] @ y[j] for i in range(8) for j in range(i)) / 28
                self.assertAlmostEqual(act[name][z], expected)

    def test_held_pilot_does_not_leak(self):
        x = np.random.default_rng(187).integers(0, 2, (9, 192, 7), dtype=np.uint8)

        def compute():
            return st.learn(
                st.moments(d.raw_products(x)[2]), self.base, self.side, self.change
            )

        before = compute()
        x[1:3, :64] = 1
        after = compute()
        for key in before:
            assert_allclose(before[key][:2], after[key][:2], atol=1e-14)
        self.assertFalse(np.allclose(before["same"][2:], after["same"][2:]))

    def test_cross_tables_without_padding(self):
        x = np.random.default_rng(213).integers(0, 2, (6, 192, 8), dtype=np.uint8)
        indices = [0, 2, 4]
        cross = loc.cross_grams(x[:, :64], x[indices, 64:])
        for q, g in zip(cross, d.raw_products(x), strict=True):
            assert_allclose(st.moments(g).cross[:, :, [1, 3]], q, atol=1e-14)
        z = d.responses(d.raw_products(x[[0, 2]]))
        self.assertEqual(z.shape, (4, 12, 12, 1, 1))

    def test_sparse_enumeration(self):
        x = np.random.default_rng(319).integers(0, 2, (6, 192, 8), dtype=np.uint8)
        sides = np.array([0, 0, 0, 1, 1])
        sub = list(st.subsamples(d.raw_products(x), sides))
        for i, f in enumerate(d.VIEWS):
            details = [t for t in sub if t["view"] == f]
            self.assertEqual([q["triples"] for q in details], [10, 4, 6])
            values = [
                d.compare(x[[0, j, k]])[f]
                for j in range(1, len(x))
                for k in range(j + 1, len(x))
            ]
            for key in ["signal", "one"]:
                self.assertAlmostEqual(
                    details[0][key], np.mean([t[key][0] for t in values]) * 1e4
                )

    def test_magnitude_controls(self):
        y = np.array([0.0, 2.0, 3.0, 5.0])
        p = np.array([0, 0, 1, 1])
        w = np.ones(4) / 4
        assert_allclose(st.threshold(y, p, w, y), p)
        assert_allclose(st.threshold(y, 1 - p, w, y), 1 - p)
        assert_allclose(st.threshold(y * 0, p, w, y), 0.5)

    def test_extra_counts(self):
        boundaries, retained = loc.intervals()
        self.assertEqual(boundaries["R01"], [913, 931, 967, 977])
        self.assertEqual(sum(map(len, retained.values())), 439)


if __name__ == "__main__":
    unittest.main()
