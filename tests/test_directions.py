"""Check implicit molecular comparisons against brute-force ground truth."""

from itertools import combinations, permutations, product
from math import comb
import unittest

import numpy as np
from numpy.testing import assert_allclose
from footprint_atlas import directions as d, reversal as r


def explicit(x):
    """Enumerate every parity, including the empty subset."""
    m, n, p = x.shape
    q = 2 / p
    profiles = []
    for view in d.VIEWS:
        features = []
        weights = []
        for size in range(p + 1):
            if (
                (view == "sites" and size != 1)
                or (view == "pairs" and size != 2)
                or (view == "higher" and size < 3)
            ):
                continue
            for part in combinations(range(p), size):
                if not part:
                    y = np.zeros((m, n))
                else:
                    y = x[:, :, part].sum(2) % 2
                features.append(y.reshape(m, -1, 16).mean(2).T)
                weights.append(q**size * (1 - q) ** (p - size))
        w = np.array(weights)
        a = np.stack(features, axis=2)
        profiles.append((a - a.mean(1, keepdims=True)) * np.sqrt(w / w.sum() / m))
    return profiles


def form(x):
    return np.einsum("aif,bjf->abij", x, x)


def brute(g, use):
    signal = []
    square = []
    product_trace = []
    for a, b in permutations(use, 2):
        signal.append(g[a, b].trace())
    for a, b, c, e in permutations(use, 4):
        square.append(g[a, b].trace() * g[c, e].trace())
        product_trace.append(np.trace(g[a, b] @ g[c, e]))
    return (
        np.mean(signal),
        np.mean(square),
        0.5 * (np.mean(square) - np.mean(product_trace)),
    )


class Moments(unittest.TestCase):
    def test_every_subset(self):
        rng = np.random.default_rng(519)
        for p in [3, 4, 5, 8]:
            x = rng.integers(0, 2, (5, 96, p), dtype=np.uint8)
            w = d.weights(p)
            check = []
            for size in range(p + 1):
                check.append(
                    comb(p, size) * (2 / p) ** size * (1 - 2 / p) ** (p - size)
                )
            assert_allclose(w, check[:3] + [sum(check[3:])])
            tables = d.products(x)
            for y, g in zip(explicit(x), tables, strict=True):
                assert_allclose(g, form(y), atol=3e-15)
            assert_allclose(
                tables[2],
                np.einsum("v,vabij->abij", w[1:], tables[[0, 1, 3]]),
                atol=3e-15,
            )

    def test_every_ordered_four(self):
        rng = np.random.default_rng(44)
        x = rng.integers(0, 2, (4, 96, 6), dtype=np.uint8)
        for g in d.products(x):
            res = d.estimates(g, {"complete": np.eye(4)})
            for omit in range(-1, len(g)):
                use = [i for i in range(len(g)) if i != omit]
                expected = brute(g, use)
                assert_allclose(
                    [res[k][omit + 1] for k in ["signal", "square", "area"]],
                    expected,
                    atol=1e-16,
                )
            assert_allclose(res["signal"], res["complete"], atol=1e-16)

    def test_invisible_to_all_pairs(self):
        patterns = np.array(list(product([0, 1], repeat=3)), np.uint8)
        even = patterns[patterns.sum(1) % 2 == 0]
        odd = 1 - even
        z = np.stack(
            [np.tile(even, (4, 1)), np.tile(odd, (4, 1)), np.tile(patterns, (2, 1))]
        )
        res = d.compare(np.tile(z, (1, 12, 1)))
        for view in ["sites", "pairs"]:
            assert_allclose(res[view]["signal"], 0, atol=1e-15)
        assert_allclose(res["higher"]["signal"], 1 / 6, atol=1e-15)
        assert_allclose(res["whole"]["signal"], 1 / 6 * (2 / 3) ** 3, atol=1e-15)
        assert_allclose(res["whole"]["one"], 0, atol=1e-15)
        assert_allclose(res["whole"]["own"], res["whole"]["signal"], atol=1e-15)

    def test_any_two_templates(self):
        rng = np.random.default_rng(729)
        # Mix empirical distributions each containing four very different molecules.
        a, b = rng.integers(0, 2, (2, 4, 7))
        x = np.stack([np.vstack([a] * i + [b] * (4 - i)) for i in range(5)])
        for view, res in d.compare(np.tile(x, (1, 12, 1))).items():
            self.assertTrue(np.all(res["signal"] > 1e-6), view)
            assert_allclose(res["one"], res["signal"], atol=1e-15)
            assert_allclose(res["area"], 0, atol=1e-14)
            assert_allclose(res["square"], res["signal"] ** 2, atol=1e-14)

    def test_perfect_two_axes(self):
        # Four deterministic versions, two independent genetic contrasts.
        x = np.array([[0, 0, 0], [1, 1, 0], [0, 0, 1], [1, 1, 1]])
        res = d.compare(np.repeat(x[:, None, :], 192, axis=1))["sites"]
        assert_allclose(res["signal"], 1 / 4)
        assert_allclose(res["one"] / res["signal"], 2 / 3)
        assert_allclose(res["two"], res["signal"])
        assert_allclose(res["area"] / res["square"], 2 / 9)
        self.assertAlmostEqual(d.residual_bounds(2 / 9, single_window=True)[1], 1 / 3)

    def test_residual_bounds(self):
        # The formula also covers pools with signal-squared weights.
        rng = np.random.default_rng(91)
        for rank in range(1, 15):
            vals = rng.exponential(1.0, (200, rank))
            s = vals.sum(1)
            rho = 0.5 * (1 - (vals**2).sum() / (s @ s))
            loss = 1 - s @ vals.max(1) / (s @ s)
            if rank == 1:
                rho = 0.0
            lo, hi = d.residual_bounds(rho)
            self.assertLessEqual(lo, loss + 1e-13)
            self.assertGreaterEqual(hi, loss - 1e-13)
        for bad in [None, -0.00001, 0.5, 1]:
            self.assertEqual(d.residual_bounds(bad), (None, None))

    def test_equal_eigenvalues(self):
        v = d.axes(np.diag([2, 1, 1, 0]))
        assert_allclose(v[0], v[1])
        assert_allclose(v[2], np.diag([1, 1, 1, 0]))

    def test_input(self):
        for shape in [(3, 191, 3), (3, 192, 2), (2, 192, 3)]:
            with self.assertRaises(ValueError):
                d.compare(np.ones(shape))
        x = np.zeros((4, 192, 4))
        x[0, -1, 1] = -1
        with self.assertRaises(ValueError):
            d.compare(x)


class Reversals(unittest.TestCase):
    def test_exact(self):
        self.assertEqual(r.tail(2, 1), 0.5)
        self.assertEqual(r.tail(0, 0), 1.0)
        self.assertEqual(r.tail(128, 0), 2.0**-128)
        self.assertEqual(r.block_p(np.ones(8)), 1 / 256)
        self.assertEqual(r.block_p([-1, 1, 1, 1]), 1.0)

    def test_opposite(self):
        x = np.array([[0, 0], [1, 1], [0, 1], [1, 0]], np.uint8)
        lock = r.select(np.repeat(x[:, None, :], 64, 1))
        self.assertEqual(
            (lock.left, lock.right, lock.together, lock.apart, lock.strength),
            (0, 1, (0, 1), (2, 3), 64),
        )
        rows = r.evaluate(lock, np.repeat(x[:, None, :], 128, 1))
        self.assertEqual(len(rows), 4)
        for row in rows:
            self.assertEqual(
                (
                    row["up"],
                    row["down"],
                    row["sign"] * int(row["second"] - row["first"]),
                ),
                (128, 0, 128),
            )
            self.assertEqual(row["row_p"], 2.0**-128)
        self.assertIsNone(r.select(np.repeat(x[:3, None, :], 64, 1)))
        # One inequality reversed in the check has to veto the entire claim.
        check = np.repeat(x[:, None, :], 128, 1)
        check[3, :, 1] = 1
        self.assertEqual(max(z["row_p"] for z in r.evaluate(lock, check)), 1.0)

    def test_every_contrast(self):
        rng = np.random.default_rng(251)
        for k in range(3, 9):
            x = rng.integers(0, 2, (k, 64, 5), dtype=np.uint8)
            lock = r.select(x)
            best = 0
            for i, j in combinations(range(5), 2):
                up = down = 0
                for a, b in permutations(range(k), 2):
                    da = x[b, :, i].astype(int) - x[a, :, i]
                    db = x[b, :, j].astype(int) - x[a, :, j]
                    if da.sum() <= 0 or db.sum() == 0:
                        continue

                    def score(z):
                        return -np.log2(r.tail((z > 0).sum(), (z < 0).sum()))

                    if db.sum() > 0:
                        up = max(up, min(score(da), score(db)))
                    else:
                        down = max(down, min(score(da), score(-db)))
                best = max(best, min(up, down))
            self.assertAlmostEqual(lock.strength if lock else 0.0, best)
