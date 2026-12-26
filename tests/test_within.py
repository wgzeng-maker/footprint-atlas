"""Check reweighting, event orientation and independent pilot ranking by direct enumeration."""

from itertools import permutations, product
import unittest
import numpy as np
from numpy.testing import assert_allclose

from footprint_atlas import within as w, mixture, reversal, pair_gap


def brute(a, b):
    keys = []
    for i, j in permutations(range(a.shape[1]), 2):
        dx = int(b[:, i].sum()) - int(a[:, i].sum())
        dy = int(b[:, j].sum()) - int(a[:, j].sum())
        if dx == 0 or dy == 0:
            continue
        u, v = int(dx > 0), int(dy < 0)
        x, y = (
            np.stack([r[:, i] == u, r[:, j] == v], axis=1).astype(int) for r in (a, b)
        )
        parts = [(c, g) for c in (x, y) for g in (0, 1)]
        if min(int((c[:, 0] == g).sum()) for c, g in parts) < 5:
            continue
        z = w.terms(w.counts(x), w.counts(y))
        if not (z["signs"] and z["feasible"]):
            continue
        p = []
        for delta in (y[:, 0] - x[:, 0], x[:, 1] - y[:, 1]):
            p.append(reversal.tail((delta > 0).sum(), (delta < 0).sum()))
        left = x[x[:, 0] == 1]
        right = x[x[:, 0] == 0]
        p.append(
            pair_gap.exact(
                len(left), int(left[:, 1].sum()), len(right), int(right[:, 1].sum())
            )
        )
        keys.append((max(p), i, j, u, v))
    if not keys:
        return None
    value, i, j, u, v = min(keys)
    return w.Lock(i, j, u, v, value, len(keys))


class Tests(unittest.TestCase):
    def test_select(self):
        rng = np.random.default_rng(42)
        for _ in range(50):
            a, b = rng.integers(0, 2, (2, 64, 13), dtype=np.uint8)
            self.assertEqual(brute(a, b), w.select(a, b))
        self.assertIsNone(w.select(a, a))
        with self.assertRaises(ValueError):
            w.select(a[:-1], b[:-1])

    def test_equivalence_to_fixed_response_bounds(self):
        for n in range(1, 8):
            # Input tables may leave either group absent.
            for a, b, u, v in product(range(n + 1), repeat=4):
                first = min(a, u)
                second = min(b, v)
                s = [n - a - u + first, u - first, a - first, first]
                t = [n - b - v + second, v - second, b - second, second]
                result = w.terms(s, t)
                groups = []
                for i in (0, 2):
                    x = sum(s[i : i + 2])
                    y = sum(t[i : i + 2])
                    groups.append(
                        (x, s[i + 1] / x if x else None, y, t[i + 1] / y if y else None)
                    )
                summary = mixture.compare(groups)
                self.assertEqual(bool(result["feasible"]), summary["compatible"])
                if result["composition"] is not None:
                    self.assertAlmostEqual(
                        result["composition"] + result["within"], (v - u) / n
                    )

    def test_different_in_one_group(self):
        a = [30, 10, 10, 50]
        b = [21, 7, 31, 41]
        r = w.terms(a, b)
        self.assertEqual(r["signs"], 1)
        self.assertAlmostEqual(r["before0"], r["after0"])
        self.assertGreater(r["composition"], 0)
        self.assertLess(r["within"], 0)
        self.assertEqual(w.terms([30, 20, 20, 30], [20, 30, 30, 20])["feasible"], 1)
        self.assertIsNone(w.terms([0, 0, 1, 1], [0, 1, 0, 1])["within"])

    def test_adjacent_blocks(self):
        rng = np.random.default_rng(418)
        x = rng.integers(0, 2, (128, 2))
        check = []
        for i in range(0, len(x), 32):
            check.append(
                np.mean(
                    [
                        (u[0] - v[0]) * (u[1] - v[1])
                        for u in x[i : i + 16]
                        for v in x[i + 16 : i + 32]
                    ]
                )
            )
        assert_allclose(w.association_blocks(x), check)

    def test_original_orientation(self):
        arr = np.array([[0, 1], [0, -1], [1, 0], [1, 0], [0, 0], [0, 1], [-1, -1]])
        p = w.Lock(0, 1, 0, 1, 0.1, 99)
        z = w.measured(arr, p)
        self.assertEqual(z["measured"], 7)
        self.assertEqual(z["complete"], 5)
        self.assertEqual(z["measured_q"], 1.0)
        self.assertLess(z["low"], z["high"])


if __name__ == "__main__":
    unittest.main()
