"""Check the two-site discrepancy against the general completion theorem."""

import unittest
from itertools import combinations, product
from math import comb
import numpy as np
from numpy.testing import assert_array_equal
from footprint_atlas import pair_gap as p, compatibility as comp


def hist(cell):
    count = [0] * 16
    for code, k in zip(p.CELLS, cell, strict=True):
        count[int(code)] = int(k)
    return count


class TestGap(unittest.TestCase):
    def test_measurement(self):
        x = np.array(list(product([0, 1, -1], repeat=4)))
        i, j = np.triu_indices(4, 1)
        for extra in range(0, 50, 7):
            y = np.vstack([x, x[:extra]])
            t = p.tables(y, (i, j))
            for k, (a, b) in enumerate(zip(i, j, strict=True)):
                flat = [(r[a] % 3, r[b] % 3) for r in y]
                self.assertEqual([flat.count(z) for z in p.PATTERNS], list(t[:, k]))

    def test_completion_formula(self):
        rng = np.random.default_rng(817)
        for _ in range(120):
            a, b = rng.integers(0, 28, (2, 9))
            b[4:] = 0
            result = p.gap(a, b)
            other = comp.limits(hist(a), hist(b))
            self.assertAlmostEqual(result["distance"], other["low"])
            self.assertAlmostEqual(
                result["separate"],
                max(other["flanks"][key] for key in ("left", "right")),
            )
            self.assertGreaterEqual(result["distance"], result["separate"])
            self.assertLessEqual(result["min_p"], 1.0)
        a = np.array([0, 0, 0, 0, 0, 0, 0, 0, 10])
        b = np.array([0, 10, 0, 0, 0, 0, 0, 0, 0])
        self.assertEqual(p.gap(a, b)["distance"], 0.0)
        self.assertEqual(p.gap(a, b)["min_p"], 1.0)

    def test_joint_beyond_sites(self):
        a = np.array([8, 0, 0, 8, 0, 0, 0, 0, 4])
        b = np.array([0, 10, 10, 0, 0, 0, 0, 0, 0])
        r = p.gap(a, b)
        self.assertEqual(r["distance"], 0.8)
        self.assertEqual(r["separate"], 0.0)
        self.assertEqual(r["event"], "00|11")
        m, n = p.discrepancy(a[:, None], b[:, None])
        self.assertEqual(n, 400)
        self.assertEqual(p.choose(m, np.ones(1, bool), "gain"), (0, 9))
        self.assertIsNone(p.choose(m, np.ones(1, bool), "site"))
        self.assertIsNone(p.choose(m, np.zeros(1, bool), "gain"))
        with self.assertRaises(ValueError):
            p.discrepancy(b[:, None], a[:, None])

    def test_fisher_by_enumeration(self):
        for n, m in product(range(1, 6), repeat=2):
            for a, b in product(range(n + 1), range(m + 1)):
                count = sum(
                    sum(j < a + b for j in ids) >= a
                    for ids in combinations(range(n + m), n)
                )
                self.assertEqual(p.exact(n, a, m, b), count / comb(n + m, n))

    def test_missing_is_not_a_negative(self):
        a = np.array([3, 2, 1, 0, 6, 0, 0, 0, 0])[:, None]
        b = np.array([6, 3, 2, 1, 0, 0, 0, 0, 0])[:, None]
        diff, denom = p.discrepancy(a, b)
        assert_array_equal(diff[[1, 3], 0], [-36, 24])
        self.assertEqual(denom, 144)


if __name__ == "__main__":
    unittest.main()
