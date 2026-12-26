"""Independent checks of selected triple counts and allowable rearrangements."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb
import unittest

import numpy as np
from footprint_atlas import triples as tr, triple_change as change


def feasible_groups(rows, i):
    ids = np.argwhere(rows < 0)
    answers = []
    sizes = []
    for values in product(range(2), repeat=len(ids)):
        a = rows.copy()
        for (j, k), v in zip(ids, values, strict=True):
            a[j, k] = v
        z = a[(2 * a[:, 0] + a[:, 2]) == i, 1]
        sizes.append(len(z))
        if len(z):
            answers.append(float(z.mean()))
    return (
        min(sizes),
        max(sizes),
        min(answers, default=None),
        max(answers, default=None),
    )


def table(rows):
    return [sum(tuple(t) == v for t in rows) for v in tr.WORDS]


def signatures(v):
    return tuple(
        tuple(
            sum(v[k] for k, w in enumerate(tr.WORDS) if (w[i], w[j]) == pair)
            for pair in product(range(2), repeat=2)
        )
        for i, j in combinations(range(3), 2)
    )


class TestChange(unittest.TestCase):
    def test_words_by_seed(self):
        draws = np.random.default_rng(2004).integers(2, size=(192, 9))
        ijk = next(tr.indices(9))
        v = change.block_cells(tr.binary(draws), ijk)
        self.assertEqual(v.shape, (3, 4, 8, 84))
        for h in [0, 4, 39, 83]:
            for u in range(3):
                for j in range(4):
                    target = table(
                        draws[u * 64 + j * 16 : u * 64 + (j + 1) * 16][:, ijk[:, h]]
                    )
                    np.testing.assert_array_equal(v[u, j, :, h], target)
                score = change.allocations(v[u])
                for digit, words in enumerate((tr.EVEN, tr.ODD)):
                    n = sum(
                        np.prod([v[u, j, t, h] for j, t in enumerate(order)])
                        for order in permutations(words)
                    )
                    self.assertEqual(n, score[digit, h])

    def test_exact_conditional_test(self):
        original = [16, 0, 0, 16, 0, 16, 16, 0]
        edited = original[::-1]
        tail, attainable, n = change.conditional_tail(original, edited, 1)
        self.assertEqual(tail, Fraction(1, sum(comb(16, k) ** 8 for k in range(17))))
        self.assertEqual(tail, attainable)
        self.assertEqual(n, 17)
        self.assertEqual(change.conditional_tail(edited, original, -1)[0], tail)
        fixed = [64] + [0] * 7
        self.assertEqual(change.conditional_tail(fixed, original, 1), (1, 1, 1))
        for counts in (original, edited, [8] * 8, [2, 4, 5, 9, 10, 9, 19, 6]):
            z = change.support(counts)
            self.assertIn(0, z)
            for d in z:
                a = tr.at(counts, counts[7] + d)
                self.assertEqual(signatures(counts), signatures(a))

    def test_changes_and_reversal(self):
        a = [[13, 3, 3, 13, 3, 13, 13, 3]] * 3
        b = [r[::-1] for r in a]
        p = change.compare(a, b)
        self.assertTrue(p["repeat"])
        self.assertEqual(p["direction"], 1)
        self.assertLess(p["bound"], 0.05 / 742)
        self.assertEqual(signatures(a[1]), signatures(b[1]))
        self.assertEqual(change.compare(a, a)["direction"], 0)
        self.assertIsNone(change.compare(a, a)["bound"])
        self.assertFalse(change.compare(a, [b[0], b[1], a[2]])["repeat"])
        self.assertEqual(change.compare(b, a)["bound"], p["bound"])
        np.testing.assert_allclose(p["rank"], -np.array(change.compare(b, a)["rank"]))
        self.assertEqual(p["groups_before"][3], dict(n=32, marked=6, low=0, high=32))
        wrong = [[3, 2, 1]]
        with self.assertRaises(ValueError):
            change.compare(a, wrong)

    def test_cross_seeds(self):
        w = np.array([[[1, 2], [3, 4]], [[5, 6], [7, 8]]])
        e = np.array([[[3, 2], [7, 5]], [[11, 3], [1, 6]]])
        pos, neg = change.outcome(w, e)
        np.testing.assert_array_equal(pos, [1 * 1 + 5 * 7, 2 * 6 + 6 * 5])
        np.testing.assert_array_equal(neg, [3 * 11 + 7 * 3, 4 * 3 + 8 * 2])
        np.testing.assert_array_equal(change.outcome(e, w)[0], neg)

    def test_missing_group_bounds(self):
        rng = np.random.default_rng(881)
        for _ in range(80):
            x = rng.integers(-1, 2, size=(4, 3))
            s = change.observed(x)
            self.assertEqual(sum(s["table"]), 4)
            self.assertEqual(s["complete"], sum(-1 not in t for t in x))
            for i, d in enumerate(s["groups"]):
                a, b, lo, hi = feasible_groups(x, i)
                self.assertEqual((a, b), (d["minimum"], d["maximum"]))
                self.assertAlmostEqual(d["low"], lo)
                self.assertAlmostEqual(d["high"], hi)

    def test_raw_ratio_recovers_odd_contrast(self):
        rng = np.random.default_rng(105)
        wt = rng.multinomial(64, np.ones(8) / 8, 24).T
        alt = rng.multinomial(64, np.ones(8) / 8, 24).T
        z, q, d = change.contrast(wt, alt)
        we, wo = tr.products(wt.T + 0.5)
        ae, ao = tr.products(alt.T + 0.5)
        np.testing.assert_allclose(q, (we * ao - wo * ae) / (we * ao + wo * ae))
        self.assertTrue(np.array_equal(np.sign(q), np.sign(z)))
        np.testing.assert_allclose(d, np.log(we * ao / (wo * ae)))
        for v in (wt, alt):
            np.testing.assert_array_equal(change.counts_of_four(v), tr.products(v.T))


if __name__ == "__main__":
    unittest.main()
