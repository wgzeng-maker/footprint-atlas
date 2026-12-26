"""Three-position tables against individual molecules and integer enumerations."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import factorial, prod
import unittest

import numpy as np
from footprint_atlas import triples as tr


def signature(row):
    return tuple(
        tuple(sorted((bits[i], bits[j]) for bits in row))
        for i, j in combinations(range(3), 2)
    )


def direct(x, idx, mode="ordinary"):
    c = Counter()
    for r in x:
        word = tuple(r[i] for i in idx)
        if min(word) == -1:
            continue
        group = 0
        if mode == "outside" and (
            max(r[: idx[0]], default=-1) < 0 or max(r[idx[-1] + 1 :], default=-1) < 0
        ):
            continue
        if mode == "matched":
            rest = [v for j, v in enumerate(r) if v >= 0 and j not in idx]
            if len(rest) < 10:
                continue
            group = min(4, 5 * sum(rest) // len(rest))
        c[group, tr.WORDS.index(word)] += 1
    a = np.array([[c[b, k] for k in range(8)] for b in range(5)])
    return a if mode == "matched" else a[0]


class TripleTest(unittest.TestCase):
    def test_chunks(self):
        for p in range(0, 23):
            for chunk in [1, 11, 49, 40000]:
                chunks = list(tr.indices(p, chunk))
                self.assertTrue(all(0 < x.shape[1] <= chunk for x in chunks))
                self.assertEqual(
                    [tuple(ijk) for a in chunks for ijk in a.T],
                    list(combinations(range(p), 3)),
                )

    def test_missingness_and_bins(self):
        rng = np.random.default_rng(113)
        for n in (1, 63, 64, 65, 133):
            x = rng.choice([-1, 0, 1], p=[0.16, 0.39, 0.45], size=(n, 17))
            x[0, :] = -1
            a, b, k = tr.binary(x), tr.exterior(x), tr.bins(x)
            ijk = np.array(
                [(0, 1, 2), (1, 2, 16), (2, 7, 15), (1, 4, 9), (4, 11, 13)]
            ).T
            for name, masks, match in (
                ("ordinary", a, None),
                ("matched", a, k),
                ("outside", b, None),
            ):
                counts = tr.cells(masks, ijk, match)
                expected = [direct(x.tolist(), idx, name) for idx in ijk.T]
                np.testing.assert_array_equal(counts, expected)
                target = tr.target(counts)
                self.assertEqual(target.y.shape, (5,))
                self.assertTrue(np.all(target.odd <= target.sets))
        x = np.array([[-1, 0, 1], [0, -1, 1], [0, 0, -1]])
        self.assertFalse(
            tr.target(tr.cells(tr.binary(x), np.array([[0], [1], [2]]))).keep(0)[0]
        )
        with self.assertRaises(ValueError):
            tr.binary(np.array([[1, 1, 2]]))

    def test_score_checks(self):
        grid = np.array(
            [
                [1, 1, 1, 1, 1, 1, 1, 1],
                [0, 1, 1, 0, 1, 0, 0, 1],
                [0, 0, 0, 0, 0, 0, 0, 0],
                [5, 7, 6, 8, 9, 4, 10, 3],
            ]
        )
        law = tr.conditional(grid)
        self.assertAlmostEqual(law.score[0], 0)
        self.assertAlmostEqual(law.score[1], 1)
        self.assertEqual(law.variance[2], 0)
        self.assertEqual(law.score[2], 0)
        inv = tr.conditional(grid[:, ::-1])
        np.testing.assert_allclose(inv.score, -law.score, atol=1e-12)
        np.testing.assert_allclose(
            tr.probability(grid), 1 - tr.probability(grid[:, ::-1])
        )
        np.testing.assert_array_equal(
            tr.target(grid).sets, [2, 1, 0, 5 * 8 * 4 * 10 + 7 * 6 * 9 * 3]
        )
        with self.assertRaises(ValueError):
            tr.at(grid[2], 1)
        with self.assertRaises(ValueError):
            tr.conditional(grid - 1)

    def test_every_small_conditional_law(self):
        for n in (4, 6, 8):
            options = {}
            samples = []
            for rows in combinations_with_replacement(tr.WORDS, n):
                counts = tuple(rows.count(w) for w in tr.WORDS)
                options.setdefault(signature(rows), []).append(counts)
                samples.append((counts, signature(rows)))
            law = tr.conditional(np.array([t for t, _ in samples]))
            for i, (v, k) in enumerate(samples):
                choices = options[k]
                w = [Fraction(1, prod(map(factorial, r))) for r in choices]
                mu = sum(x * r[7] for x, r in zip(w, choices, strict=True)) / sum(w)
                var = sum(
                    x * (r[7] - mu) ** 2 for x, r in zip(w, choices, strict=True)
                ) / sum(w)
                self.assertAlmostEqual(law.mean[i], float(mu), places=11)
                self.assertAlmostEqual(law.variance[i], float(var), places=11)
                self.assertEqual(law.lower[i], min(r[7] for r in choices))
                self.assertEqual(law.upper[i], max(r[7] for r in choices))
                if len(choices) > 1:
                    self.assertTrue(all(tuple(tr.at(v, r[7])) == r for r in choices))

    def test_four_reads_are_exactly_two_parities(self):
        flat = signature([tr.WORDS[i] for i in tr.EVEN])
        for rows in combinations_with_replacement(tr.WORDS, 4):
            counts = [rows.count(w) for w in tr.WORDS]
            a, b = tr.products(counts)
            self.assertEqual(a + b, int(signature(rows) == flat))
            self.assertEqual(
                b, int(sorted(tr.WORDS.index(r) for r in rows) == list(tr.ODD))
            )


if __name__ == "__main__":
    unittest.main()
