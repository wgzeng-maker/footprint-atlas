"""Finite examples with known answers, independently of the mouse outcomes."""

import itertools
from fractions import Fraction
from math import comb, log
from types import SimpleNamespace
import unittest

import numpy as np

import conditional as c
import coordination
import screen
import arrangement as a
import challenge as h


def brute_laws(b6, cast):
    """Assign right calls to labeled rows with left calls fixed."""
    collections = []
    for oo, op, po, pp in [b6, cast]:
        n = oo + op + po + pp
        collections.append(
            [
                sum(i < po + pp for i in order)
                for order in itertools.combinations(range(n), op + pp)
            ]
        )
    jointly = list(itertools.product(*collections))
    all_pp = [x + y for x, y in jointly]
    same = [y for x, y in jointly if x + y == b6[3] + cast[3]]
    return same, all_pp


class ExactTests(unittest.TestCase):
    def test_small_conditional_and_independent(self):
        examples = [t for t in itertools.product(range(4), repeat=4) if sum(t) <= 4]
        for b6, cast in itertools.product(examples, repeat=2):
            diff, pooled = brute_laws(b6, cast)
            for outcomes, test, t in [
                (diff, c.condition(b6, cast), cast[3]),
                (pooled, coordination.association(b6, cast), cast[3] + b6[3]),
            ]:
                self.assertEqual(test.low, min(outcomes))
                self.assertEqual(test.expected, Fraction(sum(outcomes), len(outcomes)))
                for d in [-1, 1]:
                    count = sum(d * x >= d * t for x in outcomes)
                    self.assertEqual(test.tail(d), Fraction(count, len(outcomes)))

    def test_resists_marginal_shift(self):
        # Both alleles have independent calls. Their two rates differ greatly.
        wt = (16, 4, 4, 1)
        other = (1, 4, 4, 16)
        self.assertEqual(c.condition(wt, other).direction, 0)
        co = coordination.association(wt, other)
        self.assertEqual(co.direction, 0)
        pooled = tuple(i + j for i, j in zip(wt, other))
        self.assertEqual(coordination.independent(pooled).direction, 1)

    def test_true_change_and_wrong_sign(self):
        a = (0, 20, 20, 0)
        b = (20, 0, 0, 20)
        t = c.condition(a, b)
        back = c.condition(b, a)
        self.assertLess(c.repeated(t, t), Fraction(1, 10**12))
        self.assertEqual(c.repeated(t, back), 1)
        self.assertEqual(t.tail(1), back.tail(-1))
        self.assertEqual(t.direction, 1)
        self.assertEqual(t.excess, -back.excess)
        self.assertEqual(c.repeated(t, t), c.repeated(t, t, best=True))

    def test_unequal_depth_permutations(self):
        a, b = (4, 2, 3, 2), (7, 3, 2, 11)
        original = c.condition(a, b)
        for ix, sign in [((0, 2, 1, 3), 1), ((3, 2, 1, 0), 1), ((1, 0, 3, 2), -1)]:
            other = c.condition(tuple(a[j] for j in ix), tuple(b[j] for j in ix))
            self.assertEqual(original.tail(1), other.tail(sign))
            self.assertEqual(original.excess, sign * other.excess)

    def test_resolution_is_attainable(self):
        x, y = (
            c.condition((2, 3, 1, 2), (1, 4, 4, 5)),
            c.condition((1, 1, 4, 2), (4, 0, 1, 3)),
        )
        best = min(
            c.repeated(c.Test(x.low, x.coefficient, i), c.Test(y.low, y.coefficient, j))
            for i in range(len(x.coefficient))
            for j in range(len(y.coefficient))
        )
        self.assertEqual(best, c.repeated(x, y, True))

    def test_convolution(self):
        choices = [
            (c.Test(3, (1, 2, 3), 2), -1),
            (c.Test(0, (1, 3), 1), 1),
            (c.Test(5, (1,), 0), 1),
        ]
        t = c.combine(choices)
        brute = [(2 - i) + j for i in [0, 1, 1, 2, 2, 2] for j in [0, 1, 1, 1]]
        self.assertEqual(t.tail(1), Fraction(sum(v >= 1 for v in brute), len(brute)))
        self.assertEqual(t.coefficient, tuple(brute.count(i) for i in range(4)))
        for alpha in (Fraction(1, 20), Fraction(1, 2)):
            cutoff = c.critical(t, alpha)
            self.assertLessEqual(c.detection(t, 1, alpha), alpha)
            self.assertGreater(
                Fraction(sum(v >= cutoff - 1 for v in brute), len(brute)), alpha
            )
            self.assertGreaterEqual(c.detection(t, 4, alpha), c.detection(t, 2, alpha))

    def test_no_information(self):
        test = c.condition((0, 0, 0, 5), (0, 1, 0, 9))
        self.assertFalse(test.variable)
        self.assertEqual(c.repeated(test, test), 1)
        self.assertEqual(c.combine([]).tail(1), 1)
        self.assertEqual(c.detection(test, 1000), 0)
        self.assertIsNone(screen.choose([screen.Choice(0, 1, test)]))
        for bad in [(), (1, 1, 1, -1), (0, 0, 0, True)]:
            with self.assertRaises(ValueError):
                c.condition(bad, (0, 0, 0, 1))
        with self.assertRaises(ValueError):
            c.detection(test, 0)

    def test_tie_break_ignores_validation(self):
        positive = c.Test(1, (1, 3, 1), 2)
        options = [screen.Choice(i, j, positive) for i, j in [(7, 9), (3, 5), (3, 4)]]
        for perm in itertools.permutations(options):
            self.assertEqual(screen.choose(perm), options[-1])

    def test_molecule_missingness(self):
        sites = [SimpleNamespace(shared=True) for _ in range(3)]
        fragments = [
            SimpleNamespace(lib=lib, version=v, tight=tight, calls=s)
            for lib, v, tight, s in [
                (0, 0, True, "oPP"),
                (0, 1, True, "P?P"),
                (0, 1, False, "~~P"),
                (1, 0, False, "oo~"),
                (2, 1, True, "PPP"),
            ]
        ]
        w = SimpleNamespace(sites=sites, fragments=fragments)
        _, counts, total = screen.count_pairs(w, screen.Spec("unit"))
        self.assertEqual(total, 4)
        self.assertEqual(sum(map(sum, counts.values())), 5)
        self.assertEqual(counts[0, 2][7], 1)
        self.assertEqual(sum(counts[0, 1][4:8]), 0)
        _, counts, total = screen.count_pairs(w, screen.Spec("unit", tight=True))
        self.assertEqual((total, sum(map(sum, counts.values()))), (2, 4))


class ShapeTests(unittest.TestCase):
    @staticmethod
    def enumerate(ids):
        target = np.array([a.WORDS[i] for i in ids]).sum(axis=0)
        for alt in itertools.product(*(a.BY_ROW[i.bit_count()] for i in ids)):
            if np.array_equal(h.BITS[list(alt)].sum(axis=0), target):
                yield list(alt)

    def test_partition_function_and_copies(self):
        w = np.random.default_rng(21).uniform(0.01, 2, (4, 16))
        for ids in (
            [1, 12, 12],
            [12, 3, 6, 13],
            [15, 12, 9, 0],
            [1, 2, 4],
            [10, 4, 7, 2],
        ):
            alt = list(self.enumerate(ids))
            n, actual = a.conditional_score(ids, w)
            z = sum(w[:, paths].prod(axis=1) for paths in alt)
            expected = np.log(w[:, ids].prod(axis=1) / z)
            self.assertEqual(n, len(alt))
            self.assertEqual(
                a.same_histogram_copies(ids),
                sum(sorted(ids) == sorted(row) for row in alt),
            )
            np.testing.assert_allclose(actual, expected, atol=1e-13)

    def test_permutations_are_not_alternatives(self):
        ids = [1, 2, 4, 8]
        n, p = a.conditional_score(ids, np.arange(1, 17))
        self.assertEqual(n, a.same_histogram_copies(ids))
        self.assertEqual(n, 24)
        self.assertAlmostEqual(p[0], -log(n))

    def test_invariance(self):
        ids = [3, 0, 6, 8, 14, 15, 10]
        w = np.random.default_rng(5).uniform(0.01, 1, 16)
        n, s = a.conditional_score(ids, w)
        tilted = w * np.exp(
            h.BITS @ np.array([1.3, -2.1, 3, -0.2]) + h.BITS.sum(axis=1) ** 2 * 0.17
        )
        for rows, values in [
            (ids[::-1], w),
            ([15 - i for i in ids], w[::-1]),
            (ids, tilted),
            (ids, w * 8),
        ]:
            m, z = a.conditional_score(rows, values)
            self.assertEqual(n, m)
            np.testing.assert_allclose(s, z, atol=1e-12)

    def test_count_boundaries(self):
        self.assertEqual(a.conditional_score([], np.ones(16))[0], 1)
        self.assertEqual(a.conditional_score([0, 15] * 5, np.ones(16))[0], 1)
        for words, probs in [
            ([23], np.ones(16)),
            ([1], np.zeros(16)),
            ([1], np.ones(15)),
        ]:
            with self.assertRaises(ValueError):
                a.conditional_score(words, probs)
        with self.assertRaises(ValueError):
            a.arrangements((2, 0), (2, 0, 0, 0), np.ones((1, 16)))

    def test_spatial_positive(self):
        p = a.spatial([0, 1, 51, 52], 20)
        n, z = a.conditional_score([12, 3], [p, np.ones(16)])
        self.assertEqual(n, comb(4, 2))
        self.assertGreater(z[0], z[1])
        for width in a.LENGTHS:
            j = h.GRID.index((width, 0.5, 0.0))
            np.testing.assert_allclose(
                h.distance_grid([1, 11, 31, 41])[j], a.spatial([1, 11, 31, 41], width)
            )
        self.assertTrue(np.allclose(h.six_distances([0, 7, 20, 40]).sum(axis=1), 1))

    def test_lower_orders_and_parity(self):
        p = a.spatial([0, 4, 13, 19], 40)
        chain, full = h.reduced(p)
        np.testing.assert_allclose(chain, p, atol=1e-11)
        np.testing.assert_allclose(full, p, atol=1e-10)
        parity = (1 + 0.92 * (-1) ** h.BITS.sum(axis=1)) / 16
        chain, full = h.reduced(parity)
        np.testing.assert_allclose(chain, np.ones(16) / 16)
        np.testing.assert_allclose(full, np.ones(16) / 16)
        _, s = a.conditional_score([12, 3, 8, 14], np.stack([parity, full]))
        # Four-site parity is a function of the fixed row sum. Its
        # contribution is completely removed by that conditioning.
        self.assertAlmostEqual(s[0], s[1])
        triple = (1 + 0.92 * (-1) ** h.BITS[:, :3].sum(axis=1)) / 16
        pair_model = h.reduced(triple)[1]
        np.testing.assert_allclose(pair_model, np.ones(16) / 16)
        _, t = a.conditional_score([12, 3, 8, 14], np.stack([triple, pair_model]))
        self.assertGreater(abs(t[0] - t[1]), 0.05)
