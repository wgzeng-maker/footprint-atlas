"""Check finite-sample logic independently of the scientific examples."""

from itertools import product, combinations
from math import comb, log
import unittest

import numpy as np

import limits
import precision
from budget import rank
from pairs import (
    PRIMARY,
    Cut,
    cell_counts,
    labels,
    max_directional,
    retained,
    scan,
    splits,
    support,
    whole_rule,
)
from association import common_odds_test, fair_tail, odds_agreement, tables
from noise import counts


class PairTests(unittest.TestCase):
    def test_pair_counts_against_direct_enumeration(self):
        rng = np.random.default_rng(137)
        for m in (2, 3, 17):
            x, y = rng.integers(2, size=(2, 192, m), dtype=np.uint8)
            ij = np.triu_indices(m, 1)
            q = scan(x, y, ij)
            a, b, c, d, total = splits(x, y)
            np.testing.assert_array_equal(total.same, q.same)
            np.testing.assert_array_equal((a + d).same, q.same)
            np.testing.assert_array_equal(d.profile, b.delta + c.delta)
            stats = tables(x, ij)
            gains = []
            ranks = []
            for k, (i, j) in enumerate(combinations(range(m), 2)):
                ref, alt = [v[:, i] == v[:, j] for v in (x, y)]
                changes = int(alt.sum()) - int(ref.sum())
                self.assertEqual(q.same[k], changes)
                gains.extend(((alt & ~ref).sum(), (ref & ~alt).sum()))
                self.assertEqual(list(stats[k]), list(cell_counts(x, i, j)))
                diag = cell_counts(y, i, j) - cell_counts(x, i, j)
                direction = 1 if changes >= 0 else -1
                smallest = min(diag * np.array([1, -1, -1, 1]) * direction)
                self.assertEqual(q.surplus[k], 2 * smallest)
                rates = abs(q.delta[[i, j]])
                ranks.append(
                    (abs(changes) - rates.sum(), abs(changes), -rates.max(), -i, -j)
                )
            self.assertEqual(max_directional(x, y, ij), max(gains))
            self.assertEqual(q.best(), ranks.index(max(ranks)))

    def test_reversal_only_changes_the_sign(self):
        rng = np.random.default_rng(619)
        x, y = rng.integers(2, size=(2, 192, 15))
        for a, b in zip(splits(x, y), splits(y, x), strict=True):
            self.assertEqual(a.best(), b.best())
            np.testing.assert_array_equal(a.same, -b.same)
            np.testing.assert_array_equal(a.hits(False), -b.hits(False))

    def test_identical_absolute_counts_hide_change(self):
        x = np.tile([[0, 0], [1, 1]], (96, 1))
        y = np.tile([[0, 1], [1, 0]], (96, 1))
        for q in splits(x, y):
            self.assertTrue(q.quiet)
            self.assertEqual(q.hits()[0], -1)
            self.assertEqual(q.same[0], -q.n)
            self.assertEqual(q.surplus[0], q.n)

    def test_parity_invisible_to_all_pairs(self):
        x = np.tile([[0, 0, 0], [0, 1, 1], [1, 0, 1], [1, 1, 0]], (48, 1))
        y = 1 - x
        q = splits(x, y)[-1]
        self.assertTrue(q.quiet)
        self.assertFalse(q.same.any())
        pred = whole_rule(x, y)
        self.assertTrue(pred(y[64:]).all())
        self.assertFalse(pred(x[64:]).any())
        # A tie in the empirical training distributions predicts reference.
        self.assertFalse(whole_rule(x, x[::-1])(y).any())

    def test_agreement_can_move_at_fixed_odds(self):
        def expand(frequencies):
            return np.repeat(
                np.array(list(product(range(2), repeat=2))), frequencies, axis=0
            )

        x = expand([10, 40, 10, 40])
        y = expand([4, 16, 16, 64])
        q = scan(x, y, np.triu_indices(2, 1))
        self.assertEqual(q.same[0], 18)
        self.assertLess(q.surplus[0], 0)
        self.assertFalse(q.hits(False).any())

    def test_guard_tracks_both_edits(self):
        p = np.array([512, 513, 523, 524, 544, 545, 555, 556])
        mask = retained(p, "A518T+C550G", 5)
        self.assertEqual(list(p[mask]), [512, 524, 544, 556])
        self.assertTrue(retained(p, "A518T", -1).all())

    def test_unknown_group_membership_is_exact(self):
        for percent in (35, 50, 65):
            rule = Cut("example", 5, 64, percent)
            raw = np.array(list(product((-1, 0, 1), repeat=4)))
            coords = np.array([512, 518, 523, 575])
            centers, bins = labels(coords, raw, rule)
            self.assertEqual(list(centers), [512])
            for vals, val in zip(raw, bins[:, 0], strict=True):
                outcomes = set()
                for bits in product((0, 1), repeat=int((vals < 0).sum())):
                    fill = vals.copy()
                    fill[vals < 0] = bits
                    outcomes.add(int(100 * fill.sum() >= percent * 4))
                self.assertEqual(
                    val, next(iter(outcomes)) if len(outcomes) == 1 else -1
                )
        self.assertEqual(labels(coords[:2], raw[:, :2], rule)[1].shape, (81, 0))
        self.assertIs(labels(coords, raw, PRIMARY)[1], raw)

    def test_read_support_extremes(self):
        raw = np.array([[0, 0], [-1, 1], [0, 1], [-1, -1]])
        r = support(raw, 0, 1)
        self.assertEqual((r["complete"], r["same"]), (2, 1))
        self.assertEqual((r["lower"], r["upper"]), (0.25, 0.75))
        none = support(np.array([[-1, -1]]), 0, 1)
        self.assertEqual((none["lower"], none["upper"]), (0, 1))

    def test_sign_stress_against_naive_swaps(self):
        rng = np.random.default_rng(60)
        x, y = rng.integers(2, size=(2, 128, 8))
        signs = rng.choice([-1, 1], size=(12, 128))
        expected = []
        for s in signs:
            ref = np.where(s[:, None] > 0, x, y)
            alt = np.where(s[:, None] > 0, y, x)
            a, b = [
                scan(u, v, np.triu_indices(8, 1))
                for u, v in zip(np.split(ref, 2), np.split(alt, 2), strict=True)
            ]
            strength = np.where(
                a.same * b.same > 0, np.minimum(abs(a.same), abs(b.same)), 0
            )
            either = strength >= 7
            two = either & a.endpoints & b.endpoints
            nobs = [int(z.sum()) for z in (either, two, two & a.quiet & b.quiet)]
            expected.append(
                [int(n > 0) for n in nobs]
                + nobs
                + [strength.max() if strength.max() >= 7 else 0]
            )
        actual = counts(x, y, signs)
        actual[actual[:, -1] < 7, -1] = 0
        np.testing.assert_array_equal(actual, expected)


class InferenceTests(unittest.TestCase):
    def test_one_sided_binomial_limits(self):
        for n in (8, 32, 64, 128, 192):
            for a in (0.05, 0.0001):
                for k in range(n):
                    p = limits.upper(n, k, a)
                    cdf = sum(
                        comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(k + 1)
                    )
                    self.assertAlmostEqual(cdf, a, places=11)
                self.assertEqual(limits.lower(n, 0, a), 0)
                self.assertEqual(limits.upper(n, n, a), 1)
        with self.assertRaises(ValueError):
            limits.upper(0, 0, 0.1)
        with self.assertRaises(ValueError):
            limits.contrast_lower(5, 2, 4, 0.05)

    def test_paired_coverage_on_small_tables(self):
        n = 16
        for gain, loss in ((0.2, 0.4), (0.5, 0.5), (0.9, 0.02), (0, 0.2)):
            fail = 0
            for g in range(n + 1):
                for h in range(n + 1 - g):
                    if limits.contrast_lower(n, g, h, 0.05) > gain - loss:
                        fail += (
                            comb(n, g)
                            * comb(n - g, h)
                            * gain**g
                            * loss**h
                            * (1 - gain - loss) ** (n - g - h)
                        )
            self.assertLessEqual(fail, 0.05)

    def test_upper_maximum_is_over_sites(self):
        d = np.array([[1, 0, 0], [-1, 0, 0], [1, -1, 0]])
        bounds = [-limits.signed_lower(sign * q, 0.05) for q in d.T for sign in (1, -1)]
        self.assertEqual(limits.profile_upper(d, 0.05), max(bounds))
        self.assertEqual(
            precision.feasibility(128, 0.05),
            dict(min_gains=25, per_site_max=2, impossible=1),
        )
        self.assertEqual(precision.feasibility(128, 0.05 / 790)["per_site_max"], -1)

    def test_simple_mixture_enumeration(self):
        n = 5
        truth, null, ratio = precision.law(n, 0.2)
        for k in range(n + 1):
            for g in range(k + 1):
                index = k * (k + 1) // 2 + g
                base = comb(n, k) * comb(k, g) * 0.9 ** (n - k)
                self.assertAlmostEqual(truth[index], base * 0.05**k)
                self.assertAlmostEqual(
                    null[index],
                    base
                    * (0.075**g * 0.025 ** (k - g) + 0.025**g * 0.075 ** (k - g))
                    / 2,
                )
                self.assertAlmostEqual(ratio[index], log(null[index] / truth[index]))
        self.assertAlmostEqual(precision.ceiling(128, 0.2, 0.05), 0.31141, places=5)
        self.assertAlmostEqual(precision.ceiling(1, 0.2, 0.05), 0.05)

    def test_fixed_odds_has_the_correct_margins(self):
        a = np.array([[1, 5, 9, 1], [3, 3, 3, 7], [16, 0, 0, 0]])
        b = np.array([[0, 1, 8, 7], [8, 1, 2, 5], [0, 16, 0, 0]])
        result = odds_agreement(a, b)

        def recover(x, agreement):
            i, j = (x[2] + x[3] + 1) / 18, (x[1] + x[3] + 1) / 18
            k = (agreement - 1 + i + j) / 2
            return np.array([1 - i - j + k, j - k, i - k, k])

        def ratio(x):
            return x[0] * x[3] / (x[1] * x[2])

        for k, (ref, alt) in enumerate(zip(a, b, strict=True)):
            expected = (ref + 0.5) / 18
            fixed = recover(alt, result["reference"][k])
            self.assertAlmostEqual(ratio(fixed), ratio(expected))
            pooled = recover(alt, result["shared"][k])
            ori = (ref + alt + 1) / 18 - pooled
            self.assertAlmostEqual(ratio(pooled), ratio(ori))
            np.testing.assert_allclose(
                recover(alt, result["direct"][k]), (alt + 0.5) / 18
            )
            self.assertTrue((pooled > 0).all())
        self.assertEqual(fair_tail(0, 0), 1)
        self.assertEqual(fair_tail(6, 0), 1 / 64)

    def test_conditional_law(self):
        self.assertEqual(common_odds_test([5, 0, 0, 0], [0, 2, 0, 0]), 1.0)
        # Pooled count two per cell, edited margins two. Weights 1,16,1.
        self.assertAlmostEqual(common_odds_test([2, 0, 0, 2], [0, 2, 2, 0]), 2 / 18)
        self.assertEqual(common_odds_test([1, 1, 1, 1], [1, 1, 1, 1]), 1.0)

    def test_tie_envelope(self):
        sample = [
            dict(edit=f"X0{i}", target=int(i % 2 == 0), classifier=0, deep=0, peak=d)
            for i, d in enumerate([2, 1, 1, 1, 0])
        ]
        result = rank(sample, "peak", 2)
        self.assertEqual(
            (result["target"], result["min_hits"], result["max_hits"]), (1, 1, 2)
        )
        self.assertAlmostEqual(rank(sample, "random", 2)["target"], 1.2)
