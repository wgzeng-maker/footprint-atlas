"""Offline tests for matched reads, scoring, masks and data selection."""

import itertools
import math
import unittest

import numpy as np

from allocation import allocation, compare_rows, profile
from benchmark import aggregate, pairs, spatial
from cohort import choose, isolate
from extract import agreement
from forecast import encode, sequences, SIDE, D
from panel import select


def exhaustive(y, weights):
    subsets = list(itertools.combinations(range(len(y)), int(y.sum())))
    x = np.array([[int(i in s) for i in range(len(y))] for s in subsets])
    z = weights @ x.T
    logp = z - np.logaddexp.reduce(z, axis=1)[:, None]
    index = np.flatnonzero((x == y).all(axis=1))[0]
    kl = np.exp(logp[0]) @ (logp[0] - logp[1])
    return logp[:, index], kl


class AllocationTests(unittest.TestCase):
    def test_all_small_assignments(self):
        rng = np.random.default_rng(27)
        for n in range(1, 8):
            forecasts = rng.normal(size=(4, n)) * 3
            for row in itertools.product([0, 1], repeat=n):
                y = np.array(row)
                scores, kl = allocation(y, forecasts)
                actual, expected = exhaustive(y, forecasts)
                np.testing.assert_allclose(scores, actual, atol=1e-11)
                self.assertAlmostEqual(kl, expected, places=10)

    def test_complement_translation_and_extremes(self):
        y = np.array([1, 1, 1, 0, 0, 1, 0, 1])
        w = np.random.default_rng(13).normal(size=(3, len(y))) * 360
        expected, kl = exhaustive(y, w)
        for a, b in [
            (y, w),
            (1 - y, -w),
            (y, w + np.array([[5], [-34], [8]])),
            (y[::-1], w[:, ::-1]),
        ]:
            s, k = allocation(a, b)
            np.testing.assert_allclose(s, expected, atol=1e-9)
            self.assertAlmostEqual(k, kl, places=8)

    def test_shared_site_offsets_and_missing(self):
        a = np.array([1, 0, 1, -1, 1, 0])
        b = np.array([0, 1, 0, 0, 1, 1])
        allowed = np.array([1, 1, 1, 1, 1, 0], dtype=bool)
        w = np.random.default_rng(14).normal(size=(3, 6))
        v = np.array([3, 4, -7, 10, 1, 2])
        one = compare_rows(a, b, w, v + w, allowed)
        two = compare_rows(b, a, (v + w) + v + 2, w + v - 20, allowed)
        np.testing.assert_allclose(one, two, atol=1e-10)
        self.assertEqual(tuple(one[-2:]), (3, 1))
        self.assertAlmostEqual(one[-3], 0)
        new = w.copy()
        new[:, 3:] += 500
        np.testing.assert_allclose(one, compare_rows(a, b, new, v + w, allowed))

    def test_known_preference(self):
        y = np.array([1, 0, 1, 0])
        p = np.array([2, -1, 2, -1])
        scores, kl = allocation(y, [p, np.zeros(4), -p])
        self.assertGreater(scores[0], scores[1])
        self.assertGreater(scores[1], scores[2])
        self.assertAlmostEqual(scores[1], -math.log(6))
        self.assertGreater(kl, 0)

    def test_fixed(self):
        for y in ([], [1], [0, 0], [1] * 7):
            scores, kl = allocation(y, np.zeros((2, len(y))))
            self.assertEqual(kl, 0)
            np.testing.assert_array_equal(scores, 0)
        with self.assertRaises(ValueError):
            allocation([1, 2], [[2, 3], [0, 0]])

    def test_profile_is_all_pair_average(self):
        c = np.array([[1, 1, 1], [0, -1, 1], [0, 1, 0], [1, 0, -1], [1, 1, 0]])
        v = np.array([0, 0, 1, 1, 1])
        p = np.array([[2, 0.3, 0.8], [1, 1, -0.2]])
        result = profile(c, v, p, np.array([True, False, True]))
        exact = []
        for i, j, k in itertools.product(range(2), range(2, 5), (0, 2)):
            if min(c[i, k], c[j, k]) >= 0 and c[i, k] != c[j, k]:
                diff = (p[0, k] - p[1, k]) * (c[i, k] - c[j, k])
                exact.append(math.log(2) - math.log1p(math.exp(-diff)))
        self.assertEqual(result["discordances"], len(exact))
        self.assertAlmostEqual(result["site_gain"], np.mean(exact))


class MeasurementTests(unittest.TestCase):
    def test_no_target_leakage(self):
        calls = np.random.default_rng(32).integers(-1, 2, (4, 1024))
        for side in range(2):
            target = SIDE == side
            flip = calls.copy()
            flip[:, target] = 1
            self.assertTrue((encode(calls, side)[:, target] == 2).all())
            np.testing.assert_equal(encode(calls, side), encode(flip, side))
            np.testing.assert_allclose(
                spatial(calls, 20)[:, target], spatial(flip, 20)[:, target]
            )
        np.testing.assert_equal(spatial(np.full((2, 1024), -1), 20), 0)

    def test_haplotype_filter_and_exclusion(self):
        data = dict(
            sequence="A" * 2048,
            alt="G",
            version=np.repeat([1, 0], 24),
            hp=np.repeat([1, 2], 24),
            counts=[50, 49, 48],
            calls=np.ones((48, 1024), dtype=np.int8),
            keys=np.arange(48),
            rev=np.zeros(48),
        )
        data["calls"][:, 512] = -1
        self.assertEqual(sequences(data)[1][1024], "G")
        data["hp"][24] = 1
        tab, order, rate = agreement(data)
        self.assertEqual(order.tolist(), [2, 1])
        self.assertAlmostEqual(rate.min(), 23 / 24)
        info, item = select(data)
        self.assertEqual(
            (info["pass"], info["matched"], info["targets"]), (1, 47, 1003)
        )
        self.assertTrue((item["calls"][:, D <= 10] == -1).all())
        data["hp"][25] = 1
        self.assertEqual(select(data)[0]["pass"], 0)
        data["hp"].fill(0)
        self.assertEqual(select(data)[0]["pass"], 0)

    def test_selection_edges(self):
        center = (2000, 2001, ("A", "G"))

        def edge(records, x=2035, end=3024):
            return list(isolate(records, [x], [(976, end)]))

        self.assertEqual(edge([center]), [(2000, "A", "G")])
        self.assertEqual(edge([center], 2036), [])
        self.assertEqual(edge([center], end=3023), [])
        self.assertEqual(edge([(150, 979, None), center]), [])
        self.assertEqual(edge([(150, 979, None), (200, 201, None), center]), [])
        self.assertEqual(edge([center, (3023, 3024, None)]), [])
        self.assertEqual(len(edge([(100, 976, None), center, (3024, 3025, None)])), 1)
        eligible = [(x, "A", "C") for x in (5000, 5010, 70000)]
        self.assertEqual(choose(eligible, "chr1", 4), choose(eligible[::-1], "chr1", 4))
        self.assertEqual(len(choose(eligible, "chr1", 4)), 2)

    def test_only_within_version_no_repeated_reads(self):
        keys = ["ab", "ca", "dc", "gg", "hu", "ix", "pz"]
        versions = np.array([0, 1, 0, 1, 1, 0, 0])
        for reverse in [True, False]:
            for version in [0, 1]:
                matched = pairs(keys, versions, version, reverse)
                used = list(itertools.chain(*matched))
                self.assertEqual(len(used), len(set(used)))
                self.assertLessEqual(int((versions == version).sum()) - len(used), 1)
                self.assertTrue((versions[used] == version).all())

    def test_no_molecule_weighting_across_regions(self):
        from benchmark import MAIN, CASES

        rows = []
        for s in CASES:
            for x, n in [(2, 20), (-2, 100)]:
                row = {
                    k: x for k in MAIN + ("site_gain", "site_vs_constant", "site_kl")
                }
                rows.append(dict(row, setting=s, pairs=n))
        for result in aggregate(rows):
            self.assertEqual(result["mean"], 0)
            self.assertEqual(result["omit_low"], -2)
            self.assertEqual(result["omit_high"], 2)
