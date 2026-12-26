"""Small, independent checks of the measured reporter recount and inference."""

from fractions import Fraction as F
from itertools import product, permutations
from math import comb
import unittest

import numpy as np
from scipy.stats import binomtest

from . import course, depth, limits, pairs, uncertainty
from footprint_atlas.pair_evidence import ranges


class Storage(unittest.TestCase):
    @staticmethod
    def counts(k, step=2):
        calls = np.asarray(list(product(range(k), repeat=3)), np.uint8)
        return pairs.Panel.from_counts(
            [128, 209, 443], calls, np.arange(1, step * len(calls) + 1, step)
        )

    def test_reversible(self):
        for k in (2, 3):
            a = self.counts(k)
            for v in pairs.VIEWS:
                complete = v in ("complete", "unique")
                if k == 3 and complete:
                    with self.assertRaises(ValueError):
                        a.pack(complete)
                    continue
                b = pairs.Panel.unpack(dict(a.pack(complete), view=v))
                self.assertTrue(a.same(b))
                for i, j in permutations(a.positions, 2):
                    self.assertTrue(np.array_equal(b.at(j, i), b.at(i, j).T))
                    np.testing.assert_array_equal(
                        b.at(i, j).sum(1), a.totals[a.positions.index(i)]
                    )
                np.testing.assert_array_equal(
                    b.subset(b.positions[::-1]), b.pairs[::-1].transpose(0, 2, 1)
                )

    def test_corrupt_counts(self):
        a = self.counts(3)
        initial = dict(a.pack(False), view="gapped")
        for bad in (
            dict(total=4),
            dict(view="other"),
            dict(positions="128|443|443"),
            dict(cells="2|1"),
            dict(margins="100|1|1|1|0|0"),
            dict(view="complete"),
        ):
            with self.assertRaises(ValueError):
                pairs.Panel.unpack({**initial, **bad})
        with self.assertRaises(ValueError):
            a.subset([209, 209])
        self.assertEqual(pairs.edge(8), (533, 554))
        with self.assertRaises(ValueError):
            pairs.edge(10)


class Endpoints(unittest.TestCase):
    def test_interval_by_enumerating(self):
        # The five partial categories each occur once.
        cells = [
            (0, 0),
            (0, 1),
            (1, 0),
            (1, 1),
            (1, 1),
            (2, 1),
            (1, 2),
            (0, 2),
            (2, 0),
            (2, 2),
        ]
        h = np.zeros((3, 3), int)
        for x, y in cells:
            h[x, y] += 1
        bounds = {k: [] for k in ("joint", "within")}
        for choices in product((0, 1), repeat=6):
            it = iter(choices)
            completed = [tuple(next(it) if x == 2 else x for x in row) for row in cells]
            num = completed.count((1, 1))
            for kind, n in [
                ("joint", len(cells)),
                ("within", sum(a for a, b in completed)),
            ]:
                bounds[kind].append(binomtest(num, n).proportion_ci(0.95))
        for kind, ci in bounds.items():
            lo, hi = uncertainty.envelope(h, kind, 0.05)
            self.assertAlmostEqual(float(lo), min(x.low for x in ci), places=10)
            self.assertAlmostEqual(float(hi), max(x.high for x in ci), places=10)

    def test_undefined_can_never_be_positive_evidence(self):
        h = np.zeros((3, 3), int)
        h[2, 1] = 4
        lo, hi = uncertainty.envelope(h, "within", 0.05)
        self.assertEqual((lo, hi), (0, 1))
        with self.assertRaises(ValueError):
            uncertainty.exact(3, 2, 4, 4, 0.05)

    def test_which_state_is_counted(self):
        x = np.array([[2, 7, 1], [1, 5, 2], [3, 1, 2]])
        y = np.array([[4, 1, 3], [4, 1, 0], [1, 7, 1]])
        r = limits.inspect(x, y)
        self.assertAlmostEqual(r["observed"], 1 / 10 - 5 / 15)
        self.assertAlmostEqual(r["within"], 1 / 5 - 5 / 6)
        self.assertAlmostEqual(r["reverse"], 1 / 2 - 5 / 12)
        a, b = [
            ranges(tuple(h.ravel()[[0, 1, 3, 4, 2, 5, 6, 7, 8]]))[1] for h in (x, y)
        ]
        for i, k in enumerate(("joint", "within", "reverse", "excess")):
            self.assertAlmostEqual(r["both_" + k + "_low"], float(b[i][0] - a[i][1]))
            self.assertAlmostEqual(r["both_" + k + "_high"], float(b[i][1] - a[i][0]))

    def test_later_joint_never_given_to_course(self):
        x = np.array([[[8, 2, 1], [3, 7, 1], [0, 0, 0]]])
        y = x + np.array([[[-4, 4, 0], [4, -4, 0], [0, 0, 0]]])
        a = course.forecasts(x, x, y, x)
        b = course.forecasts(x, y, y, x)
        for k in a:
            np.testing.assert_allclose(a[k], b[k], rtol=0, atol=1e-15)


class IndependentPower(unittest.TestCase):
    def test_resolution(self):
        for x, y in [
            ((4, 1, 2, 6), (2, 4, 6, 4)),
            ((3, 0, 0, 5), (2, 0, 1, 4)),
            ((13, 15, 1, 13), (10, 6, 24, 19)),
        ]:
            # Independently enumerate absolute overlaps at fixed pooled count.
            def masses(h):
                a, b, c, d = h
                return {
                    j: comb(c + d, j) * comb(a + b, b + d - j)
                    for j in range(max(0, d - a), d + min(c, b) + 1)
                }

            left, right = masses(x), masses(y)
            joint = x[-1] + y[-1]
            w = {
                j: r * left.get(joint - j, 0)
                for j, r in right.items()
                if joint - j in left
            }
            for size in (1, 162):
                for (sgn, fold), value in depth.resolution(x, y, size):
                    tilt = {j: v * F(fold) ** (j * sgn) for j, v in w.items()}
                    tail = {
                        j: sum(v for k, v in w.items() if (k - j) * sgn >= 0) for j in w
                    }
                    exact = sum(
                        z
                        for j, z in tilt.items()
                        if tail[j] * 40 * size <= sum(w.values())
                    ) / sum(tilt.values())
                    self.assertAlmostEqual(value, float(exact), places=14)
