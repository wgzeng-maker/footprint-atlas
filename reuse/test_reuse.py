"""Check which links each reuse rule can see."""

from itertools import combinations, permutations
from types import SimpleNamespace
import unittest

import numpy as np

from . import panel, analysis
from footprint_atlas.mark_links import overlap


class Layout(unittest.TestCase):
    def test_partition(self):
        for k in panel.COUNTS:
            a = [v for lab in panel.KINDS for v in panel.layout(k, lab)]
            self.assertEqual(sorted(a), list(combinations(range(2 * k + 3), 2)))
            self.assertEqual(len(panel.layout(k, "bridge")), 6 * k)
            self.assertEqual(len(panel.layout(k, "same")), k)
            self.assertEqual(len(panel.layout(k, "core")), 3)
            self.assertEqual(panel.probes(1, k), panel.probes(2, k))
            self.assertNotEqual(panel.probes(1, k), panel.probes(0, k))
        self.assertEqual(panel.probes(2, 8)[-5:], (533, 554, 159, 164, 190))

    def test_sources_and_omission(self):
        case = next(analysis.index())

        def key(person, time, rep):
            return (
                case["series"],
                case[time],
                rep,
                case["method"],
                case[person],
                case["sites"],
                case["kind"],
            )

        me, other = case["rep"], 3 - case["rep"]

        def values(v):
            return SimpleNamespace(theta=np.array([v - 0.4, v + 0.1, v + 0.6]))

        items = {
            key(u, v, w): values(i)
            for i, (u, v, w) in enumerate(
                (a, b, c)
                for a in ("target", "peer")
                for b in ("early", "late")
                for c in (me, other)
            )
        }
        # Do not even provide the later target table in training.
        del items[key("target", "late", me)]
        for cross, rep in ((True, other), (False, me)):
            r = analysis.forecasts(items, case, cross)
            first = items[key("target", "early", rep)].theta
            second = items[key("peer", "late", rep)].theta
            start = items[key("peer", "early", rep)].theta
            np.testing.assert_allclose(r["early"], first)
            np.testing.assert_allclose(r["change"], first + second - start)
            self.assertEqual("repeat" in r, cross)
            if cross:
                np.testing.assert_allclose(
                    r["repeat"], items[key("target", "late", other)].theta
                )

    def test_exact_shuffling(self):
        case = next(analysis.index())
        x = np.array([0.2, 0.3, 0.4])
        y = 1 - x
        obs = x * y
        theta = np.array([-0.5, 1.0, 2.0])
        data = {
            (
                case["series"],
                case[t],
                r,
                case["method"],
                case[b],
                case["sites"],
                case["kind"],
            ): SimpleNamespace(x=x, y=y, joint=obs, theta=theta, n=np.full(3, 900))
            for r in (1, 2)
            for t in ("early", "late")
            for b in ("target", "peer")
        }
        trial = [r for r in analysis.evaluate(data, case) if r["model"] == "shuffle"]
        exact = np.mean(
            [
                np.mean((100 * (overlap(x, y, np.asarray(t)) - obs)) ** 2)
                for t in permutations(theta)
            ]
        )
        for r in trial:
            self.assertAlmostEqual(r["mse"], exact, places=12)
