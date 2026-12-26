"""Read-level checks for the offline fixed-margin shortcut comparison."""

from itertools import permutations, product
from unittest import TestCase
import numpy as np

from footprint_atlas.patch_search import Span, Windows
from patches import proxy, compare


class PatchProxies(TestCase):
    def test_all_column_permutations(self):
        pos = np.arange(34, 39)
        scan = Windows(pos, Span(3, 2), ((34, 38),))
        x = np.array([[1, 1, 1, -1, 1], [1, 0, 0, 0, 0], [0, 1, 1, 1, 0]])
        y = x[:, ::-1]
        lo, hi, a, b = proxy.empirical(scan, [(x, y), (y, x)])
        for state, raw, shuffled in ((False, lo, a), (True, hi, b)):
            for i in range(3):
                original = []
                copies = []
                for mat in (x, y):
                    v = mat[:, i : i + 3]
                    vals = v != 0 if state else v == 1
                    original.append((vals.sum(1) >= 2).mean())
                    changes = np.array(
                        list(product(*[list(permutations(c)) for c in vals.T]))
                    )
                    copies.append((changes.sum(1) >= 2).mean())
                np.testing.assert_allclose(raw[:, i], np.mean(original))
                np.testing.assert_allclose(shuffled[:, i], np.mean(copies))

    def test_shared_percentile_coupling(self):
        x = np.array([[1, 5, 0, 7, 9, 4], [4, 5, 2, 9, 0, 1]])
        pos = np.arange(33, 39)
        scan = Windows(pos, Span(4, 2), ((33, 38),))
        p, delta, common, avg = proxy.ranges(scan, x / 10)
        realizations = np.arange(10)[:, None, None] < x[None, :, :]
        np.testing.assert_allclose(realizations.mean(0), x / 10)
        for j in range(3):
            np.testing.assert_allclose(
                common[:, j], (realizations[:, :, j : j + 4].sum(2) >= 2).mean(0)
            )
            np.testing.assert_allclose(avg[:, j], x[:, j : j + 4].mean(1) / 10)
        np.testing.assert_allclose(delta, p[1] - p[0])

    def test_fit_equal_weight_by_region(self):
        rng = np.random.default_rng(122)
        records = []
        xx = []
        yy = []
        delta = []
        for n in (3, 6, 9, 18, 21):
            shape = (2, n)
            x = rng.uniform(size=shape)
            p = rng.uniform(size=shape)
            c = rng.uniform(size=shape)
            y = 0.85 * p + 0.15 * c
            zeros = np.zeros(shape)
            records.append(
                proxy.Location(
                    "initial", "code", "short", y, y, zeros, zeros, p, p[1] - p[0], c, x
                ).measurements()
            )
            scale = 1 / np.sqrt(n)
            xx.extend(scale * np.column_stack((x.ravel(), np.ones(x.size))))
            yy.extend(scale * y.ravel())
            delta.append(y.mean())
        slope, intercept = np.linalg.lstsq(xx, yy, rcond=None)[0]
        for fit in (proxy.fit(records), compare.training(records)):
            self.assertAlmostEqual(fit["weight"], 0.15)
            self.assertAlmostEqual(fit["slope"], slope)
            self.assertAlmostEqual(fit["intercept"], intercept)
            self.assertAlmostEqual(fit["constant"], np.mean(delta))
        records[0]["panel"] = "additional"
        with self.assertRaises(ValueError):
            proxy.fit(records)

    def test_bounds_cover_all_unresolved_calls(self):
        shape = (2, 2)
        c = np.array([[0.2, 0.75], [0.45, 0.1]])
        p = 1 - c
        lo = np.array([[0.3, 0.2], [0.9, 0.75]])
        hi = lo + 0.1
        loc = proxy.Location(
            "additional", "mock", "short", lo, hi, p, p, p, p[1] - p[0], c, c
        )
        scores = list(loc.losses(dict(weight=0.6, constant=0.5, intercept=0, slope=1)))
        for task in ("frequency", "difference"):
            row = next(
                r
                for r in scores
                if r["baseline"] == "independent" and r["goal"] == task
            )

            def loss(q, y):
                if task == "difference":
                    q = q[1] - q[0]
                    y = y[1] - y[0]
                return ((q - y) ** 2).mean()

            gains = []
            for fill in product((False, True), repeat=4):
                z = np.where(np.array(fill).reshape(shape), lo, hi)
                gains.append(loss(p, z) - loss(0.6 * c + 0.4 * p, z))
            self.assertAlmostEqual(float(row["low"]), min(gains))
            self.assertAlmostEqual(float(row["high"]), max(gains))
