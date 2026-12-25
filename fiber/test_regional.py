"""Independent finite tests for the exploratory region scan."""

import unittest
from itertools import combinations, product

import numpy as np

import regional as rg
import precision
import radius
from triage import contrast


class RegionalTests(unittest.TestCase):
    def test_distance_is_blind_to_which_side(self):
        pos = np.r_[np.arange(312, 479), np.arange(546, 713)]
        x = np.random.default_rng(43).integers(0, 2, (11, len(pos))).astype(float)
        a, b = radius.local(x, pos)
        self.assertEqual(list(b), [64, 128, 192])
        for i, r in enumerate(b):
            inner = np.abs(pos - 512) <= r
            np.testing.assert_allclose(
                a[:, i], x[:, inner].mean(1) - x[:, ~inner].mean(1), atol=1e-10
            )
        odd, pairs = radius.opposite(x, pos, pos - 512)
        self.assertEqual(pairs, len(pos) // 2)
        reflected, _ = radius.opposite(x[:, ::-1], pos, pos - 512)
        np.testing.assert_allclose(odd, -reflected, atol=1e-10)
        symmetric_effect = np.abs(pos - 512) ** 2 / 10000
        self.assertTrue(np.any(np.abs(odd) > 1e-5))
        np.testing.assert_allclose(
            radius.opposite(x + symmetric_effect, pos, pos - 512)[0], odd, atol=1e-10
        )
        np.testing.assert_allclose(radius.opposite(x, pos, symmetric_effect)[0], 0)

    def test_nested_cutoffs_and_meaning_of_maximum(self):
        v = np.array([0, 0, 1, 1, 1, 0, 0, 0, 1])
        g = rg.groups(np.array([0] * 5 + [1] * 4))
        rng = np.random.default_rng(233)
        x = rng.normal(size=(9, 5))
        x[:, 3] = 1.0
        answers = []
        for left, right in product(combinations(g[0], 2), combinations(g[1], 3)):
            labels = np.ones(9, dtype=int)
            labels[list(left + right)] = 0
            answers.append(rg.weights(labels, g) @ x)
        scale = radius.standard_deviation(x, v, g)
        np.testing.assert_allclose(np.std(answers, axis=0), scale, atol=1e-12)
        observed, _, stat, counts = radius.simulate(x, v, g, rng, 19999)
        a = np.array(answers)
        z = np.abs(np.divide(a, scale, out=np.zeros_like(a), where=scale > 0))
        maximum = z[:, :-1].max(axis=1)
        np.testing.assert_allclose(answers[0], observed)
        np.testing.assert_allclose(stat, [maximum[0], z[0, -1]])
        self.assertLess(
            abs(counts[0] / 19999 - (maximum >= maximum[0] - 1e-10).mean()), 0.02
        )

    def test_simultaneous_precision_bounds(self):
        n = 10000
        lo, hi = precision.bound(0, n)
        self.assertEqual(lo, 0)
        self.assertAlmostEqual(hi, 1 - (0.01 / 24) ** (1 / n))
        self.assertEqual(precision.bound(n, n)[1], 1)
        for k in (1, 75, 2000, 5000):
            a, b = precision.bound(k, n)
            c, d = precision.bound(n - k, n)
            self.assertAlmostEqual(a, 1 - d)
            self.assertAlmostEqual(b, 1 - c)
            self.assertTrue(0 <= a < k / n < b <= 1)
        with self.assertRaises(ValueError):
            precision.bound(-1, 50)

    def test_independent_code_path(self):
        item, p = self.fixture()
        # Drop one position from each side so every molecule has equal totals.
        # With just the single original omission, the total also differs.
        item["calls"][0, 0] = -1
        rows, _ = rg.one("case", item, p, np.random.default_rng(37), 100)
        audit = precision.audit(
            "case",
            item,
            p,
            {r["method"]: r for r in rows},
            np.random.default_rng(32),
            200,
        )
        self.assertEqual(len(audit), 4)
        self.assertEqual(audit[0]["extreme"], 0)
        self.assertEqual(audit[2]["extreme"], 200)

    def test_all_stratified_labelings_with_different_depths(self):
        x = np.random.default_rng(32).integers(0, 2, (9, 8)).astype(float)
        v = np.array([0, 0, 0, 1, 0, 0, 1, 1, 1])
        g = rg.groups(np.array([0] * 4 + [1] * 5))
        z = rg.contrasts(np.array([2, -1, -3, 0, 5, 0, 2, 3]), np.arange(8))
        linear, gram = rg.features(x, z)
        actual = []
        for left, right in product(combinations(g[0], 3), combinations(g[1], 2)):
            is_ref = np.zeros(len(x), bool)
            is_ref[list(left + right)] = True
            w = rg.weights((~is_ref).astype(int), g)
            expected = np.mean(
                [
                    x[ix][is_ref[ix]].mean(axis=0) - x[ix][~is_ref[ix]].mean(axis=0)
                    for ix in g
                ],
                axis=0,
            )
            slow = np.r_[expected @ z, np.mean((expected - expected.mean()) ** 2)]
            fast = rg.measures(w[None, :], linear, gram)[0]
            np.testing.assert_allclose(fast, slow, atol=1e-12)
            actual.append(fast[-1])
        self.assertEqual(len(actual), 40)
        self.assertAlmostEqual(rg.expected_shape(x, v, g), np.mean(actual))

    def test_amount_removed_and_single_tile_omission(self):
        x = np.array([3, 5, -2, 4, 6])
        z = rg.normalize(x)
        self.assertAlmostEqual(z[z > 0].sum(), 1)
        self.assertAlmostEqual(z[z < 0].sum(), -1)
        self.assertAlmostEqual(z @ (x + 4), z @ x)
        self.assertEqual(np.count_nonzero(rg.normalize(np.full(5, 2.0))), 0)

    def fixture(self):
        v = np.tile([0, 1], 14)
        calls = np.full((28, 1024), -1, dtype=np.int8)
        calls[:, 0:64] = v[:, None]
        calls[:, 960:] = 1 - v[:, None]
        calls[0, 961] = -1
        profile = np.zeros((2, 1024))
        profile[0, :64] = -2
        profile[0, 960:] = 2
        item = dict(
            calls=calls, version=v, rev=np.repeat([0, 1], 14), seqs=["A" * 2048] * 2
        )
        return item, profile

    def test_contrast_and_missingness(self):
        item, p = self.fixture()

        def run():
            return rg.one("case", item, p, np.random.default_rng(22), 999)

        rows, blocks = run()
        pred, _, amount, shape = rows
        self.assertEqual(pred["targets"], 959)
        self.assertEqual(pred["complete"], 127)
        self.assertEqual(pred["drops"], 0)  # one-sided profiles become constant
        self.assertAlmostEqual(pred["observed"], 2)
        self.assertAlmostEqual(sum(r.get("contribution", 0) for r in blocks), 2)
        self.assertEqual(shape["drops"], 2)
        self.assertEqual(blocks[-1]["complete"], 63)
        self.assertAlmostEqual(amount["observed"], -1 / 127)
        self.assertGreaterEqual(pred["p"], 1 / 1000)
        self.assertEqual(pred["status"], "inconclusive")  # finite p floor
        item["version"] = 1 - item["version"]
        flip, _ = run()
        self.assertAlmostEqual(flip[0]["observed"], -2)
        self.assertAlmostEqual(flip[3]["observed"], shape["observed"])
        item["calls"][:] = -1
        self.assertTrue(all(r["status"] == "unresolved" for r in run()[0]))

    def test_zero_and_shallow_controls(self):
        item, p = self.fixture()
        item["calls"][item["calls"] >= 0] = 0
        rows, _ = rg.one("case", item, p * 0, np.random.default_rng(42), 299)
        self.assertEqual(rows[0]["status"], "unresolved")
        for r in rows[1:]:
            self.assertEqual(r["p"], 1)
        item["rev"][:6] = 1
        rows, _ = rg.one("case", item, p, np.random.default_rng(42), 299)
        self.assertTrue(all(r["status"] == "unresolved" for r in rows))

    def test_remove_first_does_not_promote_next(self):
        data = [dict(top=int(i < 4), corrected=float(i)) for i in range(10)]
        no_leader = contrast(data[1:])
        self.assertEqual((no_leader["top_n"], no_leader["others_n"]), (3, 6))
        self.assertAlmostEqual(no_leader["difference"], 2 - 6.5)
