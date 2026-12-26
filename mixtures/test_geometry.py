"""Independent LP checks and examples with exact truth."""

from itertools import product
import unittest
from unittest.mock import patch
import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import linprog
from scipy.special import softmax

from . import alternate, field, geometry, select, validate, responses


def by_lp(test, a, b, is_linear=False):
    """Maximize the smaller of two score gaps using a generic LP solver."""
    contrasts = np.array([test - a, test - b])
    if is_linear:
        contrasts = np.column_stack([contrasts, -contrasts])
    n = contrasts.shape[1]
    matrix = np.column_stack([-contrasts, np.ones(2)])
    rhs = [0, 0]
    if is_linear:
        matrix = np.vstack([matrix, np.r_[np.ones(n), 0.0]])
        rhs.append(1)
    fit = linprog(
        np.r_[np.zeros(n), -1.0], A_ub=matrix, b_ub=rhs, bounds=(0, 1), method="highs"
    )
    if not fit.success:
        raise AssertionError(fit.message)
    return -fit.fun


class Segment(unittest.TestCase):
    def test_against_linear_program(self):
        rng = np.random.default_rng(323)
        for n, linear in product((1, 2, 4, 11), (False, True)):
            for _ in range(10):
                x = rng.integers(0, 8, (3, n)) / 7.0
                if not linear:
                    x = geometry.probabilities(x + 0.01)
                d, w = geometry.triangle(x, linear)
                for i, a, b in geometry.ORIENT:
                    self.assertAlmostEqual(
                        d[i], by_lp(x[i], x[a], x[b], linear), places=8
                    )
                    self.assertAlmostEqual(
                        min(w[i] @ (x[i] - x[j]) for j in (a, b)), d[i], places=9
                    )

    def test_exact_blends_even_out_of_order(self):
        x = np.array([1.0, 0.0, 0.0])
        y = np.array([0.0, 0.4, 0.6])
        z = np.array([y * 0.3 + x * 0.7, y, x])
        self.assertEqual(geometry.triangle(z)[0].argmin(), 0)
        self.assertLess(geometry.triangle(z)[0].min(), 1e-10)
        for a in (True, False):
            self.assertAlmostEqual(
                geometry.search(np.array([x, y, 0.7 * y + 0.3 * x, x, y]), a)[1].min(),
                0.0,
            )

    def test_same_sites_distinct_histogram(self):
        # Four fair bits. Symmetric mixtures have 0/4, 1/3, or 2 successes.
        k = alternate.count_map(4)
        h = np.array([(k == 0) | (k == 4), (k == 1) | (k == 3), k == 2], int)
        for view, wanted in (("sites", 0.0), ("counts", 1.0), ("joint", 1.0)):
            rates, linear = select.view_of(h, view)
            v, w = geometry.triangle(rates, linear)
            assert_allclose(v, wanted)
            f = select.to_scores(w, 4, view)
            assert_allclose(geometry.margins(geometry.probabilities(h) @ f.T), wanted)

    def test_one_parameter_can_break_mixture(self):
        p = np.array([alternate.independent(np.full(3, t)) for t in (0.1, 0.5, 0.9)])
        self.assertGreater(geometry.triangle(p)[0].min(), 0.1)
        self.assertAlmostEqual(
            geometry.triangle(np.tile([0.1, 0.5, 0.9], (3, 1)).T, True)[0].min(), 0.0
        )

    def test_incomplete_or_unbounded(self):
        for x in (
            np.eye(2),
            np.zeros((3, 4)),
            np.full((3, 3), np.nan),
            np.ones((3, 3)),
        ):
            with self.assertRaises(ValueError):
                geometry.triangle(x)
        with self.assertRaises(ValueError):
            select.view_of(np.ones((3, 5)), "joint")
        with self.assertRaises(ValueError):
            geometry.probabilities([[1, 0], [0, 0]])

    def test_replicate_separation(self):
        choices, w = validate.saved()
        with self.assertRaisesRegex(ValueError, "Same replicate"):
            validate.evaluate(choices, w, 1)
        with self.assertRaises(ValueError):
            validate.scores_for(choices[0], w[:-1][1:])
        frozen = alternate.count_witness()[1]
        with patch.object(select, "timecourse", side_effect=AssertionError):
            assert_allclose(frozen, alternate.count_witness()[1])

    def test_count_suffices_and_is_marginal_blind(self):
        rng = np.random.default_rng(77)
        h = rng.integers(0, 20, (5, 32))
        a, _ = select.view_of(h, "counts")
        assert_allclose(a, geometry.probabilities(alternate.by_count(h)))
        for n in range(2, 9):
            assert_allclose(
                select.bits(n).sum(1), [k.bit_count() for k in range(1 << n)]
            )

    def test_conditional_strength_is_not_a_significance_bound(self):
        choices, weights = validate.saved()
        given, summary = validate.evaluate(choices, weights, 2)
        self.assertEqual(len(given), validate.FAMILY)
        self.assertTrue(all(r["iid_lower"] < r["gap"] for r in given))
        for r in summary:
            self.assertLess(r["lower"], r["minimum"])


class Activity(unittest.TestCase):
    def test_independent_unequal(self):
        rates = [0.2, 0.6, 0.9]
        out = np.zeros(4)
        for state in product((0, 1), repeat=3):
            out[sum(state)] += np.prod(
                [p if x else 1 - p for p, x in zip(rates, state, strict=True)]
            )
        assert_allclose(alternate.independent(rates), out)
        assert_allclose(alternate.independent([0, 1]), [0, 1, 0])

    def test_fitted_distribution_independent_of_gauge(self):
        k = np.arange(7)
        a = np.array([-0.7, 0.1, 0.2, -1.0, 1.2, 1.5, -0.3])
        p = softmax(a + np.array([-0.6, -0.3, 0.1, 0.2, 0.5])[:, None] * k, axis=1)
        w, t, res = field.fit(p)
        self.assertLess(res, 2e-7)
        assert_allclose(softmax(w + t[:, None] * k, axis=1), p, atol=1e-7)
        q = softmax(a - 0.072 * k)
        assert_allclose(field.tilt(w, q @ k), q, atol=1e-7)
        assert_allclose(field.tilt(a + 200.0 + 5 * k, q @ k), q, atol=1e-10)

    def test_smoothing_interpolation_boundaries(self):
        h = np.array([[0, 1, 3], [3, 2, 0], [0, 1, 3]])
        for goal in (0.0, 0.1, 1.2, 1.75, 2.0):
            q, lo, hi = field.interpolate(h, goal)
            self.assertAlmostEqual(q @ np.arange(3), goal)
            self.assertAlmostEqual(lo, 0.4)
            self.assertAlmostEqual(hi, 1.75)
        for target in (np.inf, 2.1, -1.0):
            with self.assertRaises(ValueError):
                field.tilt(np.zeros(3), target)
        with self.assertRaises(ValueError):
            field.smooth([0, 0])

    def test_fixed_layout_and_unsupported_counts(self):
        # A point mass with one TF is unseen in training. Use the uniform fallback.
        h = np.array([0, 1, 0, 0])
        q = np.array([2, 0, 0, 3])
        for s in responses.STRENGTHS:
            row = field.condition(h, q, s)
            self.assertEqual(row["unsupported"], 1.0)
            self.assertAlmostEqual(row["bits"], 1.0)
            self.assertAlmostEqual(row["tv"], 0.5)
            self.assertAlmostEqual(row["adjacent"], 0.0)

    def test_reference_training_has_no_target_samples(self):
        other = alternate.extra()
        main = {r: select.timecourse(r) for r in (1, 2)}
        name = "b2_8sites"
        train, targets = responses.inputs(name, 2, other, main)
        for i, t in enumerate(responses.DOSES):
            assert_allclose(train[i], other["dose", name, 1, t])
        for key, h, ref in targets:
            self.assertEqual((key["train"], key["test"]), (1, 2))
            if key["series"] != "dose":
                assert_allclose(
                    ref, main[1][name][responses.SCHEDULE.index(key["level"])]
                )
            self.assertFalse(np.shares_memory(ref, h))


if __name__ == "__main__":
    unittest.main()
