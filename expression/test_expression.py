"""Check model meaning, binary conventions, scoring and compressed solvers."""

import io
from unittest import TestCase

import numpy as np
from scipy.special import expit
from scipy.optimize import check_grad

from .allpairs import Quadratic
from .gaps import G, expanded
from .geometry import POS
from .model import split, basis, logistic, loss, auc, allocation, PENALTY
from .polarity import verify
from .source import chunks, counts, encode_rows
from .wide import linear, gradient, design, longest


class Source(TestCase):
    def test_parser(self):
        raw = b"#test\t0\t1\t2\nid1\t0\t1\t-1\nid2\t1\t1\t0\nid3\t0\t0\t1\n"
        (x,) = chunks(io.BytesIO(raw), 3, "test")
        np.testing.assert_array_equal(x, [[0, 1, 2], [1, 1, 0], [0, 0, 1]])
        np.testing.assert_array_equal(encode_rows(x, [0, 1]), [1, 1, 0, 1])
        np.testing.assert_array_equal(encode_rows(x, [1, 2]), [0, 1, 1, 0])
        with self.assertRaises(ValueError):
            list(chunks(io.BytesIO(raw.replace(b"-1", b"2")), 3, "test"))

    def test_supplement(self):
        reporter, control = verify()
        self.assertEqual(
            (reporter["comparisons"], reporter["zeros_exact"], reporter["ones_exact"]),
            (848, 826, 0),
        )
        self.assertEqual(control["comparisons"], 736)
        x = counts()
        self.assertEqual(len(x), 96)
        self.assertEqual(
            sum(n for (m, r, *_), (n, _) in x.items() if m == "dedup" and r == "motif"),
            1947801,
        )

    def test_runs(self):
        x = np.array(
            [[1, 1, 1, 0, 0, 1, 0], [0, 0, 0, 0, 1, 1, 1], [1, 0, 0, 0, 0, 0, 0]]
        )
        np.testing.assert_array_equal(
            longest(x, [216, 250, 300, 335, 355, 390, 594]), [51, 36, 0]
        )

    def test_no_leakage(self):
        data = counts()
        for on, off in ((2, 2), (2, 4)):
            parts = data.copy()
            for k in list(data):
                _, _, d, r, g = k
                if (r == 1 and d in (on, off)) or (
                    r == 2 and d != (on if g == "ON" else off)
                ):
                    parts.pop(k)
            train, test = split(parts, "dedup", "motif", 2, on, off)
            np.testing.assert_allclose(test.sum(axis=1), 1)
            np.testing.assert_allclose(train.sum(axis=1), 1)
            self.assertFalse(np.allclose(test[0], test[1]))
            self.assertTrue(
                np.allclose(test, split(data, "dedup", "motif", 2, on, off)[1])
            )


class ConditionalScore(TestCase):
    def test_auc_ties(self):
        z = np.array([0.3, 0.1, -0.2, 0.1])
        a = np.array([1, 1, 2, 3])
        b = np.array([6, 1, 3, 1])
        x, y = np.repeat(z, a), np.repeat(z, b)
        expected = np.mean((y[:, None] > x) + 0.5 * (y[:, None] == x))
        w = np.array([a / a.sum(), b / b.sum()])
        self.assertAlmostEqual(auc(z, w), expected)
        self.assertAlmostEqual(auc(-z, w), 1 - expected)
        self.assertAlmostEqual(loss(np.zeros_like(z), w), 1.0)

    def test_lower_moments_exactly_identical(self):
        # Only two calls protected in each pattern. Both groups have 50%
        # protection at each single position, but their assignments differ.
        test = np.zeros((2, 16))
        test[0, [3, 12]] = 0.5
        test[1, [5, 10]] = 0.5
        bits, x = basis(4)
        self.assertTrue(np.array_equal(test @ bits, np.full((2, 4), 0.5)))
        z0 = logistic(x["baseline"], test)
        z1 = logistic(x["full"], test)
        self.assertAlmostEqual(auc(z0, test), 0.5)
        self.assertAlmostEqual(auc(z1, test), 1.0)
        null, error = allocation(bits, test)
        self.assertLess(error, 1e-10)
        np.testing.assert_allclose(null[0], null[1], atol=1e-10)
        self.assertGreater(loss(z1, null), loss(z0, null))

    def test_projection_and_flip(self):
        data = counts()
        train, test = split(data, "dedup", "motif", 1, 3, 3)
        bits, x = basis(14)
        surrogate, error = allocation(bits, test)
        self.assertLess(error, 1e-8)
        np.testing.assert_allclose(surrogate.sum(axis=0), test.sum(axis=0), atol=1e-12)
        np.testing.assert_allclose(
            surrogate @ x["baseline"], test @ x["baseline"], atol=1e-8
        )
        self.assertEqual(len(POS), 14)
        for key in ("baseline", "full"):
            z = logistic(x[key], train)
            np.testing.assert_allclose(
                logistic(x[key], train[:, ::-1])[::-1], z, atol=1e-8
            )
            fitted = expit(z)
            self.assertAlmostEqual(fitted @ train.mean(0), 0.5, places=8)

    def test_expanded_against_dense(self):
        a = np.arange(1.0, 113.0).reshape(2, 4, 14)
        a = a / a.sum(axis=(1, 2), keepdims=True)
        base = np.array([[-1.0, 1.0], [1.0, 1.0], [1.0, -1.0], [-1.0, -1.0]])
        matrix = np.column_stack([np.repeat(base, 14, axis=0), np.tile(G, len(base))])
        expected = logistic(matrix, a.reshape(2, -1))
        np.testing.assert_allclose(expanded(base, a).ravel(), expected, atol=1e-9)

    def test_lookup_products_and_gradient(self):
        raw = np.arange(25)
        for use_local in (False, True):
            for pairs in (False, True):
                tables, offsets = design(use_local, pairs)
                x = []
                parts = [np.ones((len(raw), 1))]
                for t, lo, hi in zip(tables, offsets, offsets[1:]):
                    lookup = t if t is not None else np.eye(hi - lo)
                    ix = (raw * 37) % len(lookup)
                    x.append(ix)
                    parts.append(lookup[ix])
                x = np.stack(x)
                design_matrix = np.column_stack(parts)
                v = np.sin(np.arange(offsets[-1]))
                target = np.cos(raw)
                np.testing.assert_allclose(
                    linear(x, tables, offsets, v), design_matrix @ v, atol=1e-11
                )
                np.testing.assert_allclose(
                    gradient(x, tables, offsets, target),
                    design_matrix.T @ target,
                    atol=1e-11,
                )

    def test_full_quadratic_gradient(self):
        bits, _ = basis(6)
        labels = (np.arange(len(bits)) % 2 * 2 - 1) / len(bits)
        q = Quadratic(bits, labels, [1, 3])
        x = 2.0 * bits - 1
        pairs = x[:, q.left] * x[:, q.right]

        def centered(v):
            return (v - v.mean(axis=1, keepdims=True)) / np.sqrt(v.shape[1])

        design = np.column_stack(
            [
                np.ones(len(bits)),
                np.eye(7)[q.total],
                np.eye(3)[q.motif],
                centered(x),
                centered(pairs),
            ]
        )
        v = np.cos(np.arange(design.shape[1]))
        logits = design @ v
        np.testing.assert_allclose(q.logits(v), logits, atol=1e-12)
        grad = design.T @ (expit(logits) * abs(labels) - np.maximum(labels, 0))
        grad[1:] += PENALTY * v[1:]
        np.testing.assert_allclose(q.objective(v)[1], grad, atol=1e-12)
        self.assertLess(
            check_grad(lambda a: q.objective(a)[0], lambda a: q.objective(a)[1], v),
            1e-6,
        )
