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
        from .information import diagnostic

        # Exact bound for this finite table. A coin flip is the best additive
        # predictor. All of the one remaining bit resides in arrangements.
        result = diagnostic(test, null, z1 - z0)
        self.assertAlmostEqual(result["additive_bits"], 1)
        self.assertAlmostEqual(result["table_divergence_bits"], 1)
        self.assertAlmostEqual(result["tilt_gain_bits"], 1 - loss(z1 - z0, test))
        self.assertLess(diagnostic(null, null, z1 - z0)["tilt_gain_bits"], 0)

    def test_forced_histogram_stratum(self):
        from .information import diagnostic

        test = np.array([[1.0, 0, 0, 0], [0, 0, 0, 1.0]])
        bits, _ = basis(2)
        null, _ = allocation(bits, test)
        result = diagnostic(test, null, np.arange(4))
        self.assertTrue(all(v == 0 for v in result.values()))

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


class RegionalCounts(TestCase):
    def test_match_weight_and_ties(self):
        from .regions import conditional, common_support

        # Place 3/4 of Off and 1/2 of On in the first matched stratum.
        # Half its On rows tie and the other half have one extra gap mark.
        # In the second stratum Off always has one more. Leftover mass
        # at an unmatched edge count has no influence on either estimate.
        joint = np.zeros((2, 3, 2, 2))
        joint[0, 0, 0, 1] = 0.75
        joint[0, 1, 1, 0] = 0.25
        joint[1, 0, 0, 1] = joint[1, 0, 1, 0] = 0.25
        joint[1, 1, 0, 1] = joint[1, 2, 0, 1] = 0.25
        s = conditional(joint)
        self.assertEqual(s["occupied_strata"], 2)
        self.assertAlmostEqual(s["overlap"], 0.75)
        self.assertAlmostEqual(s["matched_delta"], 0)
        self.assertAlmostEqual(s["matched_rank"], 0.5)
        self.assertAlmostEqual(s["matched_more"], 1 / 3)
        self.assertAlmostEqual(s["matched_tie"], 1 / 3)
        self.assertAlmostEqual(s["product_rank"], 0.75 * 6 / 7)
        self.assertAlmostEqual(s["product_delta"], 2 / 7)
        mass, n, standard = common_support(joint)
        self.assertAlmostEqual(mass, s["overlap"])
        self.assertEqual(n, s["occupied_strata"])
        self.assertAlmostEqual(standard[1] - standard[0], s["matched_delta"])
        other = conditional(joint[::-1])
        self.assertAlmostEqual(other["product_rank"], 1 - s["product_rank"])
        self.assertAlmostEqual(other["product_delta"], -s["product_delta"])
        disjoint = np.zeros_like(joint)
        disjoint[0, 0, 0, 1] = disjoint[1, 0, 1, 1] = 1
        with self.assertRaises(ValueError):
            conditional(disjoint)

    def test_histogram_and_regions(self):
        from .regions import partition, summarize
        from .source import DOSES, REPS, LABELS
        from itertools import product

        valid = list(range(53))
        selected = [b + i for b in range(13, 38, 4) for i in (0, 1)]
        # Put the thirteenth inter-motif site before the last motif.
        selected[-2:] = [38, 39]
        a, b, c = partition(valid, selected, "reporter")
        self.assertEqual([len(a), len(b), len(c)], [14, 13, 26])
        self.assertEqual(sorted(a + b + c), valid)
        x = np.ones((3, 53), dtype=np.uint8)
        x[0, a] = x[1, b] = x[2, c] = 0
        data = {k: x for k in product(DOSES, REPS, LABELS)}
        row = summarize(data, valid, selected, "dedup", "reporter")[0]
        hist = np.array(row["counts"].split("|"), int).reshape(15, 14, 27)
        self.assertEqual(hist.sum(), 3)
        self.assertEqual(hist[14, 0, 0] + hist[0, 13, 0] + hist[0, 0, 26], 3)
        x[1, 5] = 2
        with self.assertRaises(ValueError):
            summarize(data, valid, selected, "dedup", "reporter")


class MissingRows(TestCase):
    def test_mixture_bound(self):
        from .bounds import score_bounds
        from itertools import product

        def rank(a, b):
            return np.mean([int(y > x) + 0.5 * int(y == x) for x, y in product(a, b)])

        x = [[0, 0, 2, 1], [0, 0, 1]]
        y = [[2, 1, 2, 2], [2, 1, 1]]
        gain = rank(*y) - rank(*x)
        self.assertEqual(score_bounds(gain, 0, 0), (gain, gain))
        lo, hi = score_bounds(gain, 1 / 4, 1 / 5)
        values = []
        for a_off, a_on, b_off, b_on in product((-1, 1, 3), repeat=4):
            before = rank(x[0] + [a_off], x[1] + [a_on])
            after = rank(y[0] + [b_off], y[1] + [b_on])
            values.append(after - before)
        self.assertAlmostEqual(min(values), lo)
        self.assertAlmostEqual(max(values), hi)

    def test_overlap_bound(self):
        from .regions import common_support
        from .bounds import radius
        from itertools import product

        x = np.array(
            [[[[10, 18], [7, 1]]], [[[11, 9], [5, 8]]], [[[20, 8], [8, 4]]]],
            dtype=float,
        )
        x[2, 0, 1, 1] = 0

        def calc(z):
            p, _, mu = common_support(z / z.sum(axis=(1, 2, 3), keepdims=True))
            return p, mu[1] - mu[0]

        w, original = calc(x)
        self.assertEqual(radius(1, w, dict.fromkeys(range(3), 0), 1, 0), 0)
        fractions = {i: 1 / (v.sum() + 1) for i, v in enumerate(x)}
        r = radius(1, w, fractions, 1, 0)
        self.assertLess(r, 0.5)
        for completion in product(range(4), repeat=3):
            z = x.copy()
            for i, t in enumerate(completion):
                z[i, 0, t // 2, t % 2] += 1
            _, new = calc(z)
            self.assertLessEqual(abs(original - new), r)


class Transfer(TestCase):
    def test_reporter_coordinates(self):
        from .location import blocks, grid, LO, HI

        positions = grid()
        self.assertEqual((LO, HI), (129, 188))
        groups = blocks(positions)
        self.assertEqual([positions[j] for j in groups["mapped"]], [152, 157, 183])
        self.assertEqual(set(groups["outside"]) - set(groups["below"]), {10})
        for a, b in [("outside", "mapped"), ("below", "with191")]:
            self.assertEqual(sorted(groups[a] + groups[b]), groups["all11"])

    def test_pattern_projection(self):
        from .location import project

        bits, _ = basis(4)
        w = np.arange(1, 17, dtype=float)
        dist = np.array([w, w[::-1]]) / w.sum()
        expected = dist.reshape(2, 2, 2, 2, 2).sum(axis=(2, 3)).reshape(2, 4)
        np.testing.assert_allclose(project(dist, bits, [0, 3]), expected)
        for bad in ([], [-1], [0, 0], [1, 0], [4]):
            with self.assertRaises(ValueError):
                project(dist, bits, bad)

    def test_no_privileged_pairs_in_subsets(self):
        from .location import designs

        bits, _ = basis(4)
        x = designs(4)["full"]
        self.assertEqual(x.shape, (16, 5 + 4 + 6))
        rng = np.random.default_rng(43)
        q = rng.random((2, 16))
        q /= q.sum(axis=1, keepdims=True)
        z = logistic(x, q)
        perm = bits[:, [0, 2, 1, 3]] @ [8, 4, 2, 1]
        np.testing.assert_allclose(logistic(x[perm], q), z, atol=1e-9)

    def test_holdouts_and_direction(self):
        from .transfer import fold, assess, doses

        # Only the four permitted training and four permitted held samples
        # exist. Forbid reading any unselected dose/replicate combination.
        arrays = {}
        for dose, rep in [(2, 1), (4, 1), (3, 2), (5, 2)]:
            for label in ["ON", "OFF"]:
                x = np.zeros((dose, 11), dtype=np.uint8)
                x[:, 0] = int(label == "OFF")
                arrays[dose, rep, label] = x
        n, t = fold(arrays, [], 1, 4)
        self.assertEqual(n, 16)
        for tag, (on, off) in doses(4).items():
            y = assess(t, on, off)
            self.assertEqual((y["n_on"], y["n_off"]), (on, off))
            self.assertEqual(y["paired_auc"], 1)
            self.assertEqual(y["baseline_auc"], 1)
        rev = {k: -v for k, v in t.items()}
        self.assertEqual(assess(rev, 2, 4)["paired_auc"], 0)

    def test_quadratic_against_direct_fit(self):
        from .transfer import apply

        bits, _ = basis(5)
        n = bits.shape[0]
        idx = [0, 3]
        counts = np.array([np.arange(n) + 1, np.arange(n)[::-1] + np.arange(n) % 7 + 1])
        observed = counts / counts.sum(axis=1, keepdims=True)
        weights = np.r_[-observed[0], observed[1]] / 2
        pred = apply(np.vstack([bits, bits]), weights, {"grid": bits}, idx)["grid"]
        x = 2.0 * bits - 1
        i, j = np.triu_indices(bits.shape[1], 1)

        def centered(u):
            return (u - u.mean(axis=1, keepdims=True)) / np.sqrt(u.shape[1])

        design0 = np.column_stack(
            [np.eye(6)[bits.sum(1)], np.eye(3)[bits[:, idx].sum(1)], centered(x)]
        )
        design1 = np.column_stack([design0, centered(x[:, i] * x[:, j])])
        for ys, features in zip(pred, [design0, design1], strict=True):
            np.testing.assert_allclose(
                ys, logistic(features, observed), atol=5e-5, rtol=0
            )

    def test_decision_requires_both_modes(self):
        from .check_transfer import decision, MODES, WIDTH

        clean = [
            dict(
                area=a,
                mode=m,
                contrast="low_on",
                paired_wins=4,
                baseline_wins=4,
                baseline_bits=0.99 if a == "spike" else 0.95,
                baseline_auc=0.5 if a == "spike" else 0.57,
                paired_bits=1.02 if a == "spike" else 0.94,
                paired_auc=0.49 if a == "spike" else 0.59,
                gain_bits=0.01,
                gain_auc=0.02,
            )
            for m in MODES
            for a in WIDTH
        ]

        def call():
            return next(
                x
                for x in decision(clean)
                if x["area"] == "whole" and x["model"] == "paired"
            )

        self.assertEqual(call()["pair_rescue"], 1)
        one = next(x for x in clean if x["area"] == "whole" and x["mode"] == "full")
        one["gain_bits"] = 0.0049
        self.assertEqual(call()["rescue"], 1)
        self.assertEqual(call()["pair_rescue"], 0)
        one["paired_wins"] = 3
        self.assertEqual(call()["rescue"], 0)
