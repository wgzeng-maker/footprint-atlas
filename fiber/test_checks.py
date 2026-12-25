"""Independent small-case tests of the measurement and ranking diagnostics."""

import itertools
import unittest

import numpy as np

import observed
import scales
from stability import null_mean, scores, shuffled
from triage import endpoints, rank


class EmpiricalTests(unittest.TestCase):
    def test_orthogonal_bands_with_large_gaps(self):
        rng = np.random.default_rng(3)
        pos = np.array([1, 3, 46, 47, 48, 250, 712, 890, 895, 900])
        x = rng.normal(size=(7, len(pos)))
        pieces = np.stack([v for w, v in scales.bands(x, pos)])
        np.testing.assert_allclose(pieces.sum(axis=0), x, atol=1e-13)
        for a, b in itertools.combinations(pieces, 2):
            np.testing.assert_allclose((a * b).sum(axis=1), 0, atol=1e-13)
        np.testing.assert_allclose((pieces**2).sum(), (x**2).sum())

    def test_scale_gain_has_correct_sign(self):
        c = np.tile(np.arange(1024) % 2, (20, 1))
        version = np.repeat([0, 1], 10)
        c[10:] = 1 - c[10:]
        p = np.array([c[0], c[-1]]) * 10 - 5
        item = dict(calls=c, version=version, rev=np.arange(20) % 2)
        a = scales.decompose("toy", item, p)
        self.assertEqual(a[-1]["measured"], 1)
        self.assertGreater(a[-1]["gain"], 0.99)
        self.assertEqual(sum(r["gain"] for r in a[:-1]), 0)
        self.assertLess(scales.decompose("toy", item, -p)[-1]["gain"], 0)

    def test_every_small_table(self):
        for width, fn in ((4, observed.site_tests), (8, observed.pair_tests)):
            cells = np.array(list(itertools.product(range(3), repeat=width)))
            p, bound = observed.tails(cells)
            truth = np.asarray([fn(row) for row in cells], float)
            np.testing.assert_allclose([p, bound], truth.T, rtol=1e-12)

    def test_realistic_tables(self):
        for width, fn in ((4, observed.site_tests), (8, observed.pair_tests)):
            trials = np.random.default_rng(42).multinomial(
                168, np.full(width, 1 / width), 500
            )
            trial = np.vstack([trials, 168 * np.eye(width, dtype=int)])
            p, b = observed.tails(trial)
            exact = np.array([fn(row) for row in trial], float)
            np.testing.assert_allclose([p, b], exact.T, rtol=1e-12)

    def test_conditional_on_depth(self):
        rng = np.random.default_rng(109)
        c = rng.integers(-1, 2, size=(160, 7))
        c[:, 5] = -1
        v = rng.integers(2, size=len(c))
        for kind in ("site", "pair"):
            pos, rows = observed.tables(dict(version=v, calls=c), kind)
            self.assertEqual(len(pos), 6 if kind == "site" else 15)
            for col, row in zip(pos, rows, strict=True):
                expected = [
                    sum((v == allele) & (c[:, col] == word).all(axis=1))
                    for allele in (0, 1)
                    for word in itertools.product(range(2), repeat=len(col))
                ]
                self.assertEqual(row.tolist(), expected)

    def test_exact_permutation_expectation(self):
        x = np.random.default_rng(171).integers(2, size=(7, 9)).astype(float)
        v = np.array([1, 1, 0, 1, 0, 1, 0])
        groups = [np.arange(3), np.arange(3, 7)]
        labels = []
        answer = []
        for a, b in itertools.product(groups[0], itertools.combinations(groups[1], 2)):
            ref = np.zeros(7, dtype=bool)
            ref[[a, *b]] = True
            labels.append(ref)
            y = x[ref].mean(0) - x[~ref].mean(0)
            left, right = [x[g][ref[g]].mean(0) - x[g][~ref[g]].mean(0) for g in groups]
            m = left.mean() * right.mean()
            answer.append(
                [
                    (y * y).mean(),
                    y.mean() ** 2,
                    y.var(),
                    (left * right).mean(),
                    m,
                    (left * right).mean() - m,
                ]
            )
        calc = scores(x, np.array(labels), groups)
        np.testing.assert_allclose(calc.T, answer, atol=2e-14)
        self.assertAlmostEqual(null_mean(x, v, groups), calc[0].mean())
        draws = shuffled(v, groups, np.random.default_rng(21), 500)
        self.assertEqual(draws[0].tolist(), (v == 0).tolist())
        self.assertEqual(set(map(tuple, draws)), set(map(tuple, labels)))

    def test_constant_signal_and_complete_mask(self):
        c = np.ones((24, 11))
        c[0, 0] = -1
        item = {"version": np.arange(24) % 2, "rev": np.arange(24) // 12, "calls": c}
        n, t = observed.randomization(item, np.random.default_rng(478), 100)
        self.assertEqual(n, 10)
        np.testing.assert_allclose(t, 0, atol=1e-14)

    def test_ranking_has_no_measured_input(self):
        seqs = ("A" * 2048, "A" * 1024 + "T" + "A" * 1023)
        x = np.tile(np.array([0, 1] * 10 + [0, 1] * 10)[:, None], (1, 1024))
        data = dict(seqs=seqs, version=np.repeat([0, 1], 20), calls=x)
        pred = np.ones((2, 1024))
        pred[0, :50] = 2
        a = endpoints(data, pred)
        x[:20, :] = 1
        x[20:, :] = 0
        b = endpoints(data, pred)
        self.assertEqual(a["predicted"], b["predicted"])
        self.assertLess(a["corrected"], 0)
        self.assertEqual(b["corrected"], 1)
        self.assertEqual(b["counted"], 1003)
        results, records = rank(
            [
                dict(region=f"X{i:02}", predicted=0.0, corrected=float(i < 11))
                for i in reversed(range(44))
            ]
        )
        self.assertEqual(records[0]["region"], "X00")
        for key in ("difference", "lower", "upper", "omit_low", "omit_high"):
            self.assertEqual(results[key], 1)
