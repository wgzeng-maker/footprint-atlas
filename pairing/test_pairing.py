"""Brute-force read-pair counts and an explicit finite-state chain."""

from itertools import combinations, product
import unittest
import numpy as np
from . import challenge, features as f, study


class PairTests(unittest.TestCase):
    def test_shuffles_and_scores(self):
        rng = np.random.default_rng(29)
        matrix = rng.integers(0, 2, (50, 30))
        ij = np.triu_indices(30, 1)
        q = challenge.shuffled(matrix, ij, rng)
        keys = challenge.buckets(11 * (ij[1] - ij[0]), matrix.mean(axis=0), ij)
        changed = challenge.permute(q, keys, rng)
        self.assertFalse(np.array_equal(changed, q))
        for k in np.unique(keys):
            np.testing.assert_array_equal(
                np.sort(changed[keys == k]), np.sort(q[keys == k])
            )
        w = np.ones(3) / 3
        y = np.array([0, 1, 0.5])
        errors = challenge.measures(w, y, np.array([0, 1, 0.5]))
        self.assertAlmostEqual(errors[0], 0.25 / 3)
        self.assertAlmostEqual(errors[1], -(2 * np.log(0.999) + np.log(0.5)) / 3)
        self.assertAlmostEqual(errors[2], 2.5 / 3)

    def test_read_pairs(self):
        rng = np.random.default_rng(1253)
        x = rng.choice([-1, 0, 1], p=[0.15, 0.3, 0.55], size=(26, 16))
        x[:2, :] = -1
        x[2, :] = 1
        ij = np.triu_indices(x.shape[1], 1)
        for key, q in f.observed(x, ij).items():
            for a, (i, j) in enumerate(zip(*ij, strict=True)):
                records = []
                for row in x:
                    if min(row[i], row[j]) < 0:
                        continue
                    if key == "spanning" and (
                        not (row[:i] >= 0).any() or not (row[j + 1 :] >= 0).any()
                    ):
                        continue
                    other = [v for t, v in enumerate(row) if v >= 0 and t not in (i, j)]
                    if key == "balanced" and len(other) < 10:
                        continue
                    grp = (
                        min(4, 5 * sum(other) // len(other))
                        if key == "balanced"
                        else None
                    )
                    records.append((row[i], row[j], grp))
                self.assertEqual(q.reads[a], len(records))
                answers = [
                    u == v
                    for (u, v, k), (p, r, lvl) in combinations(records, 2)
                    if u != p and v != r and k == lvl
                ]
                self.assertEqual(q.same[a], sum(answers))
                self.assertEqual(q.split[a], len(answers) - sum(answers))

    def test_chain_by_enumeration(self):
        rng = np.random.default_rng(36)
        x = rng.choice([0, 1], size=(23, 6), p=(0.2, 0.8))
        x[:, 1] = 1
        ij = np.triu_indices(6, 1)
        p, direct, chain, load = f.predicted(x, ij)

        def tab(i, j):
            return (
                np.bincount(2 * x[:, i] + x[:, j], minlength=4).reshape(2, 2) + 0.5
            ) / (len(x) + 2)

        def prob(code):
            size = p[0] if code[0] else 1 - p[0]
            for i in range(5):
                counts = tab(i, i + 1)[code[i]]
                size *= counts[code[i + 1]] / counts.sum()
            return size

        probabilities = {bits: prob(bits) for bits in product((0, 1), repeat=6)}
        self.assertAlmostEqual(sum(probabilities.values()), 1)
        for k, (i, j) in enumerate(zip(*ij, strict=True)):
            table = np.zeros((2, 2))
            for z, mass in probabilities.items():
                table[z[i], z[j]] += mass
            for y, truth in [(direct[k], tab(i, j)), (chain[k], table)]:
                w = truth[0, 0] * truth[1, 1]
                self.assertAlmostEqual(y, w / (w + truth[0, 1] * truth[1, 0]))
            other = np.delete(x, [i, j], axis=1).sum(1)
            observed = (
                0
                if 0 in (other.std(), x[:, i].std(), x[:, j].std())
                else np.corrcoef(x[:, i], other)[0, 1]
                * np.corrcoef(x[:, j], other)[0, 1]
            )
            self.assertAlmostEqual(load[k], observed)

    def test_margins_and_direction(self):
        a = np.tile([[0, 0], [1, 1]], (15, 1))
        b = np.tile([[1, 0], [0, 1]], (15, 1))
        p = np.array([3, 63])
        ij = np.triu_indices(2, 1)
        qa = f.observed(a, ij)["all"]
        qb = f.observed(b, ij)["all"]
        self.assertEqual((qa.target[0], qb.target[0]), (1, 0))
        _, z, cols = f.features(p, a, ij)
        _, y, _ = f.features(p, b, ij)
        np.testing.assert_array_equal(z[:, cols["profile"]], y[:, cols["profile"]])
        self.assertGreater(z[0, -3], 0.99)
        self.assertLess(y[0, -3], 0.01)
        for x in (a, b):
            self.assertEqual(f.observed(x, ij)["balanced"].total[0], 0)
        with self.assertRaises(ValueError):
            f.features(p[::-1], a, ij)
        with self.assertRaises(ValueError):
            f.predicted(a - 1, ij)

    def test_no_test_labels_in_fit(self):
        rng = np.random.default_rng(46)

        def example(name, chrom):
            return f.make(
                name,
                chrom,
                np.arange(16) * 17,
                rng.integers(0, 2, (150, 16)),
                rng.integers(0, 2, (98, 16)),
            )

        a, b = example("W01", "chr8"), example("W02", "chr16")
        extra = example("R01", "chr16")

        def scores():
            return {chrom: coef for chrom, coef, n in study.fits([a, b, extra], True)}

        before = scores()
        for r in (b, extra):
            r.counts["all"].same[:] = 0
        after = scores()
        np.testing.assert_array_equal(before["chr16"], after["chr16"])
        self.assertGreater(np.linalg.norm(before["chr8"] - after["chr8"]), 0)
        np.testing.assert_array_equal(
            after["chr16"], list(study.fits([a, b], True))[1][1]
        )

    def test_ridge_by_direct_solution(self):
        rng = np.random.default_rng(217)
        w = rng.random(25)
        w /= w.sum()
        x = rng.normal(size=(25, 6))
        x[:, 0] = 9
        y = rng.random(25)
        m = study.Moments(w @ x, x.T @ (w[:, None] * x), w @ y, (w * y) @ x)
        b = study.coefficients([m], np.arange(x.shape[1]))
        z = x[:, 1:] - w @ x[:, 1:]
        z /= np.sqrt(w @ (z * z))
        coeff = np.linalg.lstsq(
            np.vstack((np.sqrt(w[:, None]) * z, np.eye(5) * np.sqrt(study.RIDGE))),
            np.r_[np.sqrt(w) * (y - w @ y), np.zeros(5)],
            rcond=None,
        )[0]
        np.testing.assert_allclose(b[0] + x @ b[1:], w @ y + z @ coeff, atol=1e-9)
        self.assertEqual(b[1], 0)

    def test_read_loss(self):
        y = np.array([0.2, 0.6])
        p = np.array([0.17, 0.51])
        w = np.array([0.5, 0.5])
        binary = [1, 0, 0, 0, 0, 1, 1, 1, 0, 0]
        self.assertAlmostEqual(
            study.brier(w, y, p), np.mean((np.repeat(p, 5) - binary) ** 2)
        )
        draws = study.stratified(["a", "b", "b", "b"])
        self.assertTrue(((draws == 0).sum(1) == 1).all())
