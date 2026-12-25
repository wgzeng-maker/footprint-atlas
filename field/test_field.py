"""Known answers and brute-force alternatives for the independent data check."""

from itertools import combinations, product
import unittest

import numpy as np

import ranking
from signals import (
    divide,
    effects,
    held_scores,
    pilot_scores,
    rate_rows,
    recount,
    METHODS,
    OUTCOMES,
)


class Checks(unittest.TestCase):
    def test_holdout_is_disjoint_and_balanced(self):
        versions = np.repeat([0, 1], 40)
        directions = np.arange(80) % 2
        keys = np.arange(80)[::-1]
        first = divide(versions, directions, keys)
        second = divide(versions, directions, keys, last=True)
        for x, y in zip(first.pilot, second.pilot, strict=True):
            self.assertFalse(set(x) & set(y))
            self.assertEqual(len(x), 16)
            self.assertEqual(directions[x].sum(), 8)
            self.assertTrue(np.all(keys[x] < keys[y].min()))
        self.assertEqual(
            len(set(np.concatenate(first.forward + first.reverse + first.pilot))), 80
        )
        self.assertIsNone(divide(versions[:-12], directions[:-12], keys[:-12]))
        with self.assertRaisesRegex(ValueError, "Repeated"):
            divide(versions, directions, keys * 0)

    def test_hypothetical_quiet_change(self):
        x = np.array([[0, 0], [1, 1]])
        y = np.array([[1, 0], [0, 1]])
        scores = pilot_scores(x, y)
        self.assertEqual((scores["sites"], scores["pairs"]), (0, 1))
        for f, r, z in (((x, y), (x, y), 1), ((x, y), (y, x), -1)):
            out = held_scores(np.array([0, 64]), f, r)
            self.assertEqual(out["agreement"], z)
            self.assertEqual(out["protection"], 0)
            self.assertEqual(recount(f, r), z)

    def test_against_direct_equalities_and_covariances(self):
        x = np.array(list(product((0, 1), repeat=4)))
        for a, b in ((x[::3], x[2:]), (x[:2], x[-3:]), (x[::-1], x[::2])):
            site, d, e = effects(a, b, covariance=True)
            np.testing.assert_allclose(site, b.mean(0) - a.mean(0), atol=1e-15)
            for k, (i, j) in enumerate(combinations(range(4), 2)):

                def expected(z):
                    return (z[:, i] == z[:, j]).mean()

                self.assertAlmostEqual(d[k], expected(b) - expected(a))
                self.assertAlmostEqual(
                    e[k], 2 * (np.cov(b.T)[i, j] - np.cov(a.T)[i, j])
                )
            pos = np.array([0, 32, 63, 100])
            other = (x[4:11], x[5::2])
            out = held_scores(pos, (a, b), other)
            self.assertAlmostEqual(out["agreement"], recount((a, b), other))
            self.assertEqual(out["distant_pairs"], 2)

    def test_pilot_never_uses_later_calls(self):
        pos = np.arange(100)
        split = divide(np.repeat([0, 1], 36), np.arange(72) % 2, np.arange(72))
        calls = ((np.arange(72)[:, None] + pos) % 3 == 1).astype(int)
        before = rate_rows(pos, calls, split)
        calls[split.forward[1], :25] = -1
        calls[split.reverse[0], :] = 1
        after = rate_rows(pos, calls, split)
        self.assertEqual(after["check_sites"], 75)
        for col in METHODS:
            self.assertEqual(before[col], after[col])
        calls[split.forward[1], :37] = -1
        output = rate_rows(pos, calls, split)
        self.assertEqual(output["status"], "check_sites")
        self.assertNotIn("agreement", output)
        calls[split.pilot[0], :37] = -1
        self.assertEqual(rate_rows(pos, calls, split)["status"], "pilot_sites")
        with self.assertRaises(ValueError):
            effects(calls[:2], calls[2:4])

    def test_recount_is_invariant_to_row_order(self):
        x = np.array(list(product((0, 1), repeat=5)))
        f, r = (x[::5], x[::7]), (x[1:20], x[::-4])
        self.assertAlmostEqual(recount(f, r), recount((f[0][::-1], f[1]), r))

    def test_set_unchanged(self):
        from collect import FRESH

        self.assertEqual(len(FRESH), 18)
        self.assertTrue(set(FRESH).isdisjoint(["chr1", "chr3", "chr6", "chr20"]))


class Ranking(unittest.TestCase):
    def setUp(self):
        self.rows = []
        for n in range(10):
            self.rows.append(
                dict(
                    region=f"case{n}",
                    status="scored",
                    chromosome=f"chr{n // 3}",
                    **{k: float((n * (i + 2)) % 4) for i, k in enumerate(METHODS)},
                    **{k: float(n * (i + 1)) for i, k in enumerate(OUTCOMES)},
                )
            )

    def test_dense_ties(self):
        table, ranks = ranking.ranking(self.rows)
        row = next(t for t in table if t["method"] == "window")
        self.assertEqual((row["slots"], row["tied"], row["tied_kept"]), (4, 10, 4))
        self.assertEqual([r["window"] for r in ranks], list(range(1, 11)))

    def test_weighted_against_list_replication(self):
        copies = np.array(
            [[2, 3, 2, 0, 1, 1, 0, 1, 1, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 2]]
        )
        results = ranking.rerank(self.rows, copies)
        for weights, answer in zip(copies, results, strict=True):
            data = [
                row for row, n in zip(self.rows, weights, strict=True) for _ in range(n)
            ]
            slots = ranking.choose_k(len(data), ranking.DEFAULT)
            for j, method in enumerate(ranking.RULES):
                keep = (
                    data
                    if method == "uniform"
                    else sorted(data, key=lambda r: (-r[method], r["region"]))[:slots]
                )
                expected = [np.mean([r[k] for r in keep]) for k in OUTCOMES]
                np.testing.assert_allclose(expected, answer[j])

    def test_chromosome_out(self):
        names, fixed, omitted, boot = ranking.resample(self.rows, n=11)
        self.assertEqual(boot.shape, (11, 6, 4))
        for name, omitted_row in zip(names, omitted, strict=True):
            keep = [r for r in self.rows if r["chromosome"] != name]
            self.assertAlmostEqual(
                omitted_row[-1, 0], np.mean([r["agreement"] for r in keep])
            )
        self.assertEqual(fixed[-1, 0], 4.5)

    def test_shortlist(self):
        with self.assertRaises(ValueError):
            ranking.prepared(self.rows[:1])
        self.assertEqual(ranking.choose_k(790, ranking.DEFAULT), 287)
        self.assertEqual(ranking.prepared(self.rows[::-1]), self.rows)


if __name__ == "__main__":
    unittest.main()
