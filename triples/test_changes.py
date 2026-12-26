"""Cross-check every panel calculation against an explicit small experiment."""

from collections import Counter
from itertools import combinations, permutations
from math import prod
import unittest

import numpy as np

from footprint_atlas import triple_scan as scan, triples as tr, triple_change as tc
from . import change_panel as cp


def histogram(v, idx):
    items = Counter(tuple(b) for b in v[:, idx])
    return np.array([items[t] for t in tr.WORDS])


def examples(v, idx, blocks):
    if not blocks:
        h = histogram(v, idx)
        return [prod(int(h[k]) for k in word) for word in (tr.EVEN, tr.ODD)]
    c = [histogram(v[j : j + 16], idx) for j in range(0, 64, 16)]
    return [
        sum(
            prod(int(c[i][k]) for i, k in enumerate(order))
            for order in permutations(word)
        )
        for word in (tr.EVEN, tr.ODD)
    ]


class TestChanges(unittest.TestCase):
    def test_pilot_only(self):
        w = scan.demo()
        grid = scan.shapes.prepare(w, minimum=1)
        m = cp.Panel()
        p = scan.select(grid, [1], 50, m)
        self.assertTrue(p[1]["spaced"].which == (0, 1, 2))
        self.assertEqual(p[1]["nearby"].count, 0)
        detail = list(scan.rows(w, grid, p, 50))[0]["example"]
        self.assertTrue(detail["repeat"])
        self.assertEqual(detail["observed"]["complete"], 58)
        held = grid.versions[1, 64:].copy()
        grid.versions[1, 64:] = grid.versions[0, 64:]
        grid.versions[0, 64:] = held
        same = scan.select(grid, [1])
        self.assertEqual(p, same)
        self.assertFalse(list(scan.rows(w, grid, same, 50))[0]["example"]["repeat"])

    def test_restrictions(self):
        r = scan.run([scan.demo()], "demo", edit="demo-A40T", sites=[12, 86, 164])
        self.assertTrue(r["manual"])
        self.assertEqual(r["panels"][0]["band"], "manual")
        with self.assertRaises(ValueError):
            scan.run([scan.demo()], "demo", edit="demo-A40T", sites=[86, 12, 164])
        with self.assertRaises(ValueError):
            scan.run([scan.demo()], "demo", edit="demo-A40T", sites=[12, 85, 164])
        with self.assertRaises(ValueError):
            scan.run([scan.demo()], "demo", sites=[12, 86, 164])

    def test_constant_and_duplication(self):
        w = scan.demo()
        w.predictions["WT"][:] = w.predictions["A40T"]
        r = scan.run([w], "demo")["panels"][0]
        self.assertEqual((r["tied"], r["example"]), (1, None))
        r = scan.run([w], "demo", guard=35)["panels"][0]
        self.assertEqual((r["triples"], r["example"]), (0, None))

    def test_only_pairs_in_features(self):
        a = np.array([15, 1, 1, 15, 1, 15, 15, 1])
        np.testing.assert_array_equal(cp.lower(a[:, None]), cp.lower(a[::-1, None]))
        self.assertTrue(tc.contrast(a[:, None], a[::-1, None])[0][0] > 0)

    def test_cross_half_signs(self):
        rng = np.random.default_rng(711)
        x = rng.integers(2, size=(2, 192, 7))
        y = np.arange(7) * 20
        grid = scan.shapes.Grid("fixture", ("WT", "tag"), 5, y, 0, x, None)
        panel = cp.Panel()
        picked = scan.select(grid, [1], 30, panel)
        ref = panel.collect("W00", "chr8")
        beta = rng.normal(0, 0.1, size=len(cp.COLUMNS))
        for r in ref:
            num = den = matches = 0
            best = []
            loss = 0.0
            for idx in combinations(range(7), 3):
                if (min(np.diff(y[list(idx)])) >= 30) != (r.band == "spaced"):
                    continue
                a, b = [histogram(v[:64], idx)[:, None] for v in x]
                q, raw, _ = tc.contrast(a, b)
                best.append((abs(q[0]), idx))
                cols = np.r_[(cp.lower(b) - cp.lower(a))[:, 0], q, raw, np.sign(q)]
                pred = beta @ cols
                used = 0
                for i, j in ((64, 128), (128, 64)):
                    even, odd = examples(x[0, i : i + 64], idx, r.view == "blocks")
                    plus, minus = examples(x[1, j : j + 64], idx, r.view == "blocks")
                    pos = even * minus
                    neg = odd * plus
                    num += (pos - neg) * int(np.sign(q[0]))
                    den += pos + neg
                    used += pos + neg
                    loss += pos * (1 - pred) ** 2 + neg * (1 + pred) ** 2
                matches += int(used > 0)
            self.assertEqual(
                (r.numerator, r.denominator, r.informative), (num, den, matches)
            )
            self.assertAlmostEqual(
                1 - 2 * beta @ r.target + beta @ r.gram @ beta, loss / den
            )
            self.assertEqual(picked[1][r.band].which, max(best, key=lambda z: z[0])[1])


if __name__ == "__main__":
    unittest.main()
