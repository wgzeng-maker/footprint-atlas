"""Small exact calculations, leakage guards and comparisons to known optima."""

from fractions import Fraction as F
from itertools import combinations, product, permutations
import unittest
from unittest.mock import patch

from footprint_atlas.thresholds import bounds
from . import grid
from .certify import unpack
from .mouse import training, predict
from .study import forecast, point
from .sensitivity import fit


def example():
    return [
        grid.Point(*(F(v, 10) for v in (a, b, c, c)))
        for a, b, c in ((4, 4, 1), (4, 6, 3), (6, 4, 3), (6, 6, 3))
    ]


def witness(lp, primal, dual):
    return lp.check(unpack(primal, len(lp.cost)), unpack(dual, len(lp.rows)))


class Ranks(unittest.TestCase):
    def test_rectangle(self):
        pts = example()
        self.assertEqual(grid.pair_error(pts), 0)
        self.assertFalse(grid.chain([p.rates for p in pts]))
        lp = grid.program(pts)
        x = "0=3/20 1=1/10 2=3/20 3=1/10 5=1/10 6=3/20 7=1/10 8=3/20 9=1/20"
        y = "5=-1/4 8=-1/4 10=-1/4 11=-1/4"
        self.assertEqual(witness(lp, x, y), F(1, 20))
        for bad1, bad2 in [
            (x.replace("0=3/20", "0=2/20"), y),
            (x, ""),
            (x, y.replace("-1/4", "1/4")),
        ]:
            with self.assertRaises(ValueError):
                witness(lp, bad1, bad2)

    def test_hidden_corner(self):
        pts = example()[:3]
        t = (F(3, 5),) * 2
        self.assertEqual(grid.envelope(pts, t, 0), (F(3, 10), F(1, 2)))
        x = "0=1/10 1=1/5 2=1/10 3=1/5 6=1/10 8=3/10"
        self.assertEqual(
            witness(grid.program(pts, t, 0), x, "5=-1 8=-1 10=-1"), F(1, 2)
        )
        self.assertEqual(
            witness(grid.program(pts, t, 0, True), x, "4=-1 9=-1"), -F(1, 2)
        )

    def test_all_pairs_at_small_depth(self):
        tables = [h for h in product(range(4), repeat=4) if 0 < sum(h) <= 3]
        for x, y in product(tables, repeat=2):
            p, q = point(x), point(y)
            self.assertTrue(grid.chain([q.rates, p.rates]))
            forced = abs(bounds(x, y).forced)
            self.assertEqual(2 * grid.pair_error([p, q]), forced)
            a, b = grid.envelope([p], q.rates, 0)
            self.assertEqual(max(a - q.low, q.low - b, 0), forced)

    def test_chain_with_ties(self):
        self.assertTrue(grid.chain([(1, 1), (2, 3), (2, 2), (3, 3)]))
        self.assertTrue(grid.chain([(1, 3), (2, 1), (2, 2), (3, 1)]))
        self.assertFalse(grid.chain([(1, 1), (2, 3), (3, 2)]))

    def test_unknowns(self):
        h = (1, 2, 2, 1, 1, 1, 1, 1, 2)
        self.assertEqual(point(h), grid.Point(F(1, 2), F(1, 2), F(1, 6), F(1, 6)))
        self.assertEqual(
            point(h, True), grid.Point(F(1, 2), F(1, 2), F(1, 12), F(1, 3))
        )
        with self.assertRaises(ValueError):
            point((0, 0, 0, 0, 1, 1, 1, 1, 2))

    def test_invalid(self):
        for a, b, lo, hi in ((1, 1, 0, 1), (0, 0, 0, 1), (0, 0, 0.0, 0), (1, 0, 1, 0)):
            with self.assertRaises(ValueError):
                grid.Point(a, b, lo, hi)
        for code in ("1=2 1=2", "-1=2", "0=0", "0=2/4"):
            with self.assertRaises(ValueError):
                unpack(code, 2)


class Holdout(unittest.TestCase):
    def test_same_base_and_guard(self):
        tags = ["A100C", "A100G", "G105C", "G106A", "C130A", "C125G"]
        self.assertEqual(training(tags, "A100C", (111, 120)), ["WT", "C130A", "G105C"])
        with self.assertRaises(ValueError):
            predict(
                "demo",
                (0, 0),
                "A100G",
                {"WT": (1, 0, 0, 1), "A100C": (1, 1, 0, 1)},
                None,
            )

    def test_no_leakage(self):
        counts = {j: (1, 1, 1, j + 1) for j in range(10)}
        with self.assertRaises(ValueError):
            forecast("demo", counts, 3, 3, (0, 0), None)
        del counts[9]
        with patch("series.study.ranges", return_value=(0, {})):
            _, _, pred, n = forecast("demo", counts, 9, 9, (F(1, 2), F(1, 2)), None)
            self.assertEqual(n, 0)
            self.assertEqual(pred["mean_odds"], pred["motif_odds"])

    def test_two_omissions(self):
        for k in range(2, 9):
            idx = set(range(10)) - {k - 1, k}
            values = {i: 2 * i + 1 for i in idx}
            p = fit(values, k)
            self.assertAlmostEqual(p["line"][0], 2 * k - 1)
            self.assertAlmostEqual(p["line"][1], 2 * k + 1)
            self.assertEqual(p["nearest"], (2 * k - 3, 2 * k + 3))
            self.assertEqual(p["motif"], (k - 1, k + 11))
            self.assertEqual(p["motif"], p["cut" + str(k)])
            with self.assertRaises(ValueError):
                fit(dict(values) | {k: 0}, k)


class Solver(unittest.TestCase):
    def value(self, lp):
        from .solve import solve

        return lp.check(*solve(lp))

    def test_known_rectangle(self):
        self.assertEqual(self.value(grid.program(example())), F(1, 20))

    def test_equal_endpoints(self):
        for t in product((F(0), F(1)), repeat=2):
            p = grid.Point(*t, min(t), min(t))
            self.assertEqual(self.value(grid.program([p, p])), 0)
            self.assertEqual(self.value(grid.program([p, p], t, 0, True)), -min(t))

    def test_permutations(self):
        # All couplings of three uniform bins are mixtures of permutations.
        # The four proper cumulative masses for each pure permutation are sharp.
        rates = list(product((F(1, 3), F(2, 3)), repeat=2))
        for order in permutations(range(3)):
            pts = []
            for a, b in rates:
                q = F(sum(i < a * 3 and j < b * 3 for i, j in enumerate(order)), 3)
                pts.append(grid.Point(a, b, q, q))
            self.assertEqual(self.value(grid.program(pts)), 0)
            for subset in combinations(pts, 3):
                self.assertTrue(grid.chain([p.rates for p in subset]))
                self.assertEqual(self.value(grid.program(subset)), 0)

    def test_duplicate_thresholds(self):
        pts = [grid.Point(F(1, 2), F(1, 2), q, q) for q in (0, F(1, 2))]
        self.assertEqual(self.value(grid.program(pts)), F(1, 4))
        self.assertEqual(grid.pair_error(pts), F(1, 4))
