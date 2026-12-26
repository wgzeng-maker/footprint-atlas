"""Cross-check empirical mean bounds by enumerating all polytope vertices."""

import io
from contextlib import redirect_stdout, redirect_stderr
from itertools import product
import json
from pathlib import Path
from random import Random
import tempfile
import unittest

from footprint_atlas import cli, mixture

HEADER = ",".join(mixture.COLUMNS) + "\n"


def vertices(rows):
    # A plane cut through a cube has a vertex with at most one free coordinate.
    total = sum(n for n, _, _, _ in rows)
    target = sum(m * v for _, _, m, v in rows if m)
    result = []
    for j, (_, _, m, _) in enumerate(rows):
        if m == 0:
            continue
        for fixed in product((0.0, 1.0), repeat=len(rows) - 1):
            z = list(fixed)
            z.insert(j, 0.0)
            z[j] = (target - sum(x * r[2] for x, r in zip(z, rows))) / m
            if -1e-12 <= z[j] <= 1 + 1e-12:
                result.append(sum(x * r[0] for x, r in zip(z, rows)) / total)
    return min(result), max(result)


class MixtureTests(unittest.TestCase):
    def test_extrema_with_absent_cells(self):
        rng = Random(83)
        for n in range(1, 7):
            for _ in range(25):

                def group():
                    count = rng.randrange(7)
                    return count, (rng.randrange(5) / 4 if count else None)

                rows = [(*group(), *group()) for j in range(n)]
                if not sum(r[0] for r in rows) or not sum(r[2] for r in rows):
                    continue
                a = mixture.compare(rows)
                lo, hi = vertices(rows)
                self.assertAlmostEqual(a["first_lo"], lo)
                self.assertAlmostEqual(a["first_hi"], hi)
                b = mixture.compare([(m, v, n, u) for n, u, m, v in rows])
                self.assertEqual(b["compatible"], a["compatible"])
                self.assertAlmostEqual(b["within"], -a["within"])
                self.assertAlmostEqual(b["unmatched"], -a["unmatched"])
                self.assertAlmostEqual(a["within"] + a["unmatched"], a["difference"])
                self.assertLessEqual(abs(a["unmatched"]), 1 - a["shared"] + 1e-12)
                self.assertLessEqual(a["within_lo"], a["within"] + 1e-12)
                self.assertGreaterEqual(a["within_hi"], a["within"] - 1e-12)

    def test_compatibility_is_weaker_than_measured_equality(self):
        # Identical two overall means are compatible with a constant rule.
        # The observed condition-specific means are different.
        v = mixture.compare([(80, 0.5, 20, 0.0), (20, 0.0, 80, 0.5)])
        self.assertTrue(v["compatible"])
        self.assertAlmostEqual(v["difference"], 0.0)
        u = mixture.compare([(80, 0.5, 20, 0.4), (20, 0.2, 80, 0.3)])
        self.assertTrue(u["compatible"])
        self.assertAlmostEqual(u["within"], 0.0)
        t = mixture.compare([(80, 0.55, 20, 0.4), (20, 0.2, 80, 0.3)])
        self.assertTrue(t["compatible"])
        self.assertAlmostEqual(t["within"], 0.01)

    def test_mean_constraint_can_be_stricter_than_total_variation(self):
        r = mixture.compare([(60, 0.07, 40, 0.0), (40, 0.0, 60, 0.0)])
        self.assertLess(r["difference"], 1 - r["shared"])
        self.assertFalse(r["compatible"])
        self.assertEqual(r["first_hi"], 0.0)

    def test_empty_support(self):
        r = mixture.compare([(1, 1.0, 0, None), (0, None, 2, 0.0)])
        self.assertTrue(r["compatible"])
        self.assertEqual((r["shared"], r["within"], r["unmatched"]), (0.0, 0.0, 1.0))
        self.assertEqual((r["first_lo"], r["first_hi"]), (0.0, 1.0))

    def test_sparse_is_conservative(self):
        data = [(95, 1.0, 98, 0.5), (5, 0.1, 2, 0.9)]
        v = mixture.compare(data, 3)
        self.assertAlmostEqual(v["within_lo"], 0.475 - 0.02)
        self.assertAlmostEqual(v["within_hi"], 0.475 + 0.02)
        self.assertAlmostEqual(v["sparse"], 0.02)
        self.assertAlmostEqual(mixture.compare(data, 2)["sparse"], 0.0)

    def test_refuse_bad_inputs(self):
        for bad in (
            [],
            [(0, None, 0, None)],
            [(0, 0.0, 20, 0.4)],
            [(2, None, 2, 0.4)],
            [(2, float("nan"), 2, 0.2)],
            [(-2, 0.4, 1, 0.8)],
            [(1, 0.2, 1, 1.01)],
            [(0.5, 0.2, 1, 0.4)],
            [(True, 0.4, 1, 0.6)],
        ):
            with self.assertRaises(ValueError):
                mixture.compare(bad)
        for v in (
            "",
            "A,1,0,0,\n",
            "A,1,1,2,0\nA,1,1,3,0\n",
            "A,0,0,1,1\n",
            ",1,1,2,0\n",
            "A,-1,0,1,1",
            "A,1,0,1,1,2\n",
            "A,1,0,1\n",
        ):
            with self.assertRaises(ValueError):
                mixture.from_csv(io.StringIO(HEADER + v))
        with self.assertRaises(ValueError):
            mixture.compare([(1, 0.5, 1, 0.1)], 0)

    def test_terminal(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "counts.csv"
            p.write_text(HEADER + "xx,1,0.5,1,0.7\n")
            buf = io.StringIO()
            with redirect_stdout(buf):
                cli.main(["mixture", str(p), "--json"])
            self.assertFalse(json.loads(buf.getvalue())["compatible"])
            with redirect_stdout(buf):
                cli.main(["mixture", str(p)])
            self.assertIn("Given the second mean", buf.getvalue())
            with self.assertRaises(SystemExit), redirect_stderr(io.StringIO()):
                cli.main(["mixture", str(p), "--min-count", "0"])
