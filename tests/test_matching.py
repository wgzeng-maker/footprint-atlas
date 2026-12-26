"""Independent enumeration of the ambiguity and technical checks."""

from collections import Counter
import io
from itertools import permutations, product
import json
from math import exp, prod
from pathlib import Path
import random
from statistics import fmean
import subprocess
import sys
import tempfile
import unittest
from footprint_atlas import matching as m


def expand(word):
    return {"".join(z) for z in product(*[s if s != "?" else "01" for s in word])}


def entries(a, b):
    return [(x[:-1], x[-1], a.count(x), b.count(x)) for x in set(a + b)]


class MatchingTests(unittest.TestCase):
    def test_possible_pairs(self):
        for width in range(1, 5):
            pats = ["".join(x) for x in product("10?", repeat=width)]
            allowed = [expand(x) for x in pats]
            expected = set()
            for i, a in enumerate(allowed):
                for j, b in enumerate(allowed):
                    if a & b:
                        expected.add((i, j, len(a | b) == 1))
            self.assertEqual(expected, set(m.compatible(pats, pats)))

    def test_many_positions(self):
        unknown = "?" * 2048
        a, b = "1" * 2048, "0" * 2048
        self.assertEqual(
            list(m.compatible([unknown, b], [a, b])),
            [(0, 0, False), (0, 1, False), (1, 1, True)],
        )

    def test_all_missing_completions(self):
        rng = random.Random(4241)
        pool = ["".join(x) for x in product("01?", repeat=3)]
        visits = 0
        for _ in range(120):
            first = ["010", *rng.choices(pool, k=2)]
            second = ["011", *rng.choices(pool, k=2)]
            r = m.binary(entries(first, second))
            for six in product(*(expand(s) for s in first + second)):
                vals = [
                    int(y[-1]) - int(x[-1])
                    for x in six[:3]
                    for y in six[3:]
                    if x[:-1] == y[:-1]
                ]
                self.assertTrue(r["lower"] - 1e-12 <= fmean(vals) <= r["upper"] + 1e-12)
                self.assertTrue(
                    r["forced_fraction"] <= len(vals) / 9 <= r["possible_fraction"]
                )
                self.assertTrue(
                    r["guaranteed_wins"] <= vals.count(1)
                    and r["possible_losses"] >= vals.count(-1)
                )
                visits += 1
        self.assertGreater(visits, 1000)

    def test_subset_extremes(self):
        for forced in ((0,), (-3, 1), (2, 3, 3)):
            optional = (-1, -3, 0, 1, 2, 3, 3)
            vals = [
                fmean(forced + tuple(v for v, b in zip(optional, mask) if b))
                for mask in product((0, 1), repeat=len(optional))
            ]
            self.assertAlmostEqual(
                min(vals), m.endpoint(Counter(forced), Counter(optional))
            )
            self.assertAlmostEqual(
                max(vals), m.endpoint(Counter(forced), Counter(optional), upper=True)
            )

    def test_against_all_one_to_one_pairings(self):
        a = ["00", "01", "10"]
        b = ["00", "11", "01", "01"]

        def factor(x, y, scale):
            s = int(y[1]) - int(x[1]) if x[0] == y[0] else 0
            return 1 + scale * s

        average = fmean(
            prod(factor(x, y, scale) for x, y in zip(a, p))
            for scale in m.GRID
            for p in permutations(b, len(a))
        )
        calc = m.binary(entries(a, b))
        self.assertLessEqual(exp(calc["log_e_lower"]), average)
        # Exact expectation under an unchanged conditional law, with different pattern frequencies.
        early = [("00", 0.4), ("01", 0.4), ("10", 0.16), ("11", 0.04)]
        late = [("00", 0.1), ("01", 0.1), ("10", 0.64), ("11", 0.16)]
        total = 0
        for sample in product(early, early, late, late):
            reads = [x for x, p in sample]
            prob = prod(p for x, p in sample)
            total += prob * exp(m.binary(entries(reads[:2], reads[2:]))["log_e_lower"])
        self.assertLessEqual(total, 1.0 + 1e-10)
        self.assertAlmostEqual(m.log_evidence(0, 0, 2, 3), 0)

    def test_rare_groups_get_small_weights(self):
        r = m.binary(
            [("1", "0", 90, 0), ("1", "1", 0, 90), ("0", "0", 0, 10), ("0", "1", 10, 0)]
        )
        self.assertAlmostEqual(r["complete_effect"], 80 / 82)
        self.assertAlmostEqual(r["dominant_share"], 81 / 82)
        self.assertEqual(r["lower"], r["upper"])
        self.assertAlmostEqual(r["lower"], 80 / 82)
        self.assertEqual(r["matched_complete"], 8200)

    def test_impossible_or_optional_only(self):
        for x, p in (("0", 0), ("?", 1)):
            r = m.binary([(x, "?", 1, 0), ("1", "1", 0, 1)])
            self.assertEqual(r["possible_fraction"], p)
            self.assertIsNone(r["lower"])
            self.assertIsNone(r["upper"])
            self.assertIsNone(r["complete_effect"])
        r = m.binary([("0", "?", 1, 1)])
        self.assertEqual((r["lower"], r["upper"]), (-1, 1))

    def test_malformed_inputs(self):
        for data in (
            [],
            [("0", "0", 1.1, 1)],
            [("0", "0", True, 1)],
            [("0", "1", 1, 1)] * 2,
            [("0", "2", 1, 1)],
            [("", "1", 0, 1)],
            [("1", "1", 0, 1)],
            [("b", "0", 1, 1)],
            [("00", "1", 1, 1), ("0", "1", 1, 1)],
        ):
            with self.assertRaises(ValueError):
                m.binary(data)
        for s in (
            "",
            "pattern,early,late,outcome\n",
            "pattern,outcome,early,late\n1,1,-1,2\n",
        ):
            with self.assertRaises(ValueError):
                m.from_csv(io.StringIO(s))
        with self.assertRaises(ValueError):
            m.log_evidence(11, 0, 2, 5)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "groups.csv"
            p.write_text("pattern,outcome,early,late\n10,0,5,1\n10,1,0,4\n1?,0,1,1\n")
            args = [sys.executable, "-S", "-m", "footprint_atlas", "match", str(p)]
            res = json.loads(subprocess.check_output(args + ["--json"]))
            self.assertAlmostEqual(res["complete_effect"], 0.8)
            self.assertLess(res["lower"], 0.8)
            self.assertIn("incomplete calls", subprocess.check_output(args, text=True))
