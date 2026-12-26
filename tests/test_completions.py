"""Check the lower guarantees and the actual integer completions independently."""

from itertools import product
import io
import random
import unittest

from footprint_atlas import completions as c
from footprint_atlas import matching


def fill(word):
    return ["".join(bits) for bits in product(*["01" if s == "?" else s for s in word])]


def enumerate_pairs(first, second, omit):
    for records in product(*(fill(w) for w in first + second)):
        scores = [
            int(y[-1]) - int(x[-1])
            for x in records[: len(first)]
            for y in records[len(first) :]
            if x[:-1] == y[:-1] and (not omit or "0" in x[:-1])
        ]
        yield sum(scores), len(scores), scores.count(1), scores.count(-1)


class CompletionTests(unittest.TestCase):
    def test_all_assignments(self):
        pool = ["".join(x) for x in product("01?", repeat=3)]
        rng = random.Random(2039)
        unique = 0
        for _ in range(255):
            a = ["00" + rng.choice("01?"), *rng.choices(pool, k=2)]
            b = ["00" + rng.choice("01?"), *rng.choices(pool, k=2)]
            rows = [(x[:2], x[-1], a.count(x), b.count(x)) for x in set(a + b)]
            left, right, idx = c.prepare(rows)
            rough = matching.binary(rows)
            for skip in (True, False):
                low = c.bound(left, right, idx if skip else None)
                vals = list(enumerate_pairs(a, b, skip))
                self.assertIn(
                    (low["attained_net"], low["attained_matches"]),
                    {z[:2] for z in vals},
                )
                exact = min(v / n for v, n, _, _ in vals)
                self.assertLessEqual(low["lower"], exact + 1e-12)
                self.assertGreaterEqual(low["attained"], exact - 1e-12)
                self.assertLessEqual(low["guaranteed_wins"], min(x[2] for x in vals))
                self.assertGreaterEqual(low["loss_ceiling"], max(x[3] for x in vals))
                if not skip:
                    self.assertLessEqual(
                        rough["lower"] - 1 / c.BASIS, low["lower"] + 1e-10
                    )
                    self.assertGreaterEqual(
                        low["guaranteed_wins"], rough["guaranteed_wins"]
                    )
                    self.assertLessEqual(low["loss_ceiling"], rough["possible_losses"])
                unique += len(vals)
        self.assertGreater(unique, 10000)

    def test_one_read_cannot_be_both(self):
        rows = [("0", "0", 1, 1), ("1", "0", 0, 1), ("?", "1", 1, 0)]
        before = matching.binary(rows)
        self.assertAlmostEqual(before["lower"], -2 / 3)
        after = c.bound(*c.prepare(rows)[:2])
        self.assertEqual(after["lower"], -0.5)
        self.assertEqual(after["attained"], -0.5)
        self.assertEqual(after["decision"], "negative_possible")

    def test_symmetric_sign_and_ambiguity(self):
        for early, late, sign in [
            ("1", "0", "negative"),
            ("0", "1", "positive"),
            ("0", "0", "zero"),
            ("?", "?", "both_signs"),
            ("1", "?", "zero_possible"),
        ]:
            sample = "pattern,outcome,early,late\n"
            if early == late:
                sample += f"10,{early},10,10\n"
            else:
                sample += f"10,{early},10,0\n10,{late},0,10\n"
            rec = matching.from_csv(io.StringIO(sample), consistent=True)["consistent"]
            self.assertEqual(rec["decision"], sign)
            self.assertEqual(rec["lower"], rec["feasible_low"])
            self.assertEqual(rec["upper"], rec["feasible_high"])
        empty = matching.from_csv(
            io.StringIO("pattern,outcome,early,late\n?,0,1,5\n"), consistent=True
        )
        self.assertNotIn("consistent", empty)

    def test_witness_keys(self):
        cells = [("00", "1", 2, 3), ("1?", "0", 5, 2), ("?0", "?", 1, 2)]
        a, b, _ = c.prepare(cells)
        chosen = {}
        c.feasible(a, b, record=chosen)
        self.assertEqual(set(chosen["early"]), {("1?", 0), ("?0", 1)})
        self.assertEqual(set(chosen["late"]), {("1?", 0), ("?0", 0)})
        for records in chosen.values():
            for (key, _), completed in records.items():
                self.assertIn(completed, fill(key))
        x, y, _ = c.prepare([("00", "0", 1, 1), ("??", "1", 1, 1)], ordered=True)
        c.feasible(x, y, record=chosen)
        self.assertIn(chosen["early"]["??", 1], ("00", "10", "11"))

    def test_no_ambiguity(self):
        rows = [("01", "0", 3, 1), ("01", "1", 2, 4)]
        t = c.bound(*c.prepare(rows)[:2])
        self.assertEqual(t["lower"], 0.4)
        self.assertEqual(t["lower"], t["attained"])
        self.assertEqual(t["guaranteed_wins"], 12)
        self.assertEqual(t["loss_ceiling"], 2)

    def test_unknown_outcomes(self):
        t = c.bound(*c.prepare([("0", "?", 20, 30)])[:2])
        self.assertEqual((t["lower"], t["attained"]), (-1, -1))
        self.assertEqual(c.choices("1??0", True), (1, 2, 3))
        with self.assertRaises(ValueError):
            c.choices("01?", True)

    def test_safety_and_empty(self):
        with self.assertRaises(ValueError):
            c.prepare([("0", "0", 10**9, 10**9)])
        with self.assertRaises(ValueError):
            c.prepare([("?" * 26, "1", 1, 1)])
        with self.assertRaises(ValueError):
            c.bound(*c.prepare([("?", "0", 1, 3)])[:2])
        with self.assertRaises(ValueError):
            c.bound(*c.prepare([("1", "1", 1, 1)]))
        with self.assertRaises(ValueError):
            c.prepare([("0", "0", 0, 3)])
