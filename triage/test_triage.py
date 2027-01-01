"""Unit and archive checks. Standard library only."""

from collections import defaultdict, Counter
from fractions import Fraction as F
from decimal import Decimal
from itertools import product, combinations, combinations_with_replacement
import unittest

from . import (
    allocation,
    budget,
    design,
    direct,
    flags,
    frontier,
    limits,
    risk,
    siblings,
    transfer,
)
from .flags import data, OUT


class Pilot(unittest.TestCase):
    def test_direction_and_missing_priors(self):
        items = [
            design.Candidate("R00", "T1107A", Decimal("-4.41"), False),
            design.Candidate("R00", "T1107G", Decimal("-4.86"), False),
            design.Candidate("R00", "T1107C", None, False),
        ]
        self.assertEqual(design.representative(list(reversed(items))), items[0])
        seen = []

        def observe(item, a, n):
            seen.append((item.tag, a, n))
            return F(1, 7), F(1, 2)

        for k in ("motif", "loss_first16", "alpha_last16", "all_first16"):
            seen.clear()
            result = design.measure_position(items, k, observe)
            if k == "motif":
                self.assertEqual(seen, [])
            elif k == "all_first16":
                self.assertEqual(len(seen), 3)
            else:
                self.assertEqual(result, (F(1, 7),))
                self.assertEqual(
                    seen, [("T1107A", 48 if k == "alpha_last16" else 0, 16)]
                )
        self.assertEqual(
            design.order({1108: items, 1107: items}, "loss_first16", observe),
            {1107: 1, 1108: 2},
        )

    def test_disjoint_batches(self):
        w = {10: 0, 30: 0, 90: 0}
        a = {10: 0, 30: (2**64 - 1), 90: 0}
        item = design.Candidate("R", "T50A", None, False)
        panel = {"WT": w, item.tag: a}
        self.assertEqual(design.pilot({"R": panel}, item, 0, 16), (F(1, 3), 1))
        with self.assertRaises(ValueError):
            design.pilot({"R": panel}, item, 49, 16)
        self.assertEqual(flags.screen(panel, item.tag)[0]["pair10"], 0)
        a[30] |= (2**128 - 1) << 64
        hits = flags.screen(panel, item.tag)[0]
        self.assertEqual(hits["pair10"], 2)
        self.assertEqual(hits["pair20"], 2)
        self.assertEqual(design.pilot({"R": panel}, item, 0, 16), (F(1, 3), 1))
        self.assertEqual(transfer.pick(panel, item.tag), (10, 30, -64))
        self.assertEqual(transfer.check(panel, item.tag, (10, 30, 0)), (-64, -64, 0))

    def test_exact_conditional(self):
        def bits(n):
            return 2**n - 1, n

        same = bits(32)
        other = ((2**32 - 1) << 32, 32)
        self.assertEqual(flags.conditional(same, other, same, same), (1024, 1024))
        self.assertEqual(flags.conditional(same, other, same, bits(64)), (1024, 1024))
        self.assertEqual(flags.conditional(same, bits(0), same, bits(64)), (0, 1))
        self.assertEqual(flags.conditional(bits(15), other, same, same), (0, 1))

    def test_counts_are_sign_sensitive(self):
        self.assertFalse(direct.above(-7, 7))
        self.assertFalse(direct.above(-6, -7))
        self.assertTrue(direct.above(-7, -7))
        with self.assertRaises(ValueError):
            siblings.network([dict(edit="x", left=1, right=2, b=7, c=-7)])
        self.assertEqual(direct.recheck({}, "R", "a", "b", []), (0, {}))
        self.assertEqual(direct.erosion([0, 1, 1, 0], [1, 0, 0, 1]), 2)

    def test_rounded_quota_and_expectation(self):
        panel = {
            i: ({"loss_first16": i}, Counter(edits=i, pair10=i % 2))
            for i in range(1, 6)
        }
        total, kept = budget.counts(panel, "loss_first16", 2)
        self.assertEqual(total["baseline"], 128 * 16)
        self.assertEqual(
            (kept["positions"], kept["edits"], kept["pilot"], kept["follow"]),
            (3, 6, 96, 896),
        )
        _, uniform = budget.counts(panel, "random", 2)
        choices = list(combinations(panel, 3))
        self.assertEqual(
            uniform["pair10"],
            F(sum(sum(i % 2 for i in x) for x in choices), len(choices)),
        )
        self.assertEqual(uniform["edits"], 9)
        self.assertEqual(uniform["pilot"], 0)

    def test_audit(self):
        for n in range(1, 8):
            for bad in range(n + 1):
                for k in range(n + 1):
                    cases = list(combinations(range(n), k))
                    p = F(sum(all(i >= bad for i in row) for row in cases), len(cases))
                    self.assertEqual(risk.escape(n, bad, k), p)
                if bad:
                    m = risk.minimum(n, bad - 1)
                    self.assertLessEqual(risk.escape(n, bad, m), F(1, 20))
                    self.assertGreater(risk.escape(n, bad, m - 1), F(1, 20))
        self.assertEqual(
            [risk.minimum(100, k) for k in (0, 1, 2, 5, 10, 100)],
            [95, 78, 63, 39, 23, 0],
        )
        with self.assertRaises(ValueError):
            risk.escape(5, 7, 1)

    def test_three_site_theorem(self):
        # Three binary calls permit only four patterns of pair agreement.
        universe = {
            (int(a == b), int(a == c), int(b == c))
            for a, b, c in product((0, 1), repeat=3)
        }
        self.assertEqual(len(universe), 4)
        for n in range(1, 7):
            vectors = {
                tuple(map(sum, zip(*q)))
                for q in combinations_with_replacement(universe, n)
            }
            worst = min(
                max(limits.room(i, j, n) for i, j in zip(x, y))
                for x in vectors
                for y in vectors
            )
            self.assertEqual(worst, (n + 2) // 3)
        self.assertEqual(max(limits.room(64, j, 64) for j in (21, 21, 22)), 22)


class Replay(unittest.TestCase):
    def test_population(self):
        rows = data(OUT / "pilots.csv")
        self.assertEqual(len(rows), 742)
        self.assertEqual(sum(r["first"] == "1" for r in rows), 505)
        self.assertEqual(sum(r["context"] == "direct" for r in rows), 0)
        self.assertEqual(
            sum(r["window"].startswith("R") and r["first"] == "0" for r in rows), 236
        )
        held = data(OUT / "flags.csv.gz")
        self.assertEqual(sum(int(r["pairs"]) for r in held), 2610262)
        self.assertEqual(
            sum(int(r["pair10"]) for r in held), len(data(OUT / "pairs.csv.gz"))
        )
        for group, cases in (("R", 56), ("W", 40)):
            self.assertEqual(
                sum(int(r["pair10"]) > 0 and r["edit"].startswith(group) for r in held),
                cases,
            )

    def test_outcomes(self):
        budgeted = data(OUT / "budget.csv")
        z = next(
            r
            for r in budgeted
            if r["method"] == "loss_first16"
            and r["quarter"] == "2"
            and not r["omitted"]
        )
        self.assertEqual(
            [
                int(z[k])
                for k in (
                    "draws",
                    "baseline",
                    "keep_pair10",
                    "keep_sib_pair10",
                    "keep_within_bc",
                    "keep_within_cb",
                )
            ],
            [33232, 57472, 45, 19, 23, 31],
        )
        self.assertEqual(
            sum(
                int(r["clears"] or 0) for r in budgeted if r["method"] == "loss_first16"
            ),
            0,
        )
        t = data(OUT / "transfer.csv")[0]
        self.assertEqual(
            [
                int(t[k])
                for k in (
                    "flagged",
                    "shared",
                    "quiet",
                    "quiet_flagged",
                    "no_flag_but_sibling",
                )
            ],
            [27, 17, 160, 4, 9],
        )
        u = data(OUT / "one_pair_summary.csv")[0]
        self.assertEqual(
            [float(u[k]) for k in ("n", "target_hits", "expected_nearest")],
            [236, 10, 9.5],
        )
        directs = data(OUT / "direct.csv")
        r = next(r for r in directs if r["target"] == "R04-T1107G")
        self.assertEqual(
            [
                int(r[k])
                for k in (
                    "kept",
                    "flagged",
                    "direct_matches",
                    "small_first",
                    "extra_matched",
                    "extra_split",
                    "extra_direct_n",
                    "exceptions_twice",
                )
            ],
            [0, 154, 117, 104, 108, 74, 0, 0],
        )
        self.assertEqual(r["extra_direct_matched"], "")
        self.assertEqual(
            sum(
                r["kept"] == "0"
                and int(r["flagged"]) > 0
                and r["target"].startswith("R04")
                for r in directs
            ),
            6,
        )

    def test_prefixes(self):
        raw = data(OUT / "prefixes.csv.gz")
        table = data(OUT / "frontier.csv")
        for s in table:
            if s["omitted"]:
                continue
            same = [
                r for r in raw if (r["group"], r["method"]) == (s["group"], s["method"])
            ]
            self.assertEqual(len(same), int(same[-1]["prefix"]) + 1)
            feasible = [r for r in same if int(r["draws"]) * 4 <= 3 * int(r["full"])]
            self.assertEqual(s["prefix"], feasible[-1]["prefix"])
            for r in same:
                self.assertEqual(
                    int(r["draws"]),
                    int(r["pilot"]) + 128 * (int(r["edits"]) + int(r["regions"])),
                )
                good = all(
                    int(r[k]) > 0 and 10 * int(r["keep_" + k]) >= 9 * int(r[k])
                    for k in frontier.required(r["group"], r["method"])
                )
                self.assertEqual(int(good), int(r["enough"]))
        counts = Counter(
            r["method"] for r in table if r["group"] == "R" and r["enough"] == "1"
        )
        self.assertEqual(counts, {"absolute": 6, "all": 1, "individual": 3})
        self.assertEqual(
            [
                r["omitted"]
                for r in table
                if r["method"] == "absolute" and r["enough"] == "0"
            ],
            ["R00", "R01", "R04", "R07", "R09"],
        )

    def test_unseen_prefix(self):
        groups = defaultdict(list)
        for r in data(OUT / "pilots.csv"):
            if r["window"].startswith("R"):
                groups[r["window"], int(r["offset"])].append(r)
        flags = {r["edit"]: r for r in data(OUT / "flags.csv.gz")}
        empty = {k: dict.fromkeys(frontier.ENDPOINTS, "0") for k in flags}
        for m in frontier.GLOBAL:
            actual = list(frontier.curve(groups, m, flags, "R", ""))
            blank = list(frontier.curve(groups, m, empty, "R", ""))
            self.assertEqual([r["draws"] for r in actual], [r["draws"] for r in blank])
            self.assertFalse(any(r["enough"] for r in blank))
            if m == "individual":
                continue
            n = frontier.summary(actual)["prefix"]
            picked = allocation.choose(groups, m, "fixed_draws", 57472 * 3 // 4)
            self.assertEqual(picked, {k for k, g in frontier.order(groups, m)[:n]})

    def test_more(self):
        z = data(OUT / "followup.csv")
        missed = [r for r in z if not int(r["primary"])]
        self.assertEqual(Counter(r["again"] for r in missed), {"0": 3, "1": 4, "": 4})
        self.assertEqual(
            [r["edit"] for r in z if all(r[k] == "0" for k in frontier.GLOBAL)],
            ["R02-A1392C", "R02-A1392T"],
        )
        w = data(OUT / "witnesses.csv")
        self.assertEqual(min(int(r["minimum"]) for r in w), 48)
        self.assertEqual(
            [sum(int(r[k]) for r in w) for k in ("deferred", "untried")], [216, 116]
        )
