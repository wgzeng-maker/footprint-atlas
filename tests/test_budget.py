"""Pilot isolation, cost accounting and separate follow-up from saved predictions."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import unittest

from footprint_atlas import budget as b, budget_cli as cli, data, store, letters
from triage.flags import data as read, OUT
from tests.test_letters import panel, block, run


def fixture(n=192):
    z = panel()
    for t, s in z["windows"][0]["samples"].items():
        pair = s["model"][:2]
        s["model"] = [pair[i % 2] for i in range(n)]
    return z


class Schedule(unittest.TestCase):
    def test_upper_bound_over_all_subsets(self):
        for sizes in product((1, 2, 3), repeat=4):
            windows = "AABC"
            for audit in range(5):
                cap = b.audit_cost(Counter(sizes), audit, 3)
                exact = max(
                    sum(sizes[k] for k in sel) + len({windows[k] for k in sel})
                    for sel in combinations(range(4), audit)
                )
                self.assertGreaterEqual(cap, exact)
        with self.assertRaisesRegex(ValueError, "Too few"):
            b.audit_cost(Counter(), 1, 0)

    def test_audit_inside_cap(self):
        # Multiple costs and availability of a common original.
        for cost in range(3, 15):
            for seed in range(8):
                units = [
                    [dict(window=w) for _ in range(n)]
                    for w, n in zip("AABC", [1, 2, 3, 1])
                ]
                if cost < 7:
                    with self.assertRaisesRegex(ValueError, "Insufficient"):
                        b.allocate(units, cost, 2, seed)
                    continue
                k, pay, reserve = b.allocate(units, cost, 2, seed)
                self.assertLessEqual(pay + reserve, cost)
                self.assertEqual(sum(g[0]["decision"] == "audit" for g in units), 2)
                self.assertEqual(sum(g[0]["decision"] == "priority" for g in units), k)
                for g in units:
                    self.assertEqual(len({(r["decision"], r["rank"]) for r in g}), 1)
                for chosen in combinations(units[k:], 2):
                    selected = units[:k] + list(chosen)
                    self.assertLessEqual(
                        sum(map(len, selected))
                        + len({g[0]["window"] for g in selected}),
                        cost,
                    )

    def test_pilot_does_not_use_future_rows(self):
        for unit in ("edit", "base"):
            cfg = b.Options(unit=unit, guard=-1)
            short = b.plan([block(fixture(16))], cfg)
            w = block(fixture())
            for matrix in w.predictions.values():
                matrix[16:] = -1
            self.assertEqual(short, b.plan([w], cfg))
            w.predictions["a"][0, 1] ^= 1
            self.assertNotEqual(short, b.plan([w], cfg))
            rows = list(b.assignments(short))
            self.assertEqual(
                sum(t["additional"] for t in rows), short["cost"]["follow"]
            )
            self.assertLessEqual(short["cost"]["total"], short["cost"]["cap"])
            self.assertEqual(
                len(rows), len({(r["window"], r["version"]) for r in rows})
            )

    def test_peak_tie(self):
        def item(v, mean, site, peak):
            return dict(peak16=peak, mean=str(mean), window="w", site=site, version=v)

        seq = [
            item("c", F(1, 7), 12, 3),
            item("b", F(1, 7), 8, 3),
            item("e", F(1, 6), 8, 3),
            item("a", F(1, 9), 9, 4),
        ]
        self.assertEqual("".join(r["version"] for r in sorted(seq, key=b.key)), "aebc")

    def test_unresolved(self):
        z = fixture()
        z["windows"][0]["samples"]["a"]["model"][0] = "?00"
        w = block(z)
        p = b.plan([w], b.Options(unit="base"))
        self.assertEqual(p["cost"]["unresolved"], 2)
        self.assertEqual(
            {r["reason"] for r in p["records"]},
            {"incomplete_group", "missing_pilot_calls"},
        )
        self.assertEqual(list(b.assignments(p)), [])
        d, lookup = b.letter_map([w], p, True)
        self.assertEqual(lookup["tiny", 15]["result"], "unresolved")
        self.assertEqual(d["rows"][0]["status"], "unresolved")
        self.assertFalse(d["rows"][0].get("blocks"))
        p = b.plan([w], b.Options())
        self.assertEqual(p["cost"]["unresolved"], 1)
        self.assertEqual(
            b.plan([block(fixture(15))], b.Options())["cost"]["unresolved"], 2
        )
        self.assertEqual(
            b.plan([block(fixture())], b.Options(guard=11))["cost"]["unresolved"], 2
        )

    def test_changed_grids_opt_in(self):
        z = fixture()
        for t, base in [("a", "A"), ("b", "T")]:
            s = z["windows"][0]["samples"][t]
            s["dna"] = "G" + base + z["windows"][0]["samples"]["WT"]["dna"][2:]
            s["model"] = [x[1:] for x in s["model"]]
            s["observed"] = []
        w = block(z)
        self.assertEqual(
            b.plan([w], b.Options(unit="base", guard=-1))["cost"]["unresolved"], 2
        )
        p = b.plan([w], b.Options(unit="base", guard=-1, shared=True, percent=100))
        self.assertEqual(p["cost"]["advanced"], 2)
        self.assertEqual(b.letter_map([w], p, False)[0]["rows"][0]["sites"], [5, 9])

    def test_eligibility_and_capping(self):
        w = block(fixture())
        for bad in [
            dict(percent=0),
            dict(guard=-2),
            dict(percent=120),
            dict(unit="other"),
            dict(audit=-1),
        ]:
            with self.assertRaises(ValueError):
                b.Options(**bad)
        with self.assertRaisesRegex(ValueError, "cannot cover"):
            b.plan([w], b.Options(percent=2))
        with self.assertRaisesRegex(ValueError, "Too few"):
            b.plan([w], b.Options(unit="base", audit=2))
        self.assertEqual(
            b.plan([w], b.Options(unit="base", percent=100))["cost"]["total"], 192 * 3
        )
        # Under a 128-row no-pilot baseline even a 100% cap may not buy every 16+128 edit.
        self.assertEqual(
            b.plan([w], b.Options(unit="edit", percent=100))["cost"]["total"],
            16 * 3 + 128 * 2,
        )

    def test_held_outcomes_do_not_fill_missing(self):
        w = block(fixture(144))
        p = b.plan([w], b.Options(percent=100, audit=1))
        z = b.evaluate([w], p, False)
        self.assertEqual(Counter(r["check"] for r in z), {"complete": 1, "withheld": 1})
        w.predictions["WT"][16, 0] = -1
        z = b.evaluate([w], p, False)
        a = b.audits(p, z)[0]
        self.assertEqual(a["missing"], 1)
        self.assertEqual((a["low"], a["high"]), (0, 2))
        z = b.evaluate([block(fixture(143))], p, False)
        self.assertEqual(
            Counter(t["check"] for t in z), {"few_draws": 1, "withheld": 1}
        )

    def test_partial_base(self):
        w = block(fixture())
        p = b.plan([w], b.Options(percent=100))
        z = list(b.bases(p))[0]
        self.assertEqual(z["coverage"], "partial")
        self.assertEqual(z["advanced"], 1)
        p = b.plan([w], b.Options(unit="base", percent=75))
        replay, comparison = b.letter_map([w], p, True)
        check, planned = b.letter_map([w], p, False)
        self.assertEqual(planned["tiny", 15]["result"], "withheld")
        self.assertEqual(comparison["tiny", 15]["result"], "repeated")
        self.assertEqual(replay, check)
        self.assertEqual(check["rows"][0]["status"], "deferred")

    def test_letter_audit_keeps_missing_units(self):
        records = [
            dict(window="w", site=i, decision=d)
            for i, d in enumerate(("priority", "audit", "audit", "defer", "defer"))
            for _ in range(2)
        ]
        lookup = {
            ("w", i): dict(result=v)
            for i, v in enumerate(
                ("failed", "repeated", "unknown", "withheld", "withheld")
            )
        }
        a = b.letter_audit(dict(records=records), lookup)
        self.assertEqual(
            (a["pool"], a["sample"], a["audited_hits"], a["missing"]), (4, 2, 1, 1)
        )
        self.assertIsNone(a["estimate"])
        self.assertEqual((a["low"], a["high"]), (1, 4))

    def test_cli_resume(self):
        with TemporaryDirectory() as d:
            root = Path(d)
            src, plan, resume, rep = [
                root / k for k in ("private.json", "plan", "resume", "replay")
            ]
            src.write_text(json.dumps(fixture(16)))
            run(
                "budget",
                "--input",
                src,
                "--unit",
                "base",
                "--percent",
                100,
                "--out",
                plan,
            )
            self.assertNotIn("private.json", (plan / "budget.json").read_text())
            self.assertNotIn("GCTTGCTT", (plan / "budget.json").read_text())
            self.assertFalse((plan / "checks.csv").exists())
            self.assertIn("Only the first 16", run("show", plan))
            self.assertIn("largest change", run("show", plan, "tiny-b"))
            self.assertIn("rank", run("show", plan, "--window", "tiny"))
            src.write_text(json.dumps(fixture()))
            run("budget", "--input", src, "--resume", plan, "--out", resume)
            self.assertIn("Funded follow-up", run("show", resume))
            self.assertIn("Repeated in both", run("show", resume / "letters"))
            self.assertNotIn("reserve", letters.load(resume / "letters")["rows"][0])
            run(
                "budget",
                "--input",
                src,
                "--unit",
                "base",
                "--percent",
                100,
                "--replay",
                "--out",
                rep,
            )
            self.assertEqual(cli.read(rep)["checks"], cli.read(resume)["checks"])
            self.assertEqual(cli.read(rep)["plan"], cli.read(plan)["plan"])
            for more in [
                ("--panel", "R"),
                ("--resume", plan, "--percent", 90),
                ("--resume", rep),
                ("--out", rep),
                ("--resume", resume),
                ("--resume", plan, "--guard", 1),
            ]:
                run("budget", "--input", src, *more, error=True)
            run("show", rep, "--site", 15, error=True)
            run("show", rep, "unknown", error=True)
            f = fixture()
            f["windows"][0]["samples"]["b"]["model"][0] = "000"
            src.write_text(json.dumps(f))
            self.assertIn(
                "Pilot changed",
                run("budget", "--input", src, "--resume", plan, error=True),
            )
            (plan / "followup.csv").write_text("oops")
            self.assertIn(
                "changed", run("budget", "--input", src, "--resume", plan, error=True)
            )
            (resume / "letters" / "positions.csv").write_text("changed")
            with self.assertRaises(ValueError):
                store.verify(resume)


class Archive(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.blocks = data.checked(data.files("archive"), "predicted")

    def test_actual_decisions_and_outcomes(self):
        labels = {r["edit"]: r for r in read(OUT / "flags.csv.gz")}
        truth = read(OUT / "delivery_edits.csv.gz")
        meta = read(OUT / "delivery.csv")
        for panel_code in "RW":
            blocks = [w for w in self.blocks if w.name[0] == panel_code]
            for unit in ("edit", "base"):
                cfg = b.Options(unit=unit, panel=panel_code)
                p = b.plan(blocks, cfg)
                s = next(
                    r
                    for r in meta
                    if r["trial"] == "first16"
                    and r["mode"] == unit
                    and r["group"] == panel_code
                )
                expected = {
                    r["edit"]
                    for r in truth
                    if r["mode"] == unit
                    and r["trial"] == "first16"
                    and r["group"] == panel_code
                    and r["advanced"] == "1"
                }
                self.assertEqual(
                    {r["edit"] for r in p["records"] if b.requested(r)}, expected
                )
                self.assertEqual(p["cost"]["total"], int(s["draws"]))
                self.assertEqual(p["cost"]["full"], int(s["baseline"]))
                self.assertEqual(
                    sum(z["coverage"] == "full" for z in b.bases(p)),
                    int(s["multi_kept"]),
                )
                self.assertEqual(
                    sum(z["coverage"] == "partial" for z in b.bases(p)),
                    int(s["partial"]),
                )
                if unit == "edit":
                    decisions = b.evaluate(blocks, p, True)
                    for row in decisions:
                        for k in ("pair10", "within_bc", "within_cb"):
                            self.assertEqual(row[k], bool(int(labels[row["edit"]][k])))
                elif panel_code == "R":
                    doc, lookup = b.letter_map(blocks, p, True)
                    self.assertEqual(
                        sum(r["status"] == "repeated" for r in doc["rows"]), 3
                    )
                    self.assertEqual(sum("blocks" in r for r in doc["rows"]), 139)
                    self.assertEqual(len(lookup), 203)

    def test_audit_budget_reuse(self):
        blocks = [w for w in self.blocks if w.name[0] == "R"]
        for unit in ("base", "edit"):
            cfg = b.Options(panel="R", unit=unit, audit=15)
            p = b.plan(blocks, cfg)
            self.assertEqual(b.plan(blocks, cfg), p)
            self.assertEqual(p["cost"]["audited"], 15)
            self.assertEqual(
                p["cost"]["total"],
                sum(t["additional"] for t in b.assignments(p)) + p["cost"]["pilot"],
            )
