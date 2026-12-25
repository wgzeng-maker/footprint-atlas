"""Input contracts, exports and checks tying the research notes to saved results."""

import csv
import json
import re
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET

import numpy as np

import export_pairs
from saved import HERE, ROOT, load, measured, tails
from motif import annotation, matrix
import triage
from hidden.audit import rows
from hidden.terminal import counts
from paired_scan import priority


class Workflow(unittest.TestCase):
    def demo(self):
        return list(triage.eligibility.supplied(None))

    def test_pilot_ignores_all_later_calls(self):
        windows = self.demo()
        before = triage.decide(windows)
        for w in windows:
            for name in w.draws:
                w.draws[name] = w.draws[name][:64]
        self.assertEqual(triage.decide(windows), before)
        picks = {r["version"]: r for r in before}
        self.assertEqual(picks["reverse"]["decision"], "pair")
        self.assertEqual(picks["reverse"]["peak"], 0.0)
        self.assertEqual(picks["reverse"]["pair"], 1.0)
        self.assertEqual(picks["lost"]["reason"], "grid_changed")
        self.assertEqual(sum(r["decision"] == "audit" for r in before), 1)
        self.assertTrue(
            all(r["decision"] != "audit" for r in triage.decide(windows, audit=0))
        )

    def test_explicit_unknowns(self):
        w = self.demo()[0]
        w.draws["same"][0, 0] = -1
        self.assertEqual(triage.evaluate(w, "same")["reason"], "missing_pilot_calls")
        self.assertEqual(export_pairs.examine(w, "same")[0]["status"], "missing_calls")
        w.draws["reverse"] = w.draws["reverse"][:63]
        self.assertEqual(triage.evaluate(w, "reverse")["reason"], "few_draws")
        self.assertEqual(export_pairs.examine(w, "reverse")[0]["status"], "few_draws")
        self.assertEqual(triage.evaluate(w, "same", guard=2048)["reason"], "few_sites")
        with self.assertRaises(ValueError):
            triage.decide([w], audit=1.01)
        with self.assertRaises(ValueError):
            triage.decide([w], pair_points=float("nan"))

    def test_preview_to_export(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "panel.json"
            path.write_text(json.dumps(triage.eligibility.demo()))
            dest = Path(folder) / "results"
            summary = export_pairs.export(triage.eligibility.supplied(path), dest)
            self.assertEqual(summary["graphs"], 1)
            self.assertEqual(summary["unresolved"], 2)
            graph = ET.parse(dest / "test-reverse.graphml").getroot().find("{*}graph")
            self.assertEqual(graph.get("edgedefault"), "undirected")
            self.assertEqual(len(graph.findall("{*}edge")), summary["links"])
            with (dest / "links.csv").open() as f:
                links = list(csv.DictReader(f))
            self.assertTrue(all(abs(float(row["check_shift"])) == 1 for row in links))
            self.assertTrue(all(row["whole_quiet"] == "1" for row in links))
            with self.assertRaises(FileExistsError):
                export_pairs.export(self.demo(), dest)
            with self.assertRaises(FileExistsError):
                triage.save(links, dest / "links.csv")

    def test_empty_graph_and_json_checks(self):
        with TemporaryDirectory() as folder:
            doc = triage.eligibility.demo()
            doc["windows"][0]["samples"].pop("reverse")
            path = Path(folder) / "input.json"
            path.write_text(json.dumps(doc))
            dest = Path(folder) / "out"
            q = export_pairs.export(triage.eligibility.supplied(path), dest)
            self.assertEqual(q["links"], 0)
            self.assertEqual(len((dest / "links.csv").read_text().splitlines()), 1)
            path.write_text('{"windows":[],"windows":[]}')
            with self.assertRaises(ValueError):
                list(triage.eligibility.supplied(path))

    def test_motif_only_with_complete_context(self):
        pwm = matrix()
        self.assertEqual(annotation("A" * 64, "A510G", pwm)["motif_status"], "edge")
        text = "A" * 32 + "N" + "A" * 31
        self.assertEqual(annotation(text, "A541C", pwm)["motif_status"], "ambiguous")
        with self.assertRaises(ValueError):
            annotation("A" * 64, "T541C", pwm)
        seq = "A" * 80
        a = annotation(seq, "A543G+A552T", pwm)
        self.assertGreaterEqual(a["edit_best"], a["edit_bits"])
        reverse = annotation("T" * 80, "T556C+T547A", pwm)
        self.assertAlmostEqual(a["wt_bits"], reverse["wt_bits"])
        self.assertAlmostEqual(a["edit_best"], reverse["edit_best"])

    def test_cli_from_other_directory(self):
        with TemporaryDirectory() as folder:
            command = [sys.executable, "-S", str(ROOT / "review.py"), "hidden"]

            def call(*args):
                return subprocess.run(
                    [*command, *args], cwd=folder, capture_output=True, text=True
                )

            summary = call()
            self.assertEqual(summary.returncode, 0, summary.stderr)
            self.assertIn("2,766,818", summary.stdout)
            self.assertIn("0 with EVERY", summary.stdout)
            detail = call("W13-G913T")
            self.assertIn("+58.6", detail.stdout)
            self.assertIn("+0.03", detail.stdout)
            self.assertIn("MEASURED ORIGINAL", detail.stdout)
            self.assertIn("127", call("W17-C924G", "--pair", "1071", "1068").stdout)
            self.assertEqual(sum(counts("R01-G922A")[4][-1][1]), 832)
            self.assertIn("Extra edited", call("R01-G922A").stdout)
            self.assertNotEqual(call("absent").returncode, 0)
            bad = call("W13-G913T", "--pair", "918", "926")
            self.assertNotEqual(bad.returncode, 0)
            self.assertIn("buffer", bad.stderr)
            self.assertNotEqual(call("--pair", "882", "916").returncode, 0)

    def test_arbitrary_pair_matches_reference_calls(self):
        w = load()
        data = measured(w)
        for key, pair in (
            ("W17-C924G", (1068, 1071)),
            ("R01-G922A", (882, 916)),
            ("W13-G913T", (926, 936)),
        ):
            win, edit = key.split("-")
            p, z = w[win]
            obs = data[win][0]
            _, _, a, b, sets, real, n = counts(key, pair)
            self.assertEqual(n, len(obs))

            def hist(x):
                v = x[:, np.searchsorted(p, [a, b])]
                v = v[(v >= 0).all(1)]
                return list(np.bincount(2 * v[:, 0] + v[:, 1], minlength=4))

            self.assertEqual(hist(obs), real)
            self.assertEqual(hist(z["WT"][64:]), sets[1][1])
            self.assertEqual(hist(z[edit][64:]), sets[1][2])

    def test_full_graph_replay(self):
        data = load()
        more = tails(data)
        self.assertEqual(len(more), 102)
        self.assertEqual(sum(len(x) for x, y in more.values()), 64640)
        with TemporaryDirectory() as d:
            export = Path(d) / "graph"
            stats = export_pairs.export(triage.eligibility.archived(data), export)
            self.assertEqual(
                (stats["edits"], stats["links"], stats["graphs"]), (790, 6, 5)
            )

            def tree(folder):
                return {p.name: p.read_bytes() for p in folder.iterdir()}

            self.assertEqual(tree(export), tree(HERE / "networks"))
            plan = Path(d) / "decisions.csv"
            triage.save(triage.decide(triage.eligibility.archived(data)), plan)
            self.assertEqual(
                plan.read_bytes(), (HERE / "results/triage.csv").read_bytes()
            )


class SavedEvidence(unittest.TestCase):
    def test_distance_follow_up_uses_new_coordinates(self):
        data = list(rows("distance.csv.gz"))
        self.assertEqual(len(data), 790 * 5)
        old = {r["edit"]: r for r in data if r["guard"] == "5"}
        for r in data:
            self.assertEqual(r["status"], "ok")
            changes = [int(k) for k in re.findall(r"\d+", r["edit"].split("-")[1])]
            for key in ("left", "right"):
                self.assertGreater(
                    min(abs(int(r[key]) - c) for c in changes), int(r["guard"])
                )
            first = old[r["edit"]]
            self.assertEqual(
                int(r["same_pair"]),
                int(
                    first["flagged"] == "1"
                    and (first["left"], first["right"]) == (r["left"], r["right"])
                ),
            )
        last = [r for r in data if r["guard"] == "50" and r["supported"] == "1"]
        self.assertEqual(
            {r["edit"] for r in last}, {"R01-C917A", "R01-C917G", "R01-G922C"}
        )
        self.assertTrue(all(r["replacement"] == "1" for r in last))
        self.assertTrue(
            all(
                max(abs(float(r["extra_left"])), abs(float(r["extra_right"]))) > 0.05
                for r in last
            )
        )
        self.assertEqual(
            [r["supported"] for r in rows("guards.csv")], ["10", "9", "5", "5", "3"]
        )

    def test_forecasts_weigh_windows_equally(self):
        edits = [r for r in rows("forecasts.csv") if r["group"] == "all"]
        self.assertEqual(sum(int(r["pairs"]) for r in edits), 406481)
        self.assertEqual(len(edits), 102)
        grouped = [
            r
            for r in rows("forecast_summary.csv")
            if r["group"] == "all" and r["panel"] == "both"
        ]
        aggregate = next(r for r in grouped if r["window"] == "pooled")
        self.assertEqual(
            (int(aggregate["windows"]), int(aggregate["shared_gain_wins"])), (9, 1)
        )
        for name in ("direct", "shared", "reference", "half"):
            values = []
            for key in sorted({r["window"] for r in edits}):
                vals = [float(r[name]) for r in edits if r["window"] == key]
                values.append(sum(vals) / len(vals))
            self.assertAlmostEqual(
                float(aggregate[name]), sum(values) / len(values), places=11
            )

    def test_lead_depends_only_on_pilot(self):
        cols = ("pilot_whole", "pilot_quiet", "pilot_surplus", "pilot_agreement")
        inputs = [
            dict(edit=r["edit"], **{k: float(r[k]) for k in cols})
            for r in rows("primary.csv")
        ]
        self.assertEqual(min(inputs, key=priority)["edit"], "W78-G597T")

    def test_matched_cost_and_cutoffs(self):
        data = list(rows("primary.csv"))
        count = sum(float(r["pilot_peak"]) > 0.05 for r in data)
        self.assertEqual(count, 287)
        reports = {
            r["method"]: r
            for r in rows("budget.csv")
            if r["panel"] == "all" and int(r["budget"]) == count
        }
        self.assertEqual(
            [int(reports[m]["target"]) for m in ("mean", "peak", "mae", "rms")],
            [110, 117, 118, 118],
        )
        self.assertEqual(reports["mae"]["min_hits"], "118")
        self.assertEqual(sum(int(r["pilot_whole"]) for r in data), 5)
        self.assertEqual(sum(float(r["check_peak"]) <= 0.05 for r in data), 549)
        self.assertEqual(sum(int(r["check_whole"]) for r in data), 0)
        self.assertTrue(
            all(int(r["whole_repeat_edits"]) == 0 for r in rows("summary.csv"))
        )
        for r in rows("stability.csv"):
            if r["method"] == "combined":
                self.assertEqual(r["hits"], r["detected"])

    def test_bounds_and_extra_predictions(self):
        data = list(rows("limits.csv"))
        self.assertEqual(sum(int(r["excluded"]) for r in data), 41)
        self.assertEqual(
            sum(
                float(r["pair_upper"]) < 0.2 or float(r["site_lower"]) > 0.05
                for r in data
            ),
            651,
        )
        self.assertEqual(sum(int(r["panel_certified"]) for r in data), 0)
        self.assertEqual(int(next(rows("count.csv"))["upper"]), 544)
        y = [
            r
            for r in rows("diagnosis.csv")
            if r["part"] == "extra" and r["selected"] == "1"
        ]
        self.assertEqual(len(y), 44)
        self.assertEqual(sum(int(r["reproduced"]) for r in y), 22)
        large = [r for r in y if float(r["shift_lower"]) > 0.10]
        self.assertEqual(len(large), 10)
        self.assertEqual({r["edit"][:3] for r in large}, {"R01"})
        self.assertGreater(min(float(r["odds_adj"]) for r in y), 0.05)
        for r in rows("diagnosis.csv"):
            self.assertAlmostEqual(
                float(r["from_sites"]) + float(r["residual"]),
                float(r["smoothed"]),
                places=8,
            )
            self.assertLessEqual(float(r["lower"]), float(r["upper"]))

    def test_screen_control_and_footprint_masks(self):
        cases = list(rows("controls.csv"))
        for r in cases:
            self.assertLessEqual(int(r["known_repeat"]), int(r["known_whole"]))
            self.assertGreaterEqual(int(r["keep_combined"]), int(r["keep_sites"]))
        one = next(r for r in cases if r["effect"] == "0.2" and r["redraw"] == "0")
        self.assertEqual((one["keep_sites"], one["keep_combined"]), ("321", "1006"))
        noise = next(rows("noise.csv"))
        self.assertEqual(
            (noise["pair_edits"], noise["two_edits"], noise["whole_edits"]),
            ("118", "23", "0"),
        )
