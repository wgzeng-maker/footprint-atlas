"""Exercise the external workflow, including unsupported edits and blind spots."""

from collections import Counter
from contextlib import redirect_stdout
import csv
import io
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET

import numpy as np

import scan
import contrast
import eligibility
import shrink


def rows(p):
    with p.open(newline="") as f:
        return list(csv.DictReader(f))


class BatchTests(unittest.TestCase):
    def test_known_interaction_and_missing_comparisons(self):
        with TemporaryDirectory() as d:
            out = Path(d)
            data = list(eligibility.supplied(None))
            with redirect_stdout(io.StringIO()):
                scan.run(data, out, maps="all", detailed=True)
            m = {x["version"]: x for x in rows(out / "edits.csv")}
            self.assertEqual(m["lost"]["reason"], "grid_changed")
            self.assertEqual(m["incomplete"]["reason"], "missing_calls")
            self.assertEqual(m["same"]["check_within"], "0")
            self.assertEqual(m["reverse"]["check_profile"], "0")
            self.assertEqual(m["reverse"]["check_pattern"], "0")
            self.assertEqual(m["reverse"]["check_within"], "0.125")
            scored = {r["version"]: r for r in rows(out / "detail.csv")}
            self.assertEqual(scored["reverse"]["level_gain"], "4")
            self.assertEqual(scored["reverse"]["shape_gain"], "0")
            self.assertFalse((out / "ranking.csv").exists())
            entries = rows(out / "within_sites.csv")
            self.assertEqual(len(entries), 2 * 4 * 32 * 2)
            for r in entries:
                if r["state"] in ("HL", "LH"):
                    self.assertEqual(r["edited_minus_original"], "")
                elif r["region"] == "test-reverse":
                    self.assertEqual(
                        r["edited_minus_original"], "1" if r["state"] == "LL" else "-1"
                    )
            for k, row in m.items():
                stem = out / "maps" / row["region"]
                doc = ET.parse(stem.with_suffix(".svg"))
                self.assertIn("Artificial", "".join(doc.getroot().itertext()))
                g = ET.parse(stem.with_suffix(".graphml")).find("{*}graph")
                self.assertEqual(g.get("edgedefault"), "undirected")
                values = {t.get("key"): t.text for t in g.findall("{*}data")}
                self.assertEqual(values["source"], "Synthetic example")
                self.assertEqual(values.get("reason", ""), row["reason"])
                totals = Counter()
                for link in g.findall("{*}edge"):
                    attrs = {t.get("key"): t.text for t in link}
                    totals[link.get("source")] += int(attrs["count"])
                    self.assertEqual(
                        float(attrs["fraction"]), int(attrs["count"]) / 128
                    )
                self.assertEqual(
                    totals, {} if row["reason"] else {"ref": 128, "alt": 128}
                )
            lost = [r for r in rows(out / "sites.csv") if r["region"] == "test-lost"]
            self.assertTrue(all(r["used"] == "0" for r in lost))
            self.assertEqual(
                [r["position"] for r in lost if not int(r["eligible_alt"])], ["257"]
            )
            (first,) = [r for r in lost if r["position"] == "257"]
            self.assertEqual(first["edited_protection"], "")
            self.assertEqual(first["original_protection"], "0.5")
            result = subprocess.check_output(
                [
                    sys.executable,
                    "-S",
                    str(scan.ROOT / "review.py"),
                    "edit",
                    "test-lost",
                    "--results",
                    d,
                ],
                text=True,
            )
            self.assertIn("different sets", result)
            self.assertNotIn("SMFNet", result)

    def test_input_uses_dna_preserves_skips_and_never_uses_observed(self):
        with TemporaryDirectory() as d:
            path = Path(d) / "test.json"
            doc = eligibility.demo()
            region = doc["windows"][0]
            samples = region["samples"]
            samples["X9847"] = samples.pop("reverse")
            samples["same"]["observed"] = samples["same"].pop("model")
            path.write_text(json.dumps(doc))
            (w,) = eligibility.supplied(path)
            self.assertEqual(w.edited["X9847"], (255,))
            self.assertEqual(w.reason("same"), "few_draws")
            self.assertEqual(w.reason("X9847"), "")
            self.assertEqual(w.source, "Supplied predictions")
            w.draws["X9847"] = np.vstack([w.draws["X9847"], -np.ones((1, 128))])
            self.assertEqual(w.reason("X9847"), "")
            (job,) = scan.panels([w], detailed=True)
            (r,) = [m for m, _ in job[1] if m["version"] == "X9847"]
            self.assertEqual(r["changes"], 1)
            self.assertEqual(r["center"], 256)
            self.assertEqual(r["check_within"], 0.125)
            self.assertEqual(r["edited_rows"], 193)
            self.assertEqual(r["n_alt"], 128)

    def test_no_targets(self):
        with TemporaryDirectory() as d:
            path = Path(d) / "empty.json"
            path.write_text(
                json.dumps(
                    dict(
                        windows=[
                            dict(
                                name="test",
                                samples=dict(
                                    WT=dict(dna="A" * 40, model=[""] * 192),
                                    alt=dict(dna="T" * 40, model=[""] * 192),
                                ),
                            )
                        ]
                    )
                )
            )
            out = Path(d)
            with redirect_stdout(io.StringIO()):
                scan.run(list(eligibility.supplied(path)), out, detailed=True)
            self.assertEqual(rows(out / "edits.csv")[0]["reason"], "few_sites")
            for name in ["patterns", "sites", "choices", "within_sites"]:
                self.assertEqual(rows(out / (name + ".csv")), [])
            self.assertTrue(
                all(r["placements"] == r["zero"] for r in rows(out / "visibility.csv"))
            )

    def test_duplicate_and_ambiguous_ids(self):
        with TemporaryDirectory() as d:
            path = Path(d) / "check.json"
            path.write_text('{"windows":[], "windows":[]}')
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                list(eligibility.supplied(path))
            doc = eligibility.demo()
            samples = doc["windows"][0]["samples"]
            samples["SAME"] = samples["same"]
            path.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, "Ambiguous"):
                list(eligibility.supplied(path))
            samples["SAME"] = samples["WT"]
            samples.pop("same")
            path.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, "same DNA"):
                list(eligibility.supplied(path))

    def test_readable_windows_against_direct_count(self):
        rng = np.random.default_rng(19)
        for n in range(1, 40):
            lo = 517
            p = lo + np.where(rng.random(n) < 0.3)[0]
            for width in range(1, n + 2):
                c = Counter(
                    min(2, np.sum((p >= k) & (p < k + width)))
                    for k in range(lo, lo + n - width + 1)
                )
                self.assertEqual(
                    eligibility.covered(p, lo, lo + n, width), (c[0], c[1], c[2])
                )

    def test_unusable_does_not_compete(self):
        d = list(eligibility.supplied(None))
        _, group = next(scan.panels(d, detailed=True))
        single = [r for r, _ in group if r["version"] != "same"]
        self.assertEqual(scan.select(single), [])


class SpatialTests(unittest.TestCase):
    def test_two_forms_of_group_comparison_and_cancellation(self):
        rng = np.random.default_rng(42)
        for size in (2, 3, 4):
            first, second = rng.normal(size=(2, size, 11))
            direct = [
                contrast.scores(first[i] - first[j], second[i] - second[j])
                for i, j in combinations(range(size), 2)
            ]
            for r in direct:
                for k in ("gain", "alignment"):
                    self.assertAlmostEqual(
                        r["total_" + k], r["level_" + k] + r["shape_" + k]
                    )
            a, e, later = shrink.moments((first, second))
            self.assertAlmostEqual(a, np.mean([r["shape_alignment"] for r in direct]))
            self.assertAlmostEqual(
                2 * a - e, np.mean([r["shape_gain"] for r in direct])
            )
            # A common shift per position plus a constant per group disappears.
            nuisance = rng.normal(size=(1, 11)) + rng.normal(size=(size, 1))
            np.testing.assert_allclose(
                shrink.moments((first + nuisance, second - nuisance)),
                [a, e, later],
                atol=1e-12,
            )
            self.assertAlmostEqual(shrink.moments((first, nuisance))[2], 0)

    def test_held_chromosome_scale_uses_training_only(self):
        first = np.array([0.003, 0.1, 0.25])
        for a in (-0.01, 0.00, 0.005, 0.10, 0.3):
            second = np.array([a, 0.1, 0.3])
            score = shrink.joint((first, second), (10, 2))
            self.assertAlmostEqual(score[1], 2 * a * 0.03 - 0.1 * 0.03**2)
            self.assertAlmostEqual(score[2], (score[0] * 10 + score[1] * 2) / 12)
        self.assertEqual(shrink.multiplier(np.array([0.0, 0.0, 0.02])), 0)
        self.assertEqual(shrink.multiplier(np.array([0.1, 0.01, 0.2])), 1)
        self.assertEqual(shrink.multiplier(np.array([-0.4, 0.2, 0.3])), 0)
