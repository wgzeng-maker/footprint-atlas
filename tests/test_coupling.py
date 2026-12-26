"""Clustered sample panels, partial calls and CLI round trips."""

import csv
from contextlib import redirect_stderr, redirect_stdout
from fractions import Fraction as F
import gzip
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET

from footprint_atlas import cli, coupling, coupling_cli, pair_evidence

DIAG = (24, 2, 1, 23, 1, 0, 0, 0, 0)
OFF = (1, 22, 25, 2, 0, 1, 0, 0, 0)
DARK = (0,) * 8 + (35,)


class Ranges(unittest.TestCase):
    def test_independence_and_completions(self):
        # One unknown right call in each conditioning group. Quotas retain
        # a single unknown positive on the right. The same margins for
        # the two versions can still leave different within-group bounds.
        original = (1, 0, 0, 1, 1, 1, 0, 0, 0)
        alt = (0, 2, 2, 0, 0, 0, 0, 0, 0)
        h = pair_evidence.explain((original, alt))
        self.assertEqual(h["within_sites"], (-1, 1))
        self.assertEqual(h["within_original"], (-1, 0.5))
        self.assertEqual(h["within_alternative"], (-1, 0))
        self.assertEqual(h["within_both"], (-1, -0.5))
        self.assertEqual(h["within_quota"], (-1, -0.5))
        self.assertEqual(h["joint_quota"], (-0.5, -0.25))
        self.assertEqual(h["joint_independent"], 0)
        self.assertEqual(h["within_independent"], 0)
        base = pair_evidence.explain((alt, original), (original, alt))
        self.assertEqual(base["within_both"], (1, 2))
        self.assertEqual(base["joint_quota"], (0.5, 1))

    def test_unknown_conditioning_group(self):
        fragment = (0, 0, 1, 1, 0, 2, 0, 0, 0)
        empty = (2, 2, 0, 0, 0, 0, 0, 0, 0)
        h = pair_evidence.explain((fragment, empty))
        for k in (*pair_evidence.ALL_STAGES, "quota", "independent"):
            self.assertIsNone(h["within_" + k])
        self.assertEqual(h["joint_quota"], (-0.5, -0.5))
        self.assertEqual(h["joint_both"], (-0.75, -0.25))
        with self.assertRaises(ValueError):
            pair_evidence.explain((fragment, DARK))

    def test_reversibility_and_nesting(self):
        from itertools import product

        for x, y in product((DIAG, OFF, (0, 1, 1, 0, 3, 0, 4, 1, 3)), repeat=2):
            a = pair_evidence.explain((x, y))
            b = pair_evidence.explain((y, x))
            for event in ("joint", "within", "reverse"):

                def val(k):
                    return a[event + "_" + k]

                for k, other in (
                    ("original", "alternative"),
                    ("alternative", "original"),
                ):
                    self.assertEqual(
                        val(k), tuple(-v for v in reversed(b[event + "_" + other]))
                    )
                    for i in (0, 1):
                        low, high = val("sites")
                        self.assertLessEqual(low, val(k)[i])
                        self.assertLessEqual(val(k)[i], high)
                        self.assertLessEqual(val(k)[0], val("both")[i])
                        self.assertLessEqual(val("both")[i], val(k)[1])
                        self.assertLessEqual(val("both")[0], val("quota")[i])
                        self.assertLessEqual(val("quota")[i], val("both")[1])


def row(edit="W-a", sample="A", i=2, j=8, x=DIAG, y=OFF):
    return list(map(str, (edit, sample, i, j, *x, *y)))


def invoke(*args, fail=False):
    out = io.StringIO()
    with redirect_stdout(out), redirect_stderr(out):
        try:
            cli.main(list(map(str, args)))
        except SystemExit as ex:
            if not fail or ex.code != 2:
                raise AssertionError(out.getvalue()) from ex
        else:
            if fail:
                raise AssertionError("Expected error")
    return out.getvalue()


class TestPanel(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.out = self.base / "out"

    def write(self, *rows, columns=coupling.FIELDS):
        path = self.base / "in.csv"
        with path.open("w") as f:
            w = csv.writer(f)
            w.writerow(columns)
            w.writerows(rows)
        return path

    def panel(self, *a, **kw):
        return coupling.table(self.write(*a, **kw))

    def test_validation(self):
        for bad in [
            row(i=8),
            row(j=1),
            row(i=2**53),
            row(i=-2),
            row(i=" 1"),
            row(j="0.3"),
            row(edit="=X"),
            row(sample="</script>"),
            row()[:-1],
            row() + ["extra"],
            row(x=(-1, *DIAG[1:])),
            row(y=(2**53 - 1, *OFF[1:])),
        ]:
            with self.subTest(r=bad), self.assertRaises(ValueError):
                self.panel(bad)
        with self.assertRaisesRegex(ValueError, "Repeated"):
            self.panel(row(), row())
        with self.assertRaisesRegex(ValueError, "Empty"):
            self.panel()
        with self.assertRaises(ValueError):
            self.panel(row(), columns=(*coupling.FIELDS[:-1], "edit"))
        fields = (*coupling.FIELDS, "source")
        with self.assertRaisesRegex(ValueError, "predictions"):
            self.panel(row() + ["predicted"], columns=fields)
        self.assertEqual(
            self.panel(row() + ["measured"], columns=fields).samples, ("A",)
        )
        with self.assertRaises(ValueError):
            coupling.run(self.panel(row(), row("B")), F(0), 1)
        for rate in (F(-1), F(2), 0.5):
            with self.assertRaises(ValueError):
                coupling.run(self.panel(row()), rate)
        for rate in ("1/0", "1.02", "1e300000000", "bad"):
            self.assertIn(
                "fraction",
                invoke(
                    "coupling",
                    "--table",
                    self.write(row()),
                    "--error-rate",
                    rate,
                    fail=True,
                ),
            )

    def test_conjunction_and_unknown(self):
        panel = self.panel(
            row(),
            row(sample="B"),
            row("W-b"),
            row("W-b", "B", x=OFF, y=DIAG),
            row("W-c"),
            row("W-d", x=DARK),
            row("W-d", "B"),
            row("W-e", x=(0,) * 9),
            row("W-e", "B"),
        )
        doc = coupling.run(panel, F(0))
        a, b, c, d, e = doc["rows"]
        self.assertEqual(
            [r["status"] for r in (a, b, c, d, e)],
            ["passed", "inconclusive", "unresolved", "unresolved", "unresolved"],
        )
        self.assertEqual(a["sign"], -1)
        self.assertEqual(b["sign"], 0)
        self.assertEqual(c["samples"][1]["status"], "absent")
        self.assertIsNone(c["p_adjusted"])
        self.assertIsNone(d["samples"][0]["joint"])
        self.assertEqual(e["samples"][0]["status"], "unreadable")
        x = a["samples"][0]
        self.assertAlmostEqual(x["joint"], (2 - 23) / 50)
        self.assertAlmostEqual(x["within"], 2 / 27 - 23 / 24)
        self.assertAlmostEqual(x["reverse"], 2 / 24 - 23 / 25)
        self.assertEqual(sum(x["wt_witness"]), sum(DIAG))
        self.assertEqual(sum(x["alt_witness"]), sum(OFF))
        cut = F(a["break_rate"])
        self.assertGreater(cut, 0)
        self.assertEqual(coupling.run(panel, cut)["rows"][0]["sign"], 0)
        self.assertEqual(coupling.run(panel, cut - F(1, 51))["rows"][0]["sign"], -1)
        self.assertEqual(
            coupling.run(self.panel(row(x=OFF, y=DIAG)), F(0))["rows"][0]["sign"], 1
        )

    def test_blank_calls_can_erase_sign(self):
        def blanks(t):
            return (*t[:8], 100)

        panel = self.panel(row(x=blanks(DIAG), y=blanks(OFF)))
        (z,) = coupling.run(panel, F(0))["rows"]
        self.assertEqual(z["called"], -1)
        self.assertEqual(z["sign"], 0)
        self.assertEqual(float(z["p_adjusted"]), 1)
        self.assertIsNone(z["break_rate"])
        self.assertIsNone(coupling.summarize((1, 0, 0, 0), DIAG)["within"])

    def test_checked_directory(self):
        src = self.write(row(), row(j=9), row("X", "B", x=DARK))
        path = src.with_suffix(".csv.gz")
        with gzip.open(path, "wb") as f:
            f.write(src.read_bytes())
        summary = invoke(
            "coupling",
            "--table",
            path,
            "--out",
            self.out,
            "--json",
            "--family-size",
            "25",
            "--error-rate",
            "1/100",
        )
        doc = json.loads(summary)
        self.assertEqual(doc["family"], 25)
        self.assertEqual(coupling_cli.read(self.out), doc)
        self.assertEqual(doc["rate"], "1/100")
        self.assertIn("match", invoke("verify", self.out))
        self.assertIn("unresolved", invoke("show", self.out, "W-a", "--pair", 8, 2))
        self.assertIn("absent", invoke("show", self.out, "W-a", "--pair", 8, 2))
        self.assertIn("Order", invoke("show", self.out, "W-a", "--pair", 8, 2))
        self.assertIn(
            "No matching", invoke("show", self.out, "X", "--pair", 6, 3, fail=True)
        )
        self.assertIn(
            "Choose an edit", invoke("show", self.out, "--pair", 8, 2, fail=True)
        )
        self.assertIn("support", invoke("show", self.out, "--window", "W", fail=True))
        self.assertIn(
            "JSON",
            invoke("coupling", "--table", src, "--edit", "X", "--json", fail=True),
        )
        self.assertIn(
            "Existing", invoke("coupling", "--table", src, "--out", self.out, fail=True)
        )
        tree = ET.parse(self.out / "network.graphml")
        self.assertEqual(len(tree.findall(".//{*}node")), 5)
        self.assertEqual(len(tree.findall(".//{*}edge")), 3)
        self.assertEqual(tree.find(".//{*}graph").get("edgedefault"), "undirected")
        with gzip.open(self.out / "samples.csv.gz", "rt") as f:
            self.assertEqual(len(list(csv.DictReader(f))), 6)
        body = (self.out / "index.html").read_text()
        self.assertIn("script-src 'sha256-", body)
        self.assertNotIn("@@PAYLOAD@@", body)
        self.assertNotIn(str(self.base), body)
        (self.out / "links.csv").write_text("changed")
        self.assertIn("changed", invoke("show", self.out, fail=True))

    def test_filter_is_display_only(self):
        src = self.write(row(), row("other"))
        text = invoke(
            "coupling",
            "--table",
            src,
            "--out",
            self.out,
            "--edit",
            "W-a",
            "--pair",
            2,
            8,
        )
        self.assertIn("1 comparisons shown   family 2", text)
        self.assertIn("First failing", text)
        self.assertEqual(len(coupling_cli.read(self.out)["rows"]), 2)

    def make(self, name, alt="T", extra=False, kind="measured", guard=-1):
        source = self.base / (name + ".json")
        base = "GCAA" * 8

        def item(dna):
            return dict(
                dna=dna,
                observed=["1?000011", "01?01010", "?1?00000", "11000011"],
                model=["00000000"] * 192,
            )

        samples = dict(WT=item(base), a=item(base[:2] + alt + base[3:]))
        if extra:
            samples["b"] = item(base[:6] + "T" + base[7:])
        source.write_text(json.dumps(dict(windows=[dict(name="W", samples=samples)])))
        d = self.base / name
        invoke("run", "--source", kind, "--guard", guard, "--input", source, "--out", d)
        return d

    def test_roundtrip_from_runs(self):
        first = self.make("a", kind="both")
        second = self.make("b", extra=True)
        text = invoke("coupling", "--reports", first, second, "--out", self.out)
        self.assertIn("absent_edit", text)
        doc = coupling_cli.read(self.out)
        self.assertEqual(doc["family"], 56)
        self.assertEqual(doc["labels"], ["sample1", "sample2"])
        self.assertEqual(
            doc["omitted"], [dict(edit="W-b", reason="absent_edit", sample="sample1")]
        )
        self.assertEqual(sum(r["sign"] is None for r in doc["rows"]), 28)
        (q,) = [
            r
            for r in doc["rows"]
            if r["edit"] == "W-a" and r["left"] == 1 and r["right"] == 5
        ]
        self.assertEqual(q["samples"][0]["wt"], [0, 1, 0, 1, 0, 1, 0, 1, 0])
        self.assertIn(
            "distinct", invoke("coupling", "--reports", first, first, fail=True)
        )
        other = self.make("wrong", alt="C")
        self.assertIn(
            "identities", invoke("coupling", "--reports", first, other, fail=True)
        )
        pred = self.make("pred", kind="predicted")
        self.assertIn("Predictions", invoke("coupling", "--reports", pred, fail=True))
        self.assertIn(
            "Supply measured", invoke("coupling", "--reports", self.out, fail=True)
        )

    def test_all_omitted(self):
        src = self.make("masked", guard=100)
        self.assertIn(
            "few_sites", invoke("coupling", "--reports", src, "--out", self.out)
        )
        self.assertTrue((self.out / "omitted.csv").is_file())
        self.assertEqual(coupling_cli.read(self.out)["rows"], [])
        self.assertIn("0 comparisons", invoke("show", self.out))

    def test_controlled_csv(self):
        later = self.write(row(), row(j=9))
        base = later.with_name("base.csv")
        later.rename(base)
        later = self.write(row(x=OFF, y=DIAG), row(j=10))
        cmd = ("coupling", "--baseline-table", base, "--table", later)
        self.assertIn("Family", invoke(*cmd, "--family-size", 2, fail=True))
        text = invoke(*cmd, "--edit", "W-a", "--pair", 2, 8, "--out", self.out)
        self.assertIn("baseline original", text)
        self.assertIn("at baseline", text)
        self.assertIn("increase", text)
        self.assertEqual(invoke("show", self.out, "W-a", "--pair", 2, 8), text)
        q = coupling_cli.read(self.out)
        self.assertTrue(q["baseline"])
        self.assertEqual(q["family"], 3)
        a, b, c = q["rows"]
        self.assertEqual([s["sign"] for s in (a, b, c)], [1, None, None])
        self.assertEqual(b["samples"][0]["missing_from"], "comparison")
        self.assertEqual(c["samples"][0]["missing_from"], "baseline")
        self.assertIn("base_alt", b["samples"][0])
        z = a["samples"][0]
        self.assertAlmostEqual(z["joint"], 42 / 50)
        self.assertAlmostEqual(z["base_joint"], -21 / 50)
        self.assertAlmostEqual(z["later_joint"], 21 / 50)
        self.assertAlmostEqual(z["log_odds"], 2 * z["later_log_odds"])
        self.assertEqual(sum(z["base_wt_witness"]), sum(DIAG))
        self.assertEqual(a["exclude_low"], 2)
        self.assertIsNone(a["exclude_high"])
        erased = json.loads(invoke(*cmd, "--error-rate", a["break_rate"], "--json"))
        self.assertEqual(erased["rows"][0]["sign"], 0)
        self.assertEqual(erased["rows"][1]["status"], "unresolved")
        self.assertIn(
            "ratio_relative_to_baseline", (self.out / "network.graphml").read_text()
        )
        self.assertIn(
            "distinct",
            invoke("coupling", "--table", base, "--baseline-table", base, fail=True),
        )
        self.assertIn(
            "both conditions",
            invoke(
                "coupling", "--table", base, "--baseline-reports", self.out, fail=True
            ),
        )
        self.write(row(sample="other"))
        self.assertIn("same sample", invoke(*cmd, fail=True))

    def test_excluded_grid(self):
        z = (2500,) * 4 + (0,) * 5
        p = self.panel(row(x=z, y=z))
        for ref in (None, p):
            doc = coupling.run(p, F(0), baseline=ref)
            a = doc["rows"][0]
            self.assertEqual(a["sign"], 0)
            self.assertEqual((a["exclude_high"], a["exclude_low"]), (2, 2))
            a = coupling.run(p, F(1, 4), baseline=ref)["rows"][0]
            self.assertEqual((a["exclude_high"], a["exclude_low"]), (None, None))

    def test_controlled_runs(self):
        x = self.make("x")
        y = self.make("y", extra=True)
        z = self.make("z", alt="C")
        args = ("coupling", "--reports", x, "--baseline-reports")
        self.assertIn("distinct", invoke(*args, x, fail=True))
        self.assertIn("DNA differs", invoke(*args, z, fail=True))
        doc = json.loads(invoke(*args, y, "--json"))
        self.assertEqual(doc["family"], 56)
        self.assertEqual(doc["omitted"][0]["condition"], "comparison")
        self.assertTrue(all(r["changed_bases"] == 1 for r in doc["rows"]))
        self.assertEqual(doc["rows"][0]["changed_first"], 2)
        self.assertEqual(doc["rows"][-1]["changed_first"], 6)
        self.assertNotIn("comparison_hash", json.dumps(doc))
