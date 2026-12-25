"""Tests for measurement loss, bounds, upstream integration and reported examples."""

from collections import Counter
from itertools import product
from pathlib import Path
import tempfile
import unittest

import numpy as np

try:
    import h5py
except ImportError:
    h5py = None

from records_io import INPUT, OUTPUT, OBSERVED, Site, load, read_csv, write_csv
from projection import Row, align, endpoint_sign, event, YES, NO, MAYBE
from intervals import find_gaps, rank_examples
from long_reads import geometry, positions
from predictions import targets, parse_edit, screen
from audit import reference, CASES, inspect_side, supplied
from compare import series, align as previous_align
from review import one

ROOT = INPUT.parent.parent


def brute(calls):
    choices = [OBSERVED if c in "?." else c for c in calls]
    ok = {all(c == "P" for c in row) for row in product(*choices)}
    return YES if ok == {True} else NO if ok == {False} else MAYBE


class ProjectionTests(unittest.TestCase):
    def test_all_missing_assignments(self):
        # Vary both outcomes, all interior calls, and every shared subset.
        for ends in product("Po", repeat=2):
            for mid in product("Po?.", repeat=3):
                calls = ends[0] + "".join(mid) + ends[1]
                for bits in product((False, True), repeat=3):
                    shared = (True, *bits, True)
                    if any(c == "." and b for c, b in zip(calls, shared)):
                        continue
                    r = Row(tuple(range(5)), calls, shared)
                    common = "".join(c for c, b in zip(calls, shared) if b)
                    self.assertEqual(
                        r.outcomes(0, 4),
                        (brute(common), brute(calls.replace(".", "")), brute(calls)),
                    )

    def test_removal_versus_uncertainty(self):
        self.assertEqual(
            align([2, 7, 10], [2, 10], "PoP", 0).outcomes(0, 2), (YES, NO, NO)
        )
        self.assertEqual(
            align([2, 7, 10], [2, 10], "P?P", 0).outcomes(0, 2), (YES, MAYBE, MAYBE)
        )
        self.assertEqual(
            align([2, 7, 10], [2, 10], "PP", 1).outcomes(0, 2), (YES, YES, MAYBE)
        )
        self.assertEqual(
            align([2, 7, 10], [2, 7, 10], "PoP", 0, [7]).outcomes(0, 2), (YES, NO, NO)
        )

    def test_no_fill_beyond_fragment(self):
        x = align([0, 4, 8], [0, 3, 4, 7, 8, 10], "~PP", 0)
        self.assertEqual(x.marks, "~~P.P~")
        self.assertEqual(list(x.pairs()), [(2, 4)])
        self.assertEqual(list(x.gaps()), [(2, 4)])

    def test_incomplete_endpoints(self):
        row = Row((1, 2, 3, 4), "P?oP", (True, True, False, True))
        self.assertEqual(list(row.pairs()), [(0, 3)])
        self.assertEqual(row.outcomes(0, 3), (MAYBE, NO, NO))
        with self.assertRaises(ValueError):
            row.outcomes(1, 3)

    def test_two_losses_and_one_unknown(self):
        r = align([0, 2, 4, 6, 8, 10], [0, 3, 10], "P?oPoP", 0)
        self.assertEqual(r.lost_sites(0, 6), (4, 8))
        self.assertEqual(r.outcomes(0, 6), (YES, NO, NO))

    def test_malformed(self):
        cases = [
            ((2, 2), "PP", (True, True)),
            ((1, 2), "P.", (True, True)),
            ((1, 2, 3), "P~o", (True, False, True)),
            ((1, 2), "PX", (True, True)),
            ((1, 2), "P", (True, True)),
        ]
        for row in cases:
            with self.assertRaises(ValueError):
                Row(*row)
        with self.assertRaises(ValueError):
            align([1, 2, 4], [1, 4], "PP", 0)
        with self.assertRaises(ValueError):
            align([1, 2, 4], [1, 4], "PP", 1, [2])

    def test_clipped_or_empty_intervals_cannot_be_counted_as_protected(self):
        for calls in ("", "P", "P~P", "~PP", "PP?", "PXP"):
            with self.subTest(calls=calls), self.assertRaises(ValueError):
                event(calls)

    def test_interval_signs(self):
        def counts(n, y, u):
            return Counter({"n": n, ("union", YES): y, ("union", MAYBE): u})

        a, b = counts(3, 1, 1), counts(6, 4, 1)
        self.assertEqual(endpoint_sign(a, b, "union"), "unresolved")
        self.assertEqual(endpoint_sign(a, counts(6, 5, 1), "union"), "CAST_higher")
        self.assertEqual(
            endpoint_sign(counts(3, 1, 0), counts(6, 2, 0), "union"), "tie"
        )
        self.assertEqual(endpoint_sign(a, counts(6, 0, 0), "union"), "B6_higher")
        self.assertEqual(endpoint_sign(a, Counter(), "union"), "no_rows")
        for x, y in product(range(4), repeat=2):
            self.assertNotIn(
                endpoint_sign(counts(3, 0, x), counts(3, 0, y), "union"),
                ("B6_higher", "CAST_higher"),
            )

    def test_site_context(self):
        self.assertEqual(Site(1, ("GCA", "ACA"), False).category, "B6_only")
        self.assertEqual(Site(1, ("GCG", "GCC"), False).category, "CAST_only")
        self.assertEqual(Site(1, ("GCC", "GCT"), False).category, "changed_H")
        self.assertEqual(Site(1, ("GCA", "GCA"), True).category, "same")

    def test_brackets(self):
        r = Row((0, 70, 140, 210, 280), "oPoPo", (True, True, False, True, True))
        self.assertEqual(r.bracketed_lengths(1, 3), (71, 71))
        self.assertIsNone(Row(r.pos, "?PoPo", r.shared).bracketed_lengths(1, 3))
        self.assertIsNone(Row(r.pos, "oP?Po", r.shared).bracketed_lengths(1, 3))


class SequenceTests(unittest.TestCase):
    def test_all_five_base_contexts(self):
        # Enumerate every local DNA context, including both crop boundaries,
        # without relying on the optimized eligibility equations as the oracle.
        for bases in product("ACGT", repeat=5):
            s = "AA" + "".join(bases) + "TT"
            edited, _, mask, gained, changed = geometry(s)
            a = targets(s)
            for i in (0, 2, 4):
                for idx, letter in enumerate("ACGT"):
                    if letter == s[i + 2]:
                        self.assertFalse(edited[idx, i])
                        continue
                    b = targets(s[: i + 2] + letter + s[i + 3 :])
                    self.assertEqual(
                        set(positions(i + 512, int(mask[i]))), set(a) - set(b)
                    )
                    self.assertEqual(gained[idx, i], len(set(b) - set(a)))
                    self.assertEqual(
                        changed[idx, i], sum(a[p] != b[p] for p in a.keys() & b.keys())
                    )

    def test_two_bases_share_one_neighbor(self):
        for seq, expected in [
            ("AATCGCTAA", (1, 3)),
            ("AAGCGCTAA", (3,)),
            ("AAGCGCGAA", ()),
        ]:
            codes = geometry(seq)[2]
            self.assertEqual(positions(2, int(codes[2])), expected)

    def test_edit_notation(self):
        self.assertEqual(parse_edit("G754A+C755T"), {754: ("G", "A"), 755: ("C", "T")})
        for x in ("A1A", "A1G+A1T", "G-1C", "T2048C", "INDEL", "", "C1N"):
            with self.assertRaises(ValueError):
                parse_edit(x)
        with self.assertRaises(ValueError):
            reference(CASES["one"][0], "T754A")

    def test_reference_examples(self):
        for kind, dropped, n in (("one", [755], 14), ("two", [796, 798], 12)):
            r = reference(*CASES[kind])
            self.assertEqual(r["reference"]["dropped"], dropped)
            self.assertEqual(sum(v["joined"] for v in r["reference"]["breaks"]), n)
            self.assertEqual(r["added"], [])
            self.assertNotIn("alternative", r)

    def test_json_preserves_existing_default(self):
        a, b = next(series(ROOT / "whole" / "demo.json", "predicted", None))
        x = a.matrix.copy()
        initial, grid = previous_align(a, b, False)
        self.assertIsNone(grid)
        out = supplied(a, b)
        self.assertEqual(initial["status"], out["default"])
        self.assertEqual(out["reference"]["dropped"], [1])
        self.assertEqual(out["alternative"]["dropped"], [7])
        self.assertTrue(np.array_equal(x, a.matrix))
        a.omitted = 1
        self.assertIn("skipped", supplied(a, b))

    @unittest.skipUnless(h5py, "Optional native HDF5 input")
    def test_native_hdf5_distinguishes_missing_from_absent(self):
        # The alternative loses one target at position 4. Its rows are unrelated
        # to the two reference rows. The mapping, not group order, selects WT.
        with tempfile.TemporaryDirectory() as folder:
            mapping = Path(folder) / "versions.tsv"
            mapping.write_text("window\tversion\tregion_id\nw\tWT\tb\nw\tG3A\ta\n")
            path = Path(folder) / "samples.h5"
            records = [
                ("a", "GCAACAGCAGCA", [1, 7, 10], [[1, 1, 1]]),
                ("b", "GCAGCAGCAGCA", [1, 4, 7, 10], [[1, 0, 1, 1], [1, -1, 1, 1]]),
            ]
            with h5py.File(path, "w") as f:
                f.attrs.update(schema="smfnet.samples", schema_version=2, num_regions=2)
                f.create_dataset("region_ids", data=[b"a", b"b"])
                for i, (label, dna, sites, calls) in enumerate(records):
                    g = f.create_group(f"regions/{i:08d}")
                    g.attrs.update(
                        region_id=label,
                        window_start=20,
                        model_input_length=20,
                        model_output_offset=4,
                    )
                    g.create_dataset("dna", data=["ACGT".index(c) for c in dna])
                    g.create_dataset("predicted/positions", data=sites)
                    g.create_dataset("predicted/smf", data=calls)
            a, b = next(series(path, "predicted", mapping))
            result = supplied(a, b)
            self.assertEqual(result["default"], "grid_changed")
            self.assertEqual(
                result["contexts"],
                [{"position": 4, "context": "GCA", "alternative": "ACA"}],
            )
            self.assertEqual(result["reference"]["dropped"], [4])
            self.assertEqual(result["alternative"]["dropped"], [])
            self.assertEqual(result["reference"]["intervals"][0]["erased"], [1])
            self.assertEqual(result["reference"]["intervals"][0]["unresolved"], [2])

    def test_original_design_selection(self):
        from design import panel, recount

        regions, changes = panel()
        self.assertEqual(len(regions), 10)
        self.assertEqual(len(changes), 735)
        recount()
        rows = list(read_csv(OUTPUT / "design.csv"))
        self.assertEqual(sum(int(r["edited_target"]) for r in rows), 66)
        self.assertTrue(
            all(r["included"] == "0" for r in rows if int(r["edited_target"]))
        )
        self.assertEqual(sum(int(r["included"]) for r in rows), 439)
        self.assertEqual(
            Counter((bool(r["lost"]), bool(r["gained"])) for r in rows),
            {
                (False, False): 439,
                (False, True): 170,
                (True, False): 112,
                (True, True): 14,
            },
        )
        self.assertTrue(
            all(int(r["interrupted_rows"]) == 0 for r in rows if not r["lost"])
        )
        locations = {
            (r["window"], r["version"][1:-1])
            for r in rows
            if int(r["interrupted_rows"])
        }
        self.assertEqual(len(locations), 25)

    def test_six_edits_reuse_one_recorded_mark(self):
        rows = [r for r in read_csv(OUTPUT / "design.csv") if int(r["joined_breaks"])]
        self.assertEqual(len(rows), 6)
        self.assertEqual({r["window"] for r in rows}, {"R00"})
        self.assertEqual({r["version"][1:-1] for r in rows}, {"720", "721"})
        events = set()
        for row in rows:
            result = reference("chr16:42769484-42771598", row["version"])
            events.update(
                (item["row"], tuple(item["separator"]))
                for item in result["reference"]["breaks"]
                if item["joined"]
            )
        self.assertEqual(events, {(83, (721,))})

    def test_all_risk_categories(self):
        p = np.array([0, 70, 140, 210, 280])
        x = np.array(
            [[0, 1, 0, 1, 0], [0, 1, -1, 1, 0], [0, 1, 1, 1, 0], [0, -1, 0, 1, 0]],
            dtype="int8",
        )
        y = x.copy()
        r = inspect_side(p, x, [0, 70, 210, 280], np.arange(1, 5))
        self.assertEqual(
            r["breaks"], [dict(row=1, left=70, right=210, separator=[140], joined=True)]
        )
        self.assertEqual(r["intervals"][0]["erased"], [1])
        self.assertEqual(r["intervals"][0]["unresolved"], [2])
        self.assertEqual(r["intervals"][0]["unobserved_ends"], 1)
        self.assertFalse(inspect_side(p, x, p, np.arange(1, 5))["breaks"])
        self.assertTrue(np.array_equal(x, y))

    def test_original_screen(self):
        index = screen(INPUT)
        self.assertEqual(len(index), 790)
        self.assertEqual(sum(bool(m["eligibility"]) for _, m in index.values()), 65)
        self.assertEqual(index["R06", "G1299T"][1]["eligibility"], [1300])


class PilotTests(unittest.TestCase):
    def test_matching_preserves_log_interactions(self):
        from pilot import BITS, matched

        a = np.arange(1, 17, dtype=float) / 136
        b = a[::-1]
        q = matched(a, b)
        np.testing.assert_allclose(q @ BITS, b @ BITS, atol=1e-12, rtol=0)
        # A constant and four main effects must explain the entire log ratio.
        columns = np.column_stack([np.ones(16), BITS])
        lr = np.log(q / a)
        beta, *_ = np.linalg.lstsq(columns, lr, rcond=None)
        np.testing.assert_allclose(columns @ beta, lr, atol=1e-12, rtol=0)

    def test_pair_score_matches_normalized_likelihood(self):
        from pilot import log_score

        a = np.arange(1, 17, dtype=float) / 136
        b = a[::-1]
        unnormalized = a[:, None] * b[None, :]
        posterior = unnormalized / (unnormalized + unnormalized.T)
        np.testing.assert_allclose(np.exp(log_score(a, b)) / 2, posterior)
        np.testing.assert_allclose(np.diag(log_score(a, b)), 0, atol=1e-15)
        with self.assertRaises(ValueError):
            log_score(a, np.zeros(16))

    def test_dependence_only_control(self):
        from pilot import BITS, contrasts

        even = BITS.sum(axis=1) % 2 == 0
        a = np.where(even, 0.9, 0.1) / 8
        b = np.where(even, 0.1, 0.9) / 8
        # Identical site means with opposite parity. A distribution that fits
        # the true joint pattern should beat both baselines and chance.
        means = a @ contrasts(a, b) @ b
        self.assertTrue(np.all(means > 0))
        np.testing.assert_allclose(means, means[0])
        np.testing.assert_allclose(contrasts(a, a), 0, atol=1e-14)

    def test_pilot_uses_same_four_sites_in_either_grid(self):
        from pilot import measured, predictions

        narrow, expanded = load(), load(rule="dual")
        self.assertEqual(len(predictions(expanded)), 66)
        for a, b in zip(narrow, expanded, strict=True):
            self.assertEqual(a.k, b.k)
            np.testing.assert_array_equal(measured(a), measured(b))

    def test_equal_region_weight_and_both_libraries(self):
        from pilot import summarize

        scores = np.zeros((3, 2, 3))
        scores[:, 0, :] = 1
        scores[:, 1, :] = -1
        for control in summarize(scores):
            self.assertEqual(tuple(map(float, control[3:])), (0, 0, 0, 1, -1))


class StudyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = load()

    def test_raw_key(self):
        gaps = [g for w in self.data for g in find_gaps(w)]
        self.assertEqual(rank_examples(gaps)[0], (5, 1, -18, 26))
        hits = [g for g in gaps if g.key == (5, 1, -18, 26) and g.erased]
        self.assertEqual([g.fragment for g in hits], [488, 2445])
        self.assertEqual([g.tight for g in hits], [False, True])
        self.assertEqual([g.lengths for g in hits], [(15, 155), None])

    def test_both_labeling_contexts(self):
        from crosscheck import combined

        self.assertEqual(combined(), 31)
        extra = list(read_csv(OUTPUT / "follow.csv"))
        self.assertEqual(
            Counter(r["same_span"] for r in extra),
            Counter(still_hidden=10, other_accessible=1, now_shared=3),
        )
        self.assertEqual(sum(int(r["still_local"]) for r in extra), 10)

    def test_restrict_target_rule(self):
        from records_io import restrict

        w = next(w for w in load(rule="dual") if w.k == 40)
        x = next(f for f in w.fragments if f.id == 1815)
        self.assertEqual(x.calls[[s.pos for s in w.sites].index(-1)], "o")
        site = next(s for s in w.sites if s.pos == -1)
        self.assertTrue(site.both)
        self.assertFalse(site.shared)
        self.assertFalse(
            next(s for s in restrict([w], "gch")[0].sites if s.pos == -1).both
        )

    def test_support_is_molecule_specific(self):
        events = [
            r
            for r in read_csv(OUTPUT / "dual_loss_evidence.csv")
            if r["result"] == "erased"
        ]
        self.assertEqual(len(events), 672)
        self.assertEqual(len(set(r["fragment"] for r in events)), 29)
        self.assertEqual(
            len(set((r["locus"], r["left"], r["right"]) for r in events)), 580
        )

    def test_context_counts(self):
        hits = [
            r
            for r in read_csv(OUTPUT / "lost_contexts.csv")
            if r["library"] in ("CII", "CI")
        ]
        self.assertEqual(sum(int(r["C_on_both"]) for r in hits), 24)
        self.assertEqual(len(set(r["fragment"] for r in hits)), 29)

    def test_raw_counts(self):
        direct = one("fragments.csv", subset="primary")
        for key, n in zip(
            "total exposed protected erased erased_loci long70".split(),
            [2645, 474, 179, 14, 11, 0],
        ):
            self.assertEqual(int(direct[key]), n)
        evidence = list(read_csv(OUTPUT / "loss_evidence.csv"))
        self.assertEqual(len({r["fragment"] for r in evidence}), 14)
        self.assertEqual(len(evidence), 240)
        self.assertEqual(
            len({(r["locus"], r["left"], r["right"]) for r in evidence}), 219
        )

    def test_version_controlled_geometry(self):
        r = one("comparisons.csv", subset="primary", type="loss")
        self.assertEqual(
            int(r["shared"]),
            sum(
                int(r[s])
                for s in ["both_incomplete", "leading_incomplete", "direction_possible"]
            ),
        )
        self.assertEqual(int(r["native_opposite"]), 0)
        self.assertEqual(int(r["all_three"]), 15)

    def test_unknown_on_original_and_edit(self):
        r = one("sides.csv", window="R06", side="edited")
        self.assertLess(float(r["within_max"]), 0)
        r = one("sides.csv", window="R06", side="both")
        self.assertGreater(float(r["within_max"]), 0)
        self.assertLess(float(r["within_min"]), 0)

    def test_compression_is_deterministic(self):
        with tempfile.TemporaryDirectory() as folder:
            a, b = [Path(folder) / name for name in ("a.csv.gz", "b.csv.gz")]
            for target in (a, b):
                write_csv(target, "name n", [("x", 1)])
            self.assertEqual(a.read_bytes(), b.read_bytes())


if __name__ == "__main__":
    unittest.main()
