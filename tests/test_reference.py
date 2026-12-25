"""Compare the group distances to direct assignments, including missing readings."""

import unittest
from itertools import product, combinations_with_replacement

import numpy as np

from footprint_atlas import compatibility as comp, data, reference
from footprint_atlas.design import Settings, grid, plan
from footprint_atlas.observability import compatible
from reference.flow import unmatched


def tally(values):
    return [values.count(i) for i in range(16)]


def completions(a, b):
    # All distinct two-row histograms after committing each row to one label.
    return {
        tuple(sorted([i, j]))
        for i in comp.SINGLE
        if a & i
        for j in comp.SINGLE
        if b & j
    }


class Bounds(unittest.TestCase):
    def test_paired_and_single_side_rules(self):
        # The same two single-side percentages can hide opposite arrangements.
        a = tally([1, 8])
        b = tally([2, 4])
        self.assertEqual(
            comp.limits(a, b)["flanks"], dict(left=0, right=0, gain=1, crosses=True)
        )
        # One high-left side can be required even with the right side missing.
        c = comp.limits(tally([12, 12]), tally([3, 12, 3]))["flanks"]
        self.assertEqual(c, dict(left=2 / 3, right=0, gain=0, crosses=False))
        # Preserve exact threshold ties, including a one-flank tie.
        d = comp.limits(tally([1] * 9 + [8] * 11), tally([1] * 10 + [2] + [8] * 9))
        self.assertTrue(d["low"] == 0.1 and not d["flanks"]["crosses"])
        e = comp.limits(tally([1] * 9 + [8] * 11), tally([1] * 9 + [2, 4] + [8] * 9))
        self.assertEqual(e["low"], 0.1)
        self.assertTrue(e["flanks"]["crosses"])

    def test_discarding_the_pairing_is_sharp(self):
        # For each possible pair of margins, enumerate every table of
        # n=1..5 rows. Contrast the nearest two such tables with the larger
        # of the two marginal distances. This is independent of the flow code.
        from collections import defaultdict

        for n in range(1, 6):
            groups = defaultdict(list)
            for seq in combinations_with_replacement(range(4), n):
                counts = tuple(seq.count(i) for i in range(4))
                groups[counts[2] + counts[3], counts[1] + counts[3]].append(counts)
            for a, b in product(groups, repeat=2):
                nearest = min(
                    sum(abs(i - j) for i, j in zip(u, v, strict=True)) // 2
                    for u, v in product(groups[a], groups[b])
                )
                self.assertEqual(nearest, max(abs(a[0] - b[0]), abs(a[1] - b[1])))

    def test_joint_constraint(self):
        # Every group separately fits. Both first labels together need more than
        # half of the mass and only one of two rows can supply them.
        p = tally([1, 2, 4])
        q = tally([3, 12])
        s = comp.gap(p, q)
        self.assertEqual(s["single"], 0)
        self.assertEqual(s["distance"], 1 / 6)
        self.assertEqual(s["witness"], "LL|LH")
        self.assertEqual(s["numerator"], unmatched(p, q))
        self.assertEqual(comp.gap(q, p)["distance"], 1 / 6)
        self.assertEqual(comp.limits(tally([3]), tally([1, 2]))["low"], 0)
        with self.assertRaises(ValueError):
            comp.limits(tally([]), q)

    def test_all_two_row_choice_sets(self):
        variants = list(combinations_with_replacement(comp.MASKS, 2))
        fixed = {k: completions(*k) for k in variants}
        for i, v in enumerate(variants):
            for w in variants[i:]:
                # Total variation of two rows equals 0, 1/2 or 1. With equal
                # denominators an integral matching attains the fractional optimum.
                best = (
                    0
                    if fixed[v] & fixed[w]
                    else (1 if (v[0] | v[1]) & (w[0] | w[1]) else 2)
                )
                worst = max(
                    0 if a == b else (1 if set(a) & set(b) else 2)
                    for a, b in product(fixed[v], fixed[w])
                )
                bounds = comp.limits(tally(v), tally(w))
                self.assertEqual((bounds["low"], bounds["high"]), (best / 2, worst / 2))
                self.assertEqual(bounds["numerator"], unmatched(tally(v), tally(w)))

    def test_cartesian_projection(self):
        x = np.array(list(product((0, 1), repeat=5)))
        m = np.array(list(product((-1, 0, 1), repeat=5)))
        m = np.tile(m, (3, 1))
        left = np.array([True, True, False, False, False])
        right = np.array([False, False, True, True, False])
        for threshold in (25, 50, 65, 100):
            patterns = np.where(m[:, None, :] < 0, -1, x[None, :, :]).reshape(-1, 5)
            possible = compatible(patterns, left, right, threshold)[1]
            counts = comp.projected_counts(x, m, left, right, threshold)
            self.assertEqual(counts, comp.histogram(possible))
            self.assertEqual(
                counts,
                comp.projected_counts(
                    x, np.where(m < 0, -1, 1 - m), left, right, threshold
                ),
            )
        with self.assertRaises(ValueError):
            comp.projected_counts(m, x, left, right, 50)


class Original(unittest.TestCase):
    def test_reference_mask_eligibility_and_no_leakage(self):
        blocks = data.checked(data.files("archive"), "predicted")
        w = next(w for w in blocks if w.name == "R01")
        cfg = Settings()
        ordered = plan([w], cfg)
        z = reference.labels(w, cfg)
        self.assertEqual((z["resolved"], sum(z["observed"])), (82, 146))
        self.assertEqual(z["selection"]["bracketed"]["rows"], 112)
        self.assertEqual(z["selection"]["bracketed"]["resolved"], 79)
        sample = reference.stress(w, "G922T", cfg, spanning=True)
        self.assertEqual(sample["witness"], "HL|HH")
        self.assertEqual(sample["complete"], 65 / 128)
        self.assertAlmostEqual(sample["low"], 0.311314174107)
        self.assertAlmostEqual(sample["high"], 0.579799107143)
        w.measured["WT"][:] = 0
        complete = reference.stress(w, "G922T", cfg)
        self.assertEqual(complete["low"], complete["high"])
        w.measured["WT"][:] = -1
        empty = reference.stress(w, "G922T", cfg)
        self.assertEqual((empty["low"], empty["high"]), (0, 1))
        self.assertIsNone(reference.stress(w, "G922T", cfg, spanning=True))
        self.assertEqual(ordered, plan([w], cfg))

    def test_window_order_and_identical_masks(self):
        w = next(w for w in data.files("archive") if w.name == "W75")
        cfg = Settings()
        s = reference.labels(w, cfg)["later_gap"]
        self.assertEqual(s["single"], 0)
        self.assertAlmostEqual(s["distance"], 102 / 128 - 144 / 194)
        self.assertEqual(s["witness"], "LH|HH")
        adj = grid(w, "A898C", cfg, groups=True)
        self.assertFalse(adj.blocked)
        self.assertEqual(reference.labels(w, cfg)["resolved"], 105)
        forward = reference.stress(w, "A898C", cfg)
        w.measured["WT"] = w.measured["WT"][::-1]
        self.assertEqual(forward, reference.stress(w, "A898C", cfg))


if __name__ == "__main__":
    unittest.main()
