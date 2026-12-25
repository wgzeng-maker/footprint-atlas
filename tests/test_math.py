"""Independent small-case calculations for sparse and complete molecular grids."""

import unittest
from itertools import combinations, product
from math import comb
from fractions import Fraction
import numpy as np

from footprint_atlas import design, observability as obs, pairs, profiles
from footprint_atlas.confirmation import (
    nominate,
    test_counts as conditional,
    direction_test,
    score,
)
from footprint_atlas.core import scan


def completions(x):
    where = np.where(x == -1)
    for bits in product((0, 1), repeat=len(where[0])):
        c = x.copy()
        c[where] = bits
        yield c


class Coverage(unittest.TestCase):
    def test_all_starts_with_gaps(self):
        p = np.array([5, 9, 11, 12, 19])
        calls = np.array(list(product((-1, 0, 1), repeat=5)), int)
        for width in (1, 2, 6, 10, 17, 18, 19):
            for x in (calls, calls[:0], calls[-11:], np.tile(calls, (3, 1))):
                runs = obs.tracks(p, x, 4, 21, width)
                starts = []
                targets = []
                observations = []
                for a, b, n, missing, one in runs:
                    self.assertLess(a, b)
                    for start in range(a, b):
                        starts.append(start)
                        mask = (p >= start) & (p < start + width)
                        self.assertEqual(n, mask.sum())
                        targets.append(mask.sum())
                        c = (x[:, mask] != -1).sum(1)
                        self.assertEqual(
                            (missing, one), ((c == 0).sum(), (c == 1).sum())
                        )
                        observations.extend(c)
                self.assertEqual(starts, list(range(4, 22 - width)))
                s = obs.opportunities(p, x, 4, 21, width)
                self.assertEqual(
                    (s["zero"], s["one"]), (targets.count(0), targets.count(1))
                )
                self.assertEqual(
                    (s["unread"], s["single"]),
                    (observations.count(0), observations.count(1)),
                )
                self.assertEqual(
                    s["unread"] + s["single"] + s["several"], s["placements"] * len(x)
                )

    def test_no_target_and_boundaries(self):
        self.assertEqual(
            obs.longest(np.array([], int), 5, 54),
            {"gap": 49, "gap_start": 5, "gap_stop": 54},
        )
        self.assertEqual(obs.longest(np.array([5, 7, 8]), 5, 10)["gap_start"], 6)
        self.assertEqual(obs.longest(np.arange(4, 12), 4, 12)["gap"], 0)
        p = np.array([5, 7])
        x = np.array([[1, -1], [0, -1]])
        self.assertEqual(obs.span(p, x, 8, 10)["status"], "no_target")
        self.assertEqual(obs.span(p, x, 7, 8)["status"], "no_calls")
        self.assertEqual(obs.span(p, x[:0], 4, 8)["status"], "no_rows")
        self.assertEqual(obs.span(p, x, 4, 8)["status"], "one_at_most")
        self.assertEqual(
            obs.span(p, np.ones_like(x), 4, 8)["status"], "multiple_possible"
        )


class Bounds(unittest.TestCase):
    def test_position_bounds_even_inside_the_defining_flanks(self):
        # Fix five complete rows per group. The last three ambiguous rows
        # can switch memberships and calls. Brute force every joint completion.
        fixed = np.repeat(
            np.array(
                [[a, a, b, b, z] for a, b in product((0, 1), repeat=2) for z in (0, 1)]
            ),
            3,
            axis=0,
        )
        left, right = (
            np.array([True, True, False, False, False]),
            np.array([False, False, True, True, False]),
        )
        rows = np.array([[-1, 0, 1, -1, -1], [1, -1, 0, -1, 1], [0, 0, 0, 0, -1]])
        x = np.vstack([fixed, rows])
        for threshold in (25, 50, 65, 100):
            forced, maybe = obs.compatible(x, left, right, threshold)
            true = []
            for y in completions(x):
                code = 2 * ((100 * y[:, left].mean(1)) >= threshold).astype(int)
                code += (100 * y[:, right].mean(1)) >= threshold
                true.append([y[code == i].mean(0) for i in range(4)])
            expected = np.stack((np.min(true, axis=0), np.max(true, axis=0)), axis=-1)
            for i, label in enumerate(("LL", "LH", "HL", "HH")):
                counts = obs.profile(
                    x, forced[i], maybe[i], left, right, label, threshold
                )
                bounds = [profiles.limits(int(forced[i].sum()), v) for v in counts]
                np.testing.assert_allclose(bounds, expected[i], rtol=0, atol=1e-14)
        self.assertEqual(profiles.limits(4, (2, 4, 0, 0)), (None, None))
        # Setting a sole defining bit to zero cannot simultaneously put the row in High.
        z = np.array([[0, -1, 1], [1, 0, -1], [-1, 1, -1]])
        a, b = np.array([True, False, False]), np.array([False, True, False])
        must, can = obs.compatible(z, a, b, 50)
        self.assertEqual(
            obs.profile(z, must[3], can[3], a, b, "HH", 50)[0], [0, 0, 0, 1]
        )

    def test_assignments_all_missing_patterns(self):
        left = np.array([True, True, False, False])
        right = ~left
        rows = np.array(list(product((-1, 0, 1), repeat=4)))
        for cutoff in (25, 50, 65, 100):
            fixed, maybe = obs.compatible(rows, left, right, cutoff)
            for i, row in enumerate(rows):
                labels = {
                    2 * int(100 * c[:2].mean() >= cutoff)
                    + int(100 * c[2:].mean() >= cutoff)
                    for c in completions(row)
                }
                self.assertEqual(set(np.flatnonzero(maybe[:, i])), labels)
                self.assertEqual(
                    set(np.flatnonzero(fixed[:, i])),
                    labels if len(labels) == 1 else set(),
                )

    def test_joint_membership_and_averages(self):
        # Optional memberships and unknown outside observations may be combined freely.
        x = np.array(
            [
                [0, 0, 0, 1],
                [0, 0, 0, 1],
                [0, 0, 1, 1],
                [0, 0, 0, 0],
                [0, 0, 1, -1],
                [-1, 0, -1, 1],
                [-1, -1, 0, -1],
                [1, 1, 1, 1],
            ]
        )
        fixed, maybe = obs.compatible(
            x, np.array([1, 0, 0, 0], bool), np.array([0, 1, 0, 0], bool), 50
        )
        lo, hi, sd = obs.conditional(x[:, 2:], fixed[0], maybe[0])
        direct = [c[(c[:, :2] == 0).all(1), 2:].mean() for c in completions(x)]
        self.assertAlmostEqual(lo, min(direct))
        self.assertAlmostEqual(hi, max(direct))
        self.assertIsNone(sd)
        self.assertEqual(
            obs.conditional(x[:, 2:], fixed[1], maybe[1]), (None, None, None)
        )

    def test_exact_counts_and_bounds_for_pairs(self):
        rows = np.array(list(product((-1, 0, 1), repeat=2)))
        ij = (np.array([0]), np.array([1]))
        for part in combinations(rows, 3):
            x = np.stack(part)
            counts = pairs.counts(x, ij)
            direct = [
                sum(tuple(row) == k for row in part) for k in product((0, 1), repeat=2)
            ]
            self.assertEqual(counts[0].tolist(), direct)
            lo, hi = pairs.agreement_range(counts, len(x))
            same = [(c[:, 0] == c[:, 1]).mean() for c in completions(x)]
            self.assertAlmostEqual(lo[0], min(same))
            self.assertAlmostEqual(hi[0], max(same))


class Audit(unittest.TestCase):
    def test_hypergeometric_intervals_exhaust_small_pools(self):
        for population in range(16):
            for selected in range(population + 1):
                coverage = [0] * (population + 1)
                den = comb(population, selected)
                for hits in range(selected + 1):
                    inside = []
                    for good in range(population + 1):
                        ways = [
                            comb(good, k) * comb(population - good, selected - k)
                            for k in range(selected + 1)
                        ]
                        if min(sum(ways[: hits + 1]), sum(ways[hits:])) * 40 >= den:
                            inside.append(good)
                            coverage[good] += ways[hits]
                    self.assertEqual(
                        design.coverage_interval(population, selected, hits),
                        [min(inside), max(inside)],
                    )
                self.assertGreaterEqual(min(coverage) * 20, 19 * den)

    def test_partial_audit(self):
        rows = [
            dict(decision="audit" if i < 10 else "defer", edit=i) for i in range(35)
        ]
        partial = {i: False for i in range(9)}
        a = design.audit_summary(rows, partial)
        self.assertEqual(a["missing"], 1)
        self.assertIsNone(a["estimate"])
        for outcome in (True, False):
            b = design.audit_summary(rows, {**partial, 9: outcome})
            self.assertLessEqual(a["low"], b["low"])
            self.assertGreaterEqual(a["high"], b["high"])
        self.assertEqual(design.coverage_interval(503, 51, 0), [0, 33])
        self.assertEqual(design.coverage_interval(500, 0, 0), [0, 500])


class Conditional(unittest.TestCase):
    def test_one_site_law(self):
        for n, m in product(range(5), repeat=2):
            for x, y in product(range(n + 1), range(m + 1)):
                t = conditional("site", (n - x, x, 0, 0), (m - y, y, 0, 0))
                brute = [
                    sum(i < x + y for i in selected)
                    for selected in combinations(range(n + m), m)
                ]
                exact = Fraction(sum(k >= y for k in brute), len(brute))
                self.assertEqual(t.tail(1), exact)

    def test_no_information(self):
        t = conditional("agreement", (0, 1, 0, 0), (0, 2, 0, 0))
        self.assertFalse(score(direction_test([t], -1), 3)["attainable"])
        t = conditional("association", (4, 1, 1, 4), (1, 4, 4, 1))
        self.assertEqual(score(direction_test([t], 0), 3)["p"], 1)
        self.assertLess(t.tail(-1), t.tail(1))

    def test_ties_follow_coordinates_not_a_third_preference(self):
        # Enumerate deterministic binary cases until the legacy tie breaker differs.
        found = False
        p = np.array([9, 13, 15, 24])
        x = np.array([[0, 0, 1, 0], [1, 1, 1, 1], [0, 0, 0, 0], [1, 0, 0, 1]])
        for v in product((0, 1), repeat=8):
            y = np.array([v[:4], v[4:], [1, 0, 1, 0], [0, 1, 1, 0]])
            s = scan(x, y, np.triu_indices(4, 1))
            best = min(range(6), key=lambda i: (-s.surplus[i], -abs(s.same[i]), i))
            if best == s.best():
                continue
            found = True
            last = list(nominate(p, x, y))[-1]
            self.assertEqual(
                [last["left"], last["right"]], [p[indices[best]] for indices in s.ij]
            )
            break
        self.assertTrue(found)

    def test_fixed_odds_cannot_explain_positive_population_surplus(self):
        def joint(u, v, theta):
            lo, hi = max(0, u + v - 1), min(u, v)
            for _ in range(60):
                j = (lo + hi) / 2
                if j * (1 - u - v + j) < theta * (u - j) * (v - j):
                    lo = j
                else:
                    hi = j
            return (lo + hi) / 2

        for theta in (1e-4, 0.1, 1, 10, 1e4):
            pts = [
                (u, v, 1 - u - v + 2 * joint(u, v, theta))
                for u, v in product((0, 0.01, 0.25, 0.5, 0.98, 1), repeat=2)
            ]
            for (u, v, a), (x, y, b) in combinations(pts, 2):
                self.assertLessEqual(abs(a - b), abs(x - u) + abs(y - v) + 1e-10)


if __name__ == "__main__":
    unittest.main()
