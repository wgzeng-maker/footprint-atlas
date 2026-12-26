"""Independent counts, sign laws and small integer alternatives."""

from collections import Counter
from fractions import Fraction
from itertools import product, combinations
import unittest

import numpy as np

from footprint_atlas.combination_math import additive, tail, triple_constraints
from footprint_atlas.combination_search import Space, segments, triples
from footprint_atlas.patch_search import Span


class Signed(unittest.TestCase):
    def test_minimum(self):
        # Check against every possible four-cell count table at equal depth.
        tables = [q for q in product(range(3), repeat=4) if sum(q) == 2]
        for p, a, b in product(tables, repeat=3):
            q, e, s = additive(p, a, b)
            self.assertEqual(
                s, min(sum(abs(i - j) for i, j in zip(q, d)) for d in tables) // 2
            )
            self.assertEqual(s, -sum(q[k] for k in e))
            self.assertEqual(
                s,
                max(
                    -sum(c * x for c, x in zip(q, v))
                    for v in product(range(2), repeat=4)
                ),
            )

    def test_bad_inputs(self):
        for args in [
            ([1], [1, 0], [1]),
            ([1], [1], [2]),
            ([1], [1], [1.0]),
            ([0], [0], [0]),
            ([-1, 2], [0, 1], [0, 1]),
        ]:
            with self.assertRaises(ValueError):
                additive(*args)
        for args in [(129, 0), (1, 2), (0, -1), (True, 1), (1, -3)]:
            with self.assertRaises(ValueError):
                tail(*args)
        with self.assertRaises(ValueError):
            triple_constraints([1] * 7)

    def test_tail(self):
        # Enumerate the signs directly instead of counting failures.
        for m in range(9):
            possible = [
                Counter(map(sum, product(*([[-1, 1]] * (m - j) + [[-2, 1, 1]] * j))))
                for j in range(m + 1)
            ]
            for s in range(1, m + 1):
                v = max(
                    Fraction(sum(n for k, n in t.items() if k >= s), t.total())
                    for t in possible
                )
                self.assertEqual(tail(m, s), v)
            self.assertEqual(tail(m, m), Fraction(2, 3) ** m)
            self.assertEqual(tail(m, 0), 1)
        self.assertLess(tail(128, 128), Fraction(1, 974500))
        self.assertGreater(tail(8, 8), Fraction(1, 974500))

    def test_compatibility(self):
        # Arbitrary signed tables including invalid one- and two-site margins.
        for q in product((-1, 0, 1), repeat=8):
            if sum(q) <= 0:
                continue
            pairs, groups, (lo, hi) = triple_constraints(q)
            self.assertEqual(lo <= hi, min(pairs + groups) >= 0)
            if min(pairs) >= 0:
                self.assertLessEqual(sum(x < 0 for x in groups), 1)
            for t in range(-2, 3):
                shifted = [x + t * (-1) ** i.bit_count() for i, x in enumerate(q)]
                self.assertEqual(min(shifted) >= 0, lo <= t <= hi)
                self.assertEqual(triple_constraints(shifted)[:2], (pairs, groups))

    def test_local_vs_global(self):
        # All pairs insist on opposite calls. Each alone is a valid table.
        q = (-1, 1, 1, 1, 1, 1, 1, -1)
        pairs, groups, interval = triple_constraints(q)
        self.assertEqual(pairs, (0, 2, 2, 0) * 3)
        self.assertEqual(groups, (-2, 2, 2, 2))
        self.assertEqual(interval, (1, -1))


class Discovery(unittest.TestCase):
    def test_indices(self):
        for w in [2, 3, 10, 33]:
            edges = list(combinations(range(w), 2))
            obs = [
                (edges[a], edges[b], edges[c])
                for group in triples(w, 37)
                for a, b, c in zip(*group)
            ]
            self.assertEqual(
                obs, [((i, j), (i, k), (j, k)) for i, j, k in combinations(range(w), 3)]
            )

    def test_exclusions(self):
        for s in [[], [10, 20], [3, 7, 26, 31], [8, 8, 8], [2, 9, 50, 94]]:
            for r in range(10):
                parts = segments(6, 27, s, r)
                self.assertEqual(
                    [p for a, b in parts for p in range(a, b + 1)],
                    [p for p in range(6, 27) if all(abs(p - t) > r for t in s)],
                )

    def test_impossible_triple(self):
        words = [
            np.repeat([0, 7], 32),
            np.tile(range(8), 8),
            np.tile(range(7, -1, -1), 8),
        ]
        x = ((np.asarray(words)[:, :, None] >> [2, 1, 0]) & 1).astype(np.uint8)
        chosen = list(Space(x, np.asarray([12, 16, 20]), [(0, 160)]).choose(1, 2))
        self.assertEqual([r.violation[2] for r in chosen], [0, 0, 0, 0, 32])
        self.assertEqual(chosen[2].span, (6, 20, 2))
        self.assertEqual(chosen[2].tied, 7)
        self.assertEqual(chosen[4].violation[1], (0,))

    def test_compare_enumeration(self):
        rng = np.random.default_rng(23)
        for _ in range(14):
            sites = np.sort(rng.choice(20, 7, replace=False))
            x = (rng.random((3, 64, 7)) < rng.uniform(0.05, 0.95, (3, 1, 7))).astype(
                np.uint8
            )

            def hist(c, f, k=0):
                def label(bits):
                    if f == "pair":
                        return 2 * bits[0] + bits[1]
                    if f == "triangle":
                        return [0, 1, 2, 3, 3, 2, 1, 0][
                            4 * bits[0] + 2 * bits[1] + bits[2]
                        ]
                    if f == "site":
                        return bits[0]
                    return int(sum(bits) >= k)

                return tuple(
                    tuple(
                        np.bincount(
                            [label(list(map(int, r))) for r in b],
                            minlength=4 if f in ("pair", "triangle") else 2,
                        ).tolist()
                    )
                    for b in x[:, :, c]
                )

            for hit in Space(
                x, sites, [(0, 19)], Span(6, 2), Span(11, 4, False, (2, 3))
            ).choose(1, 2):
                f = hit.family
                rows = []
                if f in ("short", "long"):
                    width, minimum, num, den = (
                        (6, 2, 1, 2) if f == "short" else (11, 4, 2, 3)
                    )
                    for a in range(21 - width):
                        c = tuple(np.flatnonzero((sites >= a) & (sites < a + width)))
                        if len(c) >= minimum:
                            k = (num * len(c) + den - 1) // den
                            rows.append((c, (a, a + width - 1, k), hist(c, f, k)))
                else:
                    for c in combinations(
                        range(7), dict(site=1, pair=2, triangle=3)[f]
                    ):
                        if f == "triangle" and any(
                            additive(*hist(d, "pair"))[2] for d in combinations(c, 2)
                        ):
                            continue
                        rows.append((c, (), hist(c, f)))
                self.assertEqual(hit.eligible, len(rows))
                if rows:
                    score = [additive(*h)[2] for _, _, h in rows]
                    self.assertEqual(hit.tied, score.count(max(score)))
                    self.assertEqual(
                        (hit.columns, hit.span, hit.pilot),
                        rows[score.index(max(score))],
                    )

    def test_empty(self):
        space = Space(np.zeros((3, 64, 0), int), np.empty(0, int), [])
        self.assertEqual([h.tied for h in space.choose(1, 2)], [0] * 5)
