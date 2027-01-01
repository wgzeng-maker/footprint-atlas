"""Verify the exact finite-site limits by direct rearrangements and missing-call assignments."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from unittest import TestCase

from footprint_atlas.compact_evidence import ranges, sufficient, product as independent
from footprint_atlas.letters import agreement, separate


def hist(pairs):
    return tuple(pairs.count(i) for i in range(9))


def assignments(o):
    # 0/1 entries stand for the two accessibility states, 2 for an omitted call.
    states = [(0, 0), (0, 1), (1, 0), (1, 1), (0, 2), (1, 2), (2, 0), (2, 1), (2, 2)]
    opts = [
        tuple((a, b) for a, b in states[:4] if x in (a, 2) and y in (b, 2))
        for x, y in (states[k] for k in o)
    ]
    baseline = set()
    visible = set()
    for calls in product(*opts):
        x, y = zip(*calls)
        visible.add(sum(i == j for i, j in calls))
        # Enumerate every
        # arrangement of its binary values.
        for z in product(range(2), repeat=len(y)):
            if sum(z) == sum(y):
                baseline.add(sum(i == j for i, j in zip(x, z)))
    return tuple(F(f(a), len(o)) for a in (visible, baseline) for f in (min, max))


class Reassignment(TestCase):
    def test_all_partial(self):
        for n in (1, 2, 3, 4):
            for o in combinations_with_replacement(range(9), n):
                h = hist(o)
                a, b, c, d = assignments(o)
                self.assertEqual((a, b), agreement(h))
                self.assertEqual((c, d), separate(h))
                if n > sum(h[:4]):
                    self.assertIsNone(independent(h))
                else:
                    self.assertTrue(c <= independent(h) <= d)

    def test_thresholds(self):
        table = [hist(t) for t in combinations_with_replacement(range(4), 4)]
        choices = set()
        for a, b in product(table, repeat=2):
            lo1, hi1, x1, y1 = assignments(
                tuple(i for i, z in enumerate(a) for j in range(z))
            )
            lo2, hi2, x2, y2 = assignments(
                tuple(i for i, z in enumerate(b) for j in range(z))
            )
            h = ranges(a, b)
            self.assertEqual(
                h,
                dict(
                    sites=(x2 - y1, y2 - x1),
                    original=(x2 - hi1, y2 - lo1),
                    edited=(lo2 - y1, hi2 - x1),
                    paired=(lo2 - hi1, hi2 - lo1),
                ),
            )
            for sign in (-1, 1):
                for p in (0, 25, 50, 100):
                    choice = sufficient([h], sign, p)
                    choices.add(choice)
                    verdict = {
                        k: all(z * sign > 0 and z * sign * 100 >= p for z in pairs)
                        for k, pairs in h.items()
                    }
                    self.assertEqual(choice == "none", not verdict["paired"])
                    self.assertEqual(choice == "sites", verdict["sites"])
                    self.assertEqual(
                        choice in ("either", "sites", "original"), verdict["original"]
                    )
                    self.assertEqual(
                        choice in ("either", "sites", "edited"), verdict["edited"]
                    )
        self.assertEqual(
            choices, {"none", "sites", "both", "original", "edited", "either"}
        )

    def test_10_crosses_differently(self):
        a = (43, 577, 19, 193)
        b = (111, 101, 131, 489)
        self.assertEqual(sufficient([ranges(a, b)], 1, 10), "sites")
        a = (95, 64, 458, 215)
        b = (70, 179, 132, 451)
        self.assertEqual(sufficient([ranges(a, b)], 1, 10), "both")
        self.assertEqual(sufficient([ranges(a, b)], 1, 9), "edited")
        self.assertEqual(sufficient([ranges(a, b)], 1, 0), "either")
        self.assertEqual(ranges(a, b)["edited"][0], F(83, 832))
