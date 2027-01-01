"""Check all solutions in small cases without using the optimization routines."""

from itertools import combinations, product
from unittest import TestCase

from footprint_atlas.cover import minimum
from .site_cover import smallest
from .study import held


def solve_explicit(needs, weight):
    pairs = sorted(set().union(*needs.values()))
    for k in range(1 + len(pairs)):
        feasible = [
            c
            for c in combinations(pairs, k)
            if all(o.intersection(c) for o in needs.values())
        ]
        if feasible:
            break
    shown = min(feasible, key=lambda c: (-sum(weight[p] for p in c), c))
    union = set.union(*map(set, feasible))
    shared = set.intersection(*map(set, feasible))
    return shown, union, shared, feasible


def by_vertices(needs):
    sites = sorted({i for g in needs.values() for e in g for i in e})
    for k in range(len(sites) + 1):
        for s in combinations(sites, k):
            if all(any(i in s and j in s for i, j in g) for g in needs.values()):
                return k


class Exhaustive(TestCase):
    def test_every_three_by_four_table(self):
        pairs = ((1, 2), (1, 3), (2, 3), (3, 4))
        sets = [set(comb) for k in range(1, 5) for comb in combinations(pairs, k)]
        wt = dict(zip(pairs, [2, 1, 6, 2]))
        for row in product(sets, repeat=3):
            needs = dict(enumerate(row))
            d = minimum(needs, wt)
            self.assertTrue(d.exact)
            a, b, c, _ = solve_explicit(needs, wt)
            self.assertEqual((d.selected, d.possible, d.required), (a, b, c))
            sites, _ = smallest(needs, d.selected)
            self.assertEqual(len(sites), by_vertices(needs))
            self.assertTrue(
                all(any(x in sites and y in sites for x, y in g) for g in row)
            )

    def test_weight_and_lex(self):
        e, f, g, h = ((1, 2), (2, 3), (3, 4), (5, 6))
        obligations = {1: {e, f}, 2: {h, g}}
        self.assertEqual(minimum(obligations, {e: 2, f: 7}).selected, (f, g))
        self.assertEqual(minimum(dict(reversed(obligations.items()))).selected, (e, g))
        r = minimum({1: {e, f}, 2: {h}, 3: {h, g}})
        self.assertEqual(r.required, {h})
        self.assertEqual(r.possible, {e, f, h})
        self.assertEqual(minimum({}).selected, ())
        with self.assertRaises(ValueError):
            minimum({1: set()})
        with self.assertRaises(ValueError):
            minimum(obligations, limit=0)

    def test_covered_without_minimum_certificate(self):
        groups = {0: {(0, 2)}, 1: {(0, 3)}, 2: {(1, 4), (2, 3)}}
        d = minimum(groups, limit=1)
        self.assertFalse(d.exact)
        self.assertIsNone(d.possible)
        self.assertIsNone(d.required)
        self.assertTrue(all(set(d.selected) & g for g in groups.values()))

    def test_every_solution_can_cover_an_event_without_one_required_pair(self):
        e, f, g = ((1, 2), (3, 4), (5, 6))
        train = {("R01-A801C", 1): {e, f}}
        self.assertFalse(minimum(train).required)
        test = {
            ("R01-A802C", 1): {e, f},
            ("R01-A802T", 1): {e, g},
            ("R01-A802G", -1): {g},
        }
        result = list(held(802, train | test, {e: 1, f: 2, g: 3}))
        self.assertEqual(
            [(r["every"], r["retained"], r["possible"], r["shared"]) for r in result],
            [(1, 1, 1, 1), (0, 0, 1, 1), (0, 0, 0, 0)],
        )
        self.assertTrue(all(r["train"] == 1 for r in result))
