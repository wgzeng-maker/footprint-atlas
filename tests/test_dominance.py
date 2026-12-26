"""Finite verification by enumerating monotone functions, matchings and missing entries."""

from collections import Counter
from fractions import Fraction
from itertools import product, permutations
from math import comb
from random import Random
import unittest

from footprint_atlas import dominance as d
from footprint_atlas import calibration


def upsets(width):
    """Independent recursion on truth tables, splitting at the leading bit."""
    if not width:
        return {frozenset(), frozenset({0})}
    prior = upsets(width - 1)
    offset = 1 << (width - 1)
    return {
        left.union(x + offset for x in right)
        for right in prior
        for left in prior
        if left <= right
    }


def evaluate(x, rules):
    return [sum(x.weights.get(k, 0) for k in rule) for rule in rules]


def completions(rows):
    groups = []
    for row, n in rows.items():
        opts = list(
            map(
                lambda x: int("".join(x), 2),
                product(*["01" if k == "?" else k for k in row]),
            )
        )
        groups.extend([opts] * n)
    return [Counter(r) for r in product(*groups)]


class Monotone(unittest.TestCase):
    def test_smallest_maximizer_and_all_ties(self):
        rng = Random(945)
        for width, size in enumerate((2, 3, 6, 20, 168, 7581)):
            choices = tuple(upsets(width))
            self.assertEqual(len(choices), size)
            n = 1 << width
            for _ in range(4 if width == 5 else 50):

                def table():
                    return Counter(
                        rng.randrange(n) for _ in range(rng.randrange(1, n + 5))
                    )

                x = d.contrast(table(), table())
                y = d.contrast(table(), table())
                scores = evaluate(x, choices)
                check = evaluate(y, choices)
                top = max(scores)
                ties = [i for i, score in enumerate(scores) if score == top]
                rule, value = x.best()
                self.assertEqual(value, Fraction(top, x.denominator))
                forced = set.intersection(*(set(choices[i]) for i in ties))
                self.assertEqual(forced, {k for k in range(n) if rule(k)})
                a, b = x.extremes(y)
                self.assertLessEqual(a, y.effect(rule))
                self.assertLessEqual(y.effect(rule), b)
                self.assertEqual(
                    (a, b),
                    tuple(
                        Fraction(f(check[i] for i in ties), y.denominator)
                        for f in (min, max)
                    ),
                )

    def test_corresponds_to_optimal_matching(self):
        for a in product(range(4), repeat=3):
            for b in product(range(4), repeat=3):
                forced = min(
                    sum(y & x != y for x, y in zip(a, s, strict=True))
                    for s in permutations(b)
                )
                _, gain = d.contrast(Counter(a), Counter(b)).best()
                self.assertEqual(gain, Fraction(forced, 3))

    def test_missing_ranges(self):
        a = {"0?1": 2, "11?": 1}
        b = {"?10": 1, "1??": 1, "000": 1}
        before = d.counts(a)
        after = d.counts(b)
        samples = [d.contrast(x, y) for x, y in product(completions(a), completions(b))]
        low, high = d.bounds(before, after)
        reverse = d.bounds(before, after, -1)
        self.assertEqual(reverse, (high.reverse(), low.reverse()))
        self.assertEqual(before[2], {})
        self.assertEqual(after[2], {0: 1})
        for _, r in d.simple(3):
            effects = [x.effect(r) for x in samples]
            self.assertEqual(
                (min(effects), max(effects)), (low.effect(r), high.effect(r))
            )
        scores = [v.best()[1] for v in samples]
        self.assertEqual((min(scores), max(scores)), (low.best()[1], high.best()[1]))

    def test_all_three_site_functions(self):
        words = range(8)
        states = {
            frozenset(k for k in words if f(k)) for t, f in d.simple(3) if t != "count"
        }
        self.assertEqual(states | {frozenset(), frozenset(words)}, upsets(3))
        self.assertEqual(len(states), 18)

    def test_exhaustive_four_bits(self):
        # An up-set with two minimal words that requires all four positions.
        x = d.contrast({5: 4, 10: 4}, {3: 4, 12: 4})
        r, v = x.best()
        self.assertEqual(v, 1)
        self.assertEqual(r.describe([10, 20, 30, 40]), "(10 & 20) or (30 & 40)")
        self.assertLess(max(x.effect(t) for k, t in d.simple(4)), v)
        self.assertEqual(max(x.effect(t) for k, t in d.simple(4) if k == "site"), 0)

    def test_numeric_ties(self):
        x = d.contrast({1: 1}, {2: 1})
        z = d.contrast({8: 1}, {4: 1})
        self.assertEqual(x.best()[0].describe("ABCD"), "C")
        self.assertEqual(x.extremes(z), (-1, 1))
        f = 10**34
        wide = 1 << 2000
        y = d.contrast({wide: f, 0: 1}, {wide: f + 1})
        self.assertEqual(y.best()[1], Fraction(1, f + 1))
        self.assertEqual(y.extremes(y.reverse()), (-Fraction(1, f + 1),) * 2)
        self.assertEqual(d.Label((0, 1, 2)).describe("XY"), "always")
        self.assertEqual(d.Label().describe("XYZ"), "never")
        self.assertEqual(d.Label((3, 1, 3, 5)).clauses, (1,))

    def test_fisher(self):
        for n, m in product(range(1, 9), repeat=2):
            for a, b in product(range(n + 1), range(m + 1)):
                cases = sum(comb(n, i) * comb(m, a + b - i) for i in range(a + 1))
                p = Fraction(cases, comb(n + m, a + b))
                self.assertEqual(p, d.upper_tail(a, n, b, m))
                self.assertEqual(p, d.upper_tail(m - b, m, n - a, n))

    def test_inputs(self):
        for r in [
            dict(),
            {"?": 0},
            {"1": -1},
            {"x": 2},
            {"": 1},
            {"01": True},
            {"1": 2, "01": 1},
        ]:
            with self.assertRaises(ValueError):
                d.counts(r)
        for counts in [{}, {1: 0}, {1: False}, {-1: 1}]:
            with self.assertRaises(ValueError):
                d.contrast(counts, {1: 1})
        with self.assertRaises(ValueError):
            d.Label((3,), threshold=1)
        with self.assertRaises(ValueError):
            d.Label((3,)).describe("a")
        with self.assertRaises(ValueError):
            d.upper_tail(2, 1, 0, 1)


def nearest(events, u, v, a, b):
    """Enumerate every pair of deterministic rules that can reach the required sum."""
    p, q = sum(u.values()), sum(v.values())
    z = Fraction(a + b) * p * q
    choices = {
        (sum(u.get(k, 0) for k in f) * q, sum(v.get(k, 0) for k in f) * p)
        for f in events
    }
    best = 0
    for x, y in choices:
        if x + y == z:
            best = max(x, best)
        if x + y >= z:
            continue
        for i, j in choices:
            if i + j > z:
                best = max(best, x + (i - x) * (z - x - y) / (i + j - x - y))
    return max(Fraction(), a - Fraction(best, p * q))


class Calibration(unittest.TestCase):
    def test_brute_hulls_and_separators(self):
        gen = Random(765)
        for monotone in (True, False):
            for width in (1, 2, 3):
                events = (
                    upsets(width)
                    if monotone
                    else [
                        set(j for j in range(1 << width) if i >> j & 1)
                        for i in range(1 << (1 << width))
                    ]
                )
                for _ in range(11):
                    u, v = (
                        {k: gen.randrange(1, 5) for k in range(1 << width)}
                        for _ in range(2)
                    )
                    solver = calibration.Frontier(u, v, monotone=monotone)
                    for a, b in [
                        (1, 0),
                        (Fraction(9, 10), Fraction(4, 5)),
                        (Fraction(3, 4), Fraction(1, 6)),
                        (Fraction(1, 5), Fraction(1, 5)),
                    ]:
                        result = solver.fit(a, b)
                        self.assertEqual(result.error, nearest(events, u, v, a, b))
                        w = result.weight
                        self.assertEqual(
                            result.support,
                            max(
                                w * Fraction(sum(u[x] for x in f), sum(u.values()))
                                - (1 - w)
                                * Fraction(sum(v[x] for x in f), sum(v.values()))
                                for f in events
                            ),
                        )
                        self.assertEqual(
                            result.error, max(0, w * a - (1 - w) * b - result.support)
                        )

    def test_all_completions(self):
        for x, y in [
            ({"1?": 3, "00": 2}, {"01": 2, "1?": 1}),
            ({"??": 1}, {"??": 1}),
            ({"1?": 1, "?1": 1, "00": 1}, {"10": 1, "01": 1}),
        ]:
            p, q = d.counts(x), d.counts(y)
            for order in (True, False):
                solver = calibration.optimistic(p, q, monotone=order)
                for a, b in [
                    (1, 0),
                    (Fraction(3, 4), Fraction(1, 2)),
                    (Fraction(3, 4), Fraction(1, 6)),
                ]:
                    best = min(
                        calibration.Frontier(u, v, monotone=order).fit(a, b).error
                        for u, v in product(completions(x), completions(y))
                    )
                    if order:
                        self.assertEqual(solver.fit(a, b).error, best)
                    else:
                        self.assertLessEqual(solver.fit(a, b).error, best)

    def test_small_difference_can_disguise_level_error(self):
        f = calibration.Frontier({0: 1, 1: 3}, {0: 3, 1: 1})
        self.assertEqual(f.fit(Fraction(3, 4), Fraction(1, 4)).error, 0)
        self.assertEqual(f.fit(1, Fraction(1, 2)).error, Fraction(1, 8))
        with self.assertRaises(ValueError):
            f.fit(0, 1)
        with self.assertRaises(ValueError):
            f.fit(2, 0)
