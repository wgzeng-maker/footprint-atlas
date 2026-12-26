"""Independent small-sample checks of the patch arithmetic, without NumPy."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product, combinations
from math import prod
from unittest import TestCase
from footprint_atlas import patch_bounds as p


def brute(n, m):
    hist = defaultdict(lambda: defaultdict(set))
    for rows in product(tuple(product((0, 1), repeat=m)), repeat=n):
        c = tuple(map(sum, zip(*rows)))
        s = tuple(map(sum, rows))
        for k in range(1, m + 1):
            hist[c][k].add(sum(x >= k for x in s))
    return hist


def experiment(columns, k):
    n = columns[0].n
    vals = []
    choices = [
        tuple(tuple(combinations(range(n), i)) for i in range(c.lo, c.hi + 1))
        for c in columns
    ]
    for totals in product(*choices):
        groups = list(product(*map(tuple, totals)))
        vals.extend(
            sum(sum(i in col for col in assignment) >= k for i in range(n))
            for assignment in groups
        )
    return vals


def literal(tab):
    cases = []
    for a, n, b, m in tab:
        cols = (1,) * (a + b) + (0,) * (n + m - a - b)
        cases.append([sum(x) for x in combinations(cols, m)])
    seen = sum(row[2] for row in tab)
    return Fraction(sum(sum(v) >= seen for v in product(*cases)), prod(map(len, cases)))


class PatchArithmetic(TestCase):
    def test_all_small_matrices(self):
        for n, m in product(range(1, 5), repeat=2):
            if n * m > 12:
                continue
            for c, table in brute(n, m).items():
                for k, support in table.items():
                    low, high = p.limits(c, n, k)
                    self.assertEqual(support, set(range(low, high + 1)))
                    for t in support:
                        matrix = p.witness(c, n, k, t)
                        mapped = Counter("".join(map(str, row)) for row in matrix)
                        self.assertEqual(p.compact_witness(c, n, k, t), mapped)
                        self.assertEqual(c, tuple(map(sum, zip(*matrix))))
                        self.assertEqual(
                            [sum(row) >= k for row in matrix],
                            [True] * t + [False] * (n - t),
                        )

    def test_unknowns_are_unlinked(self):
        n = 3
        options = [p.Tally(n, a, b) for a in range(n + 1) for b in range(a, n + 1)]
        for c in product(options, repeat=2):
            for k in (1, 2):
                vals = experiment(c, k)
                self.assertEqual(
                    p.Block(k, c).bounds(), p.Tally(n, min(vals), max(vals))
                )

    def test_three_disjoint_blocks(self):
        for n in (1, 2, 4):
            for fixed in product(range(n + 1), repeat=3):
                for k in (1, 2):
                    blocks = [
                        p.Block(
                            k, (p.Tally(n, c, c), p.Tally(n, n - c, min(n, n - c + 1)))
                        )
                        for c in fixed
                    ]
                    bound = p.intersection(blocks)
                    for high, target in ((False, bound.lo), (True, bound.hi)):
                        matrix = p.arrangement(blocks, high)
                        self.assertEqual(
                            tuple(map(sum, zip(*matrix))),
                            sum((b.totals(high) for b in blocks), ()),
                        )
                        self.assertEqual(
                            sum(
                                all(sum(x[j : j + 2]) >= k for j in (0, 2, 4))
                                for x in matrix
                            ),
                            target,
                        )
                    # Independent enumeration of feasible positive row sets.
                    sets = []
                    for block in blocks:
                        options = set()
                        c1, c2 = block.sites
                        for a in combinations(range(n), c1.lo):
                            for size in range(c2.lo, c2.hi + 1):
                                for b in combinations(range(n), size):
                                    options.add(
                                        frozenset(
                                            set(a) | set(b)
                                            if k == 1
                                            else set(a) & set(b)
                                        )
                                    )
                        sets.append(options)
                    outcomes = {len(a & b & c) for a, b, c in product(*sets)}
                    self.assertEqual(
                        (min(outcomes), max(outcomes)), (bound.lo, bound.hi)
                    )

    def test_independent_column_shuffle(self):
        for c in product(range(4), repeat=4):
            for k in range(1, 5):
                expr = sum(
                    prod(x if v else 3 - x for v, x in zip(bits, c))
                    for bits in product((0, 1), repeat=4)
                    if sum(bits) >= k
                )
                self.assertAlmostEqual(p.independent(c, 3, k), expr / 81)
        self.assertAlmostEqual(
            p.shuffled([p.Block(1, (p.Tally(5, 1, 2),))] * 2)[0], 0.04
        )
        self.assertGreater(p.independent([1, 1], 10**20, 1), 0)

    def test_exact_and_missing_tail_extremes(self):
        n, m = 2, 3
        cases = [(a, n, b, m) for a, b in product(range(n + 1), range(m + 1))]
        for x, y in product(cases, repeat=2):
            self.assertEqual(p.exact_tail([x, y]), literal([x, y]))
        for lo, hi in combinations(range(4), 2):
            a, b, c, d = (
                p.Tally(2, 0, 1),
                p.Tally(3, lo, hi),
                p.Tally(3, 1, 2),
                p.Tally(2, 0, 2),
            )
            tables = [
                [(i, 2, j, 3), (k, 3, z, 2)]
                for i, j, k, z in product(
                    *(range(q.lo, q.hi + 1) for q in (a, b, c, d))
                )
            ]
            for sign in (1, -1):
                tails = [
                    literal(t if sign > 0 else [(v, m, u, n) for u, n, v, m in t])
                    for t in tables
                ]
                self.assertEqual(
                    p.tails([(a, b), (c, d)], sign), (min(tails), max(tails))
                )
        self.assertEqual(p.tails([(a, b)], 0), (1, 1))

    def test_unequal_population_weights(self):
        a, b, c, d = (
            p.Tally(2, 0, 1),
            p.Tally(3, 2, 2),
            p.Tally(3, 3, 3),
            p.Tally(20, 0, 2),
        )
        x = p.effect([(a, b), (c, d)], 1)
        self.assertEqual(x, (Fraction(-5, 12), Fraction(-7, 60)))
        self.assertEqual(p.effect([(a, b), (c, d)], -1), (-x[1], -x[0]))
        self.assertEqual(p.effect([(a, b)], 0), (0, 0))

    def test_bad_counts(self):
        for f in (
            lambda: p.Tally(0, 0, 0),
            lambda: p.Tally(2, 2, 1),
            lambda: p.Tally(2, 0, 3),
            lambda: p.upper((), 1, 1),
            lambda: p.upper([1], 0, 1),
            lambda: p.upper([True], 1, 1),
            lambda: p.limits([4], 3, 1),
            lambda: p.limits([1], 1, 2),
            lambda: p.witness([0], 4, 1, 2),
            lambda: p.Block(0, ()),
            lambda: p.Block(2, (p.Tally(1, 0, 1), p.Tally(3, 1, 2))),
            lambda: p.intersection([]),
            lambda: p.exact_tail([]),
            lambda: p.exact_tail([(2, 1, 1, 1)]),
            lambda: p.effect([(p.Tally(1, 0, 0),) * 2], True),
        ):
            with self.assertRaises(ValueError):
                f()
