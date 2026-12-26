"""Sharp sample-size bounds, all small integer tables and independent exact tails."""

from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, prod
from random import Random
import unittest
from footprint_atlas import resolution as r


def counts(width, n):
    g = range(1 << width)
    for t in combinations_with_replacement(g, n):
        yield tuple(t.count(i) for i in g)


def sum_except(h, mask):
    return [x + h[i ^ mask] for i, x in enumerate(h) if not i & mask]


def ref(a, b):
    """Brute enumeration of pooled-cell splits, no parity argument."""
    pool = [x + y for x, y in zip(a, b, strict=True)]
    n = sum(b)
    out = {}
    for v in product(*(range(k + 1) for k in pool)):
        if sum(v) != n:
            continue
        if all(
            sum_except(v, 1 << bit) == sum_except(b, 1 << bit)
            for bit in range(len(a).bit_length() - 1)
        ):
            w = prod(comb(k, m) for k, m in zip(pool, v, strict=True))
            assert v[-1] - b[-1] not in out
            out[v[-1] - b[-1]] = w
    return out


class Resolution(unittest.TestCase):
    def test_smallest(self):
        # Exhaust all depth pairs in the first two orders and complementary
        # parities at the first variable depth of the third order.
        for width, m in ((1, 7), (2, 5), (3, 4)):
            for n in range(m + 1):
                for k in range(n, m + 1):
                    if min(n, k) < 2 ** (width - 1):
                        self.assertEqual(r.denominator(width, n, k), 1)
                        continue
                    lo = 1
                    for a in counts(width, n):
                        for b in counts(width, k):
                            z = r.law(a, b)
                            lo = min(lo, z.minimum)
                    self.assertEqual(Fraction(1, r.denominator(width, n, k)), lo)

    def test_fisher(self):
        for n, k in product(range(25), repeat=2):
            self.assertEqual(r.denominator(1, n, k), comb(n + k, k))

    def test_recurrence(self):
        for width, n, k in product(range(1, 8), (16, 47, 286, 1234), (3, 32, 101, 364)):
            m = 2 ** (width - 1)
            expected = sum(
                r.balanced(n, m, t) * r.balanced(k, m, t)
                for t in range(min(n, k) // m + 1)
            )
            self.assertEqual(r.denominator(width, n, k), expected)

    def test_extremes(self):
        for width in range(1, 8):
            for a, b in ((0, 0), (1, 6), (8, 9), (29, 16), (103, 164)):
                sample = r.witness(width, a, b)
                self.assertEqual(tuple(map(sum, sample)), (a, b))
                z = r.analyze([sample])
                self.assertEqual(
                    z.distribution.tail(-1), r.depth_floor(width, [(a, b)])
                )
                self.assertEqual(
                    z.distribution.endpoint(1), r.law(*reversed(sample)).endpoint(-1)
                )

    def test_counts(self):
        rng = Random(7522)
        for n in range(1, 4):
            for _ in range(40):
                a, b = ([0] * 2**n for _ in range(2))
                for _ in range(5):
                    a[rng.randrange(len(a))] += 1
                    b[rng.randrange(len(b))] += 1
                z = r.law(a, b)
                oracle = ref(a, b)
                self.assertEqual(z.start, min(oracle))
                self.assertEqual(len(z.weights), len(oracle))
                for i, w in enumerate(z.weights, z.start):
                    self.assertEqual(
                        Fraction(w, sum(z.weights)),
                        Fraction(oracle[i], sum(oracle.values())),
                    )
                self.assertLessEqual(r.depth_floor(n, [(5, 5)]), z.minimum)

    def test_multiple_strata(self):
        samples = [r.witness(3, 8, 9), r.witness(3, 12, 11)]
        t = r.analyze(samples)
        self.assertEqual(t.floor, t.distribution.minimum)
        self.assertEqual(t.distribution.tail(-1), t.floor)
        self.assertEqual(t.possible, 5)
        self.assertEqual(t.limitation(Fraction(1, 1000), 1), "margins below cutoff")
        self.assertEqual(t.limitation(Fraction(1, 1000), -1), "testable")
        self.assertEqual(
            r.analyze([((0, 1), (0, 1))]).limitation(Fraction(1, 20)),
            "depth below cutoff",
        )
        self.assertEqual(
            r.analyze([((0, 10), (0, 10))]).limitation(Fraction(1, 20)),
            "fixed by margins",
        )
        self.assertEqual(
            r.analyze([((0, 0), (0, 10))]).limitation(Fraction(1, 20)),
            "too few for any exchange",
        )

    def test_required(self):
        for d in range(1, 7):
            for p in (Fraction(1, 20), Fraction(1, 14840), Fraction(1, 10**15)):
                for reps in (1, 2, 6):
                    k = r.balanced_depth(d, p, reps)
                    self.assertGreater(r.depth_floor(d, [(k - 1, k - 1)] * reps), p)
                    self.assertLessEqual(r.depth_floor(d, [(k, k)] * reps), p)
        self.assertEqual(r.balanced_depth(3, Fraction(1, 14840)), 13)

    def test_invalid(self):
        for h in (
            [],
            [((2, 3), (1, 4, 3))],
            [((1,), (1,))],
            [((1, 2, 3), (3, 2, 1))],
            [((1, 2), (3, 4)), ((1, 1, 1, 1), (1, 1, 1, 1))],
            [((False, 3), (3, 4))],
            [((0, 1), (-1, 1))],
        ):
            with self.assertRaises(ValueError):
                r.analyze(h)
        for z in (0, -1, 1.1, True):
            with self.assertRaises(ValueError):
                r.denominator(z, 7, 7)


class Intervals(unittest.TestCase):
    def test_closed_forms(self):
        from math import exp, inf, log

        p = Fraction(1, 40)
        one = r.Law(0, (4, 1))
        self.assertEqual(r.interval(one)[0], -inf)
        self.assertAlmostEqual(r.interval(one)[1], log(4 * (1 - p) / p))
        opposite = r.orient(one, -1)
        self.assertAlmostEqual(r.interval(opposite)[0], -log(4 * (1 - p) / p))
        self.assertEqual(r.interval(opposite)[1], inf)
        z = r.Law(-1, (1, 1, 1))
        a, b = r.interval(z)
        self.assertAlmostEqual((1 + exp(b)) / (1 + exp(b) + exp(2 * b)), 0.025)
        self.assertAlmostEqual(a, -b)
        self.assertEqual(r.interval(r.Law(0, (1,))), (-inf, inf))

    def test_ties_and_gcd(self):
        z = r.Law(-1, (10**160, 2 * 10**160, 10**160))
        self.assertEqual(r.orient(z, 0), r.Law(0, (1,)))
        self.assertEqual(r.orient(z, 1), r.Law(-1, (1, 2, 1)))
        t = r.orient(z, -1)
        self.assertEqual(t.tail(1), z.tail(-1))
        self.assertAlmostEqual(r.interval(z)[0], r.interval(t)[0])
        with self.assertRaises(ValueError):
            r.orient(z, 2)
