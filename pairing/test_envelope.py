"""Rational Neyman-Pearson solutions versus both integer envelopes."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
import random
import unittest
from . import envelope as e
from . import reverse
from .test_laws import brute, power


class EnvelopeTests(unittest.TestCase):
    def test_convolution(self):
        rng = random.Random(39)
        for n, m in ((1, 3), (53, 17), (87, 149), (1001, 320)):
            a = [rng.randrange(e.UNIT) for _ in range(n)]
            b = [rng.randrange(e.UNIT) for _ in range(m)]
            exact = [0] * (n + m - 1)
            for i, p in enumerate(a):
                for j, q in enumerate(b):
                    exact[i + j] += p * q
            floor = e.multiply(a, b, False)
            ceiling = e.multiply(a, b, True)
            self.assertEqual(floor, [x // e.UNIT for x in exact])
            self.assertEqual(ceiling, [e.up(x, e.UNIT) for x in exact])
        with self.assertRaises(ValueError):
            e.multiply([2**170], [2**60], True)

    def test_rational_products(self):
        rng = random.Random(71293)
        for _ in range(80):
            models = []
            tables = []
            threshold = 1
            for j in range(rng.randrange(1, 5)):
                q = Counter()
                for i in range(4):
                    q[rng.randrange(1, 23)] += rng.randrange(1, 11)
                observed = rng.choice(list(q))
                threshold *= observed
                tables.append(q)
                events = [(w, r) for r, w in q.items()]
                grid, meta = e.grid(events, observed, 15)
                self.assertEqual(meta["assignments"], sum(q.values()))
                models.append(grid)
            low, high = e.power(e.joint(models))
            exact = power(tables)
            self.assertLessEqual(Fraction(low, e.UNIT), exact)
            self.assertGreaterEqual(Fraction(high, e.UNIT), exact)
            self.check_tails(tables, threshold, models)

    def check_tails(self, tables, threshold, models):
        bounds = reverse.bounds(e.joint(models), sum(z.size > 1 for z in models))
        null = forecast = total0 = total1 = 0
        for outcomes in product(*(x.items() for x in tables)):
            score = prod(k for k, w in outcomes)
            weight = prod(w for k, w in outcomes)
            null += weight * (score >= threshold)
            forecast += weight * score * (score <= threshold)
            total0 += weight
            total1 += weight * score
        for field, tail in (
            ("null", Fraction(null, total0)),
            ("forecast", Fraction(forecast, total1)),
        ):
            self.assertLessEqual(Fraction(bounds[field + "_low"], e.UNIT), tail)
            self.assertGreaterEqual(Fraction(bounds[field + "_high"], e.UNIT), tail)

    def test_tail_ties_and_many_factors(self):
        unit = e.grid([(4, 99)], 99, 32)[0]
        self.check_tails([Counter({99: 4})], 99, [unit])
        # Large mass very close to the rounding boundary, and exact ties.
        raw = Counter({31: 2, 32: 3, 33: 1})
        grid = e.grid([(w, k) for k, w in raw.items()], 32, 32)[0]
        self.check_tails([raw] * 8, 32**8, [grid] * 8)
        self.check_tails(
            [raw] * 7,
            31 * 33 * 32**5,
            [
                e.grid([(w, k) for k, w in raw.items()], obs, 12)[0]
                for obs in [31, 33] + [32] * 5
            ],
        )

    def test_matching_halves(self):
        rng = random.Random(312)
        for rep in range(24):
            a, b = [Counter(rng.choices(range(16), k=4)) for _ in range(2)]
            a, b = [tuple(x[i] for i in range(16)) for x in (a, b)]
            left, right = [rng.choices([1, 2, 3, 4, 5], k=16) for _ in range(2)]
            for mode in ("total", "site", "pair", "burden"):
                truth, obs = brute(a, b, left, right, mode)
                got = Counter()
                events = list(e.conditional_events(a, b, left, right, mode))
                for w, r in events:
                    got[r] += w
                self.assertEqual(got, truth)
                grid, meta = e.grid(events, obs)
                lo, hi = e.power(grid)
                self.assertLessEqual(Fraction(lo, e.UNIT), power([truth]))
                self.assertGreaterEqual(Fraction(hi, e.UNIT), power([truth]))

    def test_exact_grid_points_and_inclusive_tail(self):
        a = Counter({100: 3, 101: 4, 102: 5})
        b = Counter({101: 5, 100: 4})
        grids = [
            e.grid([(w, r) for r, w in d.items()], obs)[0]
            for d, obs in [(a, 100), (b, 101)]
        ]
        joint = e.joint(grids)
        low, high = e.power(joint)
        self.assertLessEqual(Fraction(low, e.UNIT), power([a, b]))
        self.assertGreaterEqual(Fraction(high, e.UNIT), power([a, b]))
        from .proof import certificate

        check = certificate(joint, 2)
        truth = Fraction(
            sum(a[k] * b[j] for k, j in product(a, b) if k * j >= 100 * 101),
            prod(t.total() for t in (a, b)),
        )
        self.assertLessEqual(Fraction(check["tail_lower"], e.UNIT), truth)
        self.assertGreaterEqual(Fraction(check["tail_upper"], e.UNIT), truth)
        z = e.grid([(8, 7)], 7)[0]
        self.assertEqual(e.power(z), (e.UNIT // 20,) * 2)
