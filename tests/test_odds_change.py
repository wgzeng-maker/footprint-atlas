"""Check both extremal tails against all completions, including degenerate supports."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import unittest
from footprint_atlas import odds_change as odds
from replication.conditional import condition

CHOICES = ((0,), (1,), (2,), (3,), (0, 1), (2, 3), (0, 2), (1, 3), (0, 1, 2, 3))


def possible(z):
    return {
        tuple(h.count(i) for i in range(4))
        for h in product(
            *(c for c, n in zip(CHOICES, z, strict=True) for _ in range(n))
        )
    }


def table(values):
    return tuple(values.count(i) for i in range(9))


def exact(x, y):
    q = condition(x, y)
    return q.tail(-1), q.tail(1)


class TestBounds(unittest.TestCase):
    def test_general(self):
        for k in range(1, 8):
            for x in combinations_with_replacement(range(4), k):
                h = table(x)[:4]
                r = h[::-1]
                y = (r[2] + 1, r[3], r[0], r[1])
                self.assertEqual(odds.tails(h, y), exact(h, y))

    def test_exhaustive(self):
        # Compare all 2-row before and 3-row after partial histograms.
        # Include larger tables with nontrivial tails and unbalanced xx.
        small = {
            table(z): possible(table(z))
            for k in (2, 3)
            for z in combinations_with_replacement(range(9), k)
        }
        import random

        rng = random.Random(784)

        def extra():
            x = [rng.randrange(18) for j in range(4)]
            return tuple(
                x[j] + n if j < 4 else n
                for j, n in enumerate(table(rng.choices(range(4, 9), k=4)))
            )

        for _ in range(120):
            h = extra()
            small[h] = possible(h)
        a = [z for z in small if sum(z) == 2]
        b = [z for z in small if sum(z) == 3]
        large = [z for z in small if sum(z) > 3]
        self.assertEqual((len(a), len(b)), (45, 165))
        cache = {}
        for x, y in [*product(a, b), *zip(large, large[::-1], strict=True)]:
            lo, hi = odds.extremes(x)
            self.assertIn(lo, small[x])
            self.assertIn(hi, small[x])
            vals = []
            for z in product(small[x], small[y]):
                if z not in cache:
                    cache[z] = exact(*z)
                vals.append(cache[z])
            u, v = map(max, zip(*vals, strict=True))
            self.assertEqual(odds.worst(x, y), odds.Result(u, v))

    def test_known_information(self):
        x = (10, 0, 0, 10, 0, 0, 0, 0, 0)
        y = (0, 10, 10, 0, 0, 0, 0, 0, 0)
        a = odds.worst(x, y)
        self.assertEqual(a, odds.observed(x, y))
        self.assertEqual(a.sign, -1)
        self.assertTrue(a.passes(10))
        self.assertFalse(odds.conjunction([a, odds.worst(y, x)]).passes(1))
        self.assertEqual(odds.conjunction([a, a]), a)
        unknown = (*x[:8], 20)
        self.assertFalse(odds.worst(unknown, (*y[:8], 20)).passes(1))
        self.assertEqual(odds.worst((0,) * 9, x), odds.Result(F(1), F(1)))

    def test_input(self):
        for k in (0, -2, True, 0.8):
            with self.assertRaises(ValueError):
                odds.Result(F(0), F(1)).passes(k)
        for h in [(-1,) * 9, (0,) * 4, (1.0,) * 9, (True,) * 9]:
            with self.assertRaises(ValueError):
                odds.worst(h, (0,) * 9)
        with self.assertRaises(ValueError):
            odds.conjunction([])


def corruptions(h, budget):
    # Treat any one whole row as unreliable and replace it by two unknowns.
    if budget == 0:
        return possible(h)
    out = possible(h)
    for i, n in enumerate(h[:-1]):
        if n:
            z = list(h)
            z[i] -= 1
            z[-1] += 1
            out.update(corruptions(tuple(z), budget - 1))
    return out


class Errors(unittest.TestCase):
    def test_all_one_error(self):
        corpus = [table(z) for z in combinations_with_replacement(range(9), 2)]
        variants = {x: corruptions(x, 1) for x in corpus}
        pairs = {}
        for x, y in product(corpus, repeat=2):
            tails = []
            for p in product(variants[x], variants[y]):
                if p not in pairs:
                    pairs[p] = exact(*p)
                tails.append(pairs[p])
            self.assertEqual(
                odds.worst(x, y, (1, 1)),
                odds.Result(*map(max, zip(*tails, strict=True))),
            )

    def test_larger(self):
        import random

        g = random.Random(8102)
        for j in range(110):

            def sample():
                u = table(g.choices(range(4, 9), k=3))
                return tuple(
                    n + (g.randrange(1, 11) if i < 4 else 0) for i, n in enumerate(u)
                )

            x, y = sample(), sample()
            n = j % 3
            alternatives = corruptions(x, n)
            v = g.randrange(2)
            lo, hi = odds.extremes(x, n)
            self.assertIn(lo, alternatives)
            self.assertIn(hi, alternatives)
            # Check separately with different budgets on the other group.
            for sign in (-1, 1):
                z = odds.extremes(y, v)[int(sign < 0)]
                self.assertEqual(
                    max(exact(a, z)[int(sign > 0)] for a in alternatives),
                    exact(hi if sign > 0 else lo, z)[int(sign > 0)],
                )
            self.assertEqual(
                odds.worst(x, y, (n, v)).decrease, odds.worst(y, x, (v, n)).increase
            )

    def test_first_failure(self):
        x = (17, 0, 1, 26, 0, 0, 0, 0, 1)
        y = (2, 23, 19, 1, 1, 0, 0, 0, 1)
        w = odds.tipping(x, y, -1, 3)
        rates = sorted({F(k, n) for n in (sum(x), sum(y)) for k in range(1, n + 1)})
        self.assertGreater(w.rate, 0)
        self.assertEqual(
            w.rate, next(q for q in rates if odds.witness(x, y, -1, q).p > F(1, 120))
        )
        self.assertEqual(w.p, exact(w.before, w.after)[0])
        self.assertEqual(odds.tipping(y, x, -1, 3).rate, 0)
        for k in (-1, sum(x) + 1, 2.5, True):
            with self.assertRaises(ValueError):
                odds.extremes(x, k)
