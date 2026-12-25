"""Compare intact-molecule permutation counts to explicitly listing subsets."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd
import unittest

from context import directional, subset


def direct(a, b):
    pool = [k for k, n in enumerate(zip(a, b, strict=True)) for _ in range(sum(n))]
    totals = Counter(map(sum, combinations(pool, sum(b))))
    return totals, sum(i * n for i, n in enumerate(b))


class Check(unittest.TestCase):
    def test_exact_subsets(self):
        for a in product(range(3), repeat=3):
            for b in product(range(3), repeat=3):
                if min(sum(a), sum(b)) == 0:
                    continue
                dp, j = subset(a, b)
                brute, k = direct(a, b)
                self.assertEqual(j, k)
                g = gcd(*brute.values())
                self.assertEqual(
                    [x * g for x in dp], [brute[i] for i in range(max(brute) + 1)]
                )
                self.assertEqual(sum(dp) * g, comb(sum(a) + sum(b), sum(b)))

    def test_gaps_in_the_support(self):
        arms = [((1, 0, 2), (3, 0, 0)), ((0, 1, 0, 1), (0, 0, 0, 2))]
        (x, a), (y, b) = map(lambda pair: direct(*pair), arms)
        weights = Counter()
        for i, j in product(x, y):
            weights[i + j] += x[i] * y[j]
        for sign in (1, -1):
            event, p, best = directional(arms, sign)
            n = sum(weights.values())
            expected = sum(k * v for k, v in weights.items())
            self.assertEqual(
                p,
                Fraction(
                    sum(v for k, v in weights.items() if sign * (k - a - b) >= 0), n
                ),
            )
            self.assertEqual(
                best, Fraction(weights[(max if sign == 1 else min)(weights)], n)
            )
            self.assertEqual(event.index, int(sign * ((a + b) * n - expected) > 0))
            self.assertEqual(
                event.expected,
                Fraction(
                    sum(v for k, v in weights.items() if sign * (k * n - expected) > 0),
                    n,
                ),
            )

    def test_constant(self):
        event, p, best = directional([((4, 0), (4, 0))], 1)
        self.assertEqual((event.index, p, best), (0, 1, 1))


if __name__ == "__main__":
    unittest.main()
