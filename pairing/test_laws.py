"""Compare the conditional experiment with all assignments to labeled fragments."""

from collections import Counter
from fractions import Fraction
from itertools import product, combinations
from math import exp, prod
import random
import unittest

import numpy as np
from . import laws as x, ordering


def brute(a, b, p, q, mode):
    def unroll(v):
        return [i for i, n in enumerate(v) for _ in range(n)]

    pool = unroll(a) + unroll(b)
    # Determine the statistic by counting sets directly.
    width = len(a).bit_length() - 1

    def kept(g):
        if mode == "total":
            return ()
        indices = [{j for j in range(width) if (v >> j) & 1} for v in g]
        s = tuple(sum(j in c for c in indices) for j in range(width))
        if mode == "burden":
            return s, Counter(len(c) for c in indices)
        if mode == "pair":
            return s, tuple(
                sum({i, j} <= c for c in indices)
                for i, j in combinations(range(width), 2)
            )
        return s

    target = kept(unroll(b))

    def ratio(subset):
        return prod((q[j] if i in subset else p[j]) for i, j in enumerate(pool))

    observed = ratio(set(range(sum(a), len(pool))))
    out = Counter()
    for subset in combinations(range(len(pool)), sum(b)):
        if kept([pool[k] for k in subset]) == target:
            out[ratio(subset)] += 1
    return out, observed


def power(candidates):
    """Exact best power by fractional knapsack for small rational experiments."""
    left = Fraction(1, 20)
    answer = Fraction(0)
    pop = prod(t.total() for t in candidates)
    normalization = prod(sum(r * n for r, n in t.items()) for t in candidates)
    masses = Counter()
    for keys in product(*(t.items() for t in candidates)):
        masses[prod(k for k, w in keys)] += prod(w for k, w in keys)
    for r, n in sorted(masses.items(), reverse=True):
        spent = min(left, Fraction(n, pop))
        answer += spent * Fraction(r * pop, normalization)
        left -= spent
    return answer


class ConditionalTests(unittest.TestCase):
    def test_physical_assignments(self):
        rng = random.Random(854)
        for k in range(128):
            size = 2 ** rng.randrange(2, 5)

            def hist():
                events = rng.choices(range(size), k=rng.randrange(1, 5))
                return tuple(events.count(i) for i in range(size))

            a, b = hist(), hist()
            q = rng.choices([1, 2, 3, 5, 7], k=size)
            p = [1] * size
            for mode in x.CONSTRAINTS:
                raw, r0 = brute(a, b, p, q, mode)
                got = Counter()
                for w, r in x.allocations(a, b, p, q, mode):
                    got[r] += w
                self.assertEqual(got, raw)
                law = x.distribution(a, b, p, q, mode)
                self.assertAlmostEqual(
                    exp(law.observed),
                    raw.total() * r0 / sum(r * n for r, n in raw.items()),
                )
                exact = power([raw])
                for v in law.budget.upper():
                    self.assertGreaterEqual(Fraction(v, x.PREC), exact)
                if k < 12:
                    s = ordering.summarize([law], resolution=512)
                    self.assertLessEqual(s["numeric_low"], float(exact) + 1e-9)
                    self.assertGreaterEqual(s["numeric_high"], float(exact) - 1e-9)

    def test_product_limits_and_direction(self):
        cases = []
        items = []
        truth = 1
        for j in range(4):
            a, b = (1, 0, 0, 2), (0, 1, 1, 1)
            p, q = (3, 5, 1, 3), (1, 5, 3, 2 + j)
            c, obs = brute(a, b, p, q, "site")
            cases.append(c)
            items.append(x.distribution(a, b, p, q, "site"))
            truth *= obs
        exact = power(cases)
        tail = Fraction(
            sum(
                prod(n for v, n in vset)
                for vset in product(*(c.items() for c in cases))
                if prod(v for v, n in vset) >= truth
            ),
            prod(c.total() for c in cases),
        )
        bound = ordering.summarize(items, resolution=20000)
        scores = [
            (prod(k for k, n in p), prod(k * n for k, n in p))
            for p in product(*(c.items() for c in cases))
        ]
        reverse = sum(y for r, y in scores if r <= truth) / sum(y for r, y in scores)
        self.assertLessEqual(bound["reverse_low"], reverse + 1e-9)
        self.assertGreaterEqual(bound["reverse_high"], reverse - 1e-9)
        self.assertGreaterEqual(Fraction(bound["certified"], x.PREC), exact)
        self.assertLessEqual(bound["tail_low"], float(tail) + 1e-9)
        self.assertGreaterEqual(bound["tail_high"], float(tail) - 1e-9)
        self.assertLessEqual(bound["numeric_low"], float(exact) + 1e-9)
        self.assertGreaterEqual(bound["numeric_high"], float(exact) - 1e-9)

    def test_decimal_precision(self):
        self.assertEqual(
            x.exact_weights(["1e-35", ".00000000000000000000000000000000002"]), (1, 2)
        )
        a = (1, 0, 0, 1)
        b = (0, 1, 1, 0)
        t = x.distribution(a, b, [1] * 4, ["1", "1", "1", "1.0000000000000001"], "site")
        self.assertTrue(t.changes)
        self.assertGreaterEqual(min(t.budget.upper()) * 20, x.PREC)
        with self.assertRaises(ValueError):
            x.exact_weights([1, 0])

    def test_both_conditions_can_remove_signal(self):
        a, b = (1, 0, 0, 1), (0, 1, 1, 0)
        p, q = [1] * 4, [1, 3, 3, 1]
        w = x.distribution(a, b, p, q, "site")
        self.assertEqual(w.count, 2)
        self.assertAlmostEqual(exp(w.observed), 1.8)
        for mode in ("burden", "pair"):
            z = x.distribution(a, b, p, q, mode)
            self.assertFalse(z.changes)
            self.assertEqual(z.count, 1)
        equal = x.distribution(
            (3, 2, 1, 4), (4, 2, 3, 1), [1] * 4, [1, 5, 3, 15], "site"
        )
        self.assertGreater(equal.count, 1)
        self.assertFalse(equal.changes)
        # Changing the shared pattern preference, reweighting sites or
        # interchanging the two versions cannot change this experiment.
        s = x.distribution(b, a, [2, 18, 30, 30], [2, 3, 5, 7.5], "site")
        self.assertAlmostEqual(w.observed, s.observed)
        self.assertAlmostEqual(w.information, s.information)
        np.testing.assert_allclose(sorted(w.alt), sorted(s.alt))

    def test_counterfactual_repetitions(self):
        a, b = (1, 0, 0, 1), (0, 1, 1, 0)
        t = x.distribution(a, b, [1] * 4, [1, 3, 3, 1], "site")
        bound = ordering.summarize([t] * 3, resolution=10000)
        self.assertAlmostEqual(bound["numeric_low"], 0.05 * 1.8**3, places=10)
        self.assertLessEqual(bound["tail_low"], 0.125 + 1e-9)
        self.assertGreaterEqual(bound["tail_high"], 0.125 - 1e-9)
