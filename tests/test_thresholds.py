"""Independent tiny-table matching, completions, count errors and exact tails."""

from itertools import combinations_with_replacement, product, permutations
from fractions import Fraction as F
from functools import cache
from math import lcm, comb
import unittest
from footprint_atlas import thresholds as th

PATTERNS = ("00", "01", "10", "11", "0?", "1?", "?0", "?1", "??")


def counts(r, size=4):
    return tuple(r.count(k) for k in range(size))


def hist(n, size=4):
    return [counts(r, size) for r in combinations_with_replacement(range(size), n)]


@cache
def complete(t):
    choices = []
    for n, w in zip(t, PATTERNS, strict=True):
        options = [
            j
            for j, s in enumerate(PATTERNS[:4])
            if all(a in ("?", b) for a, b in zip(w, s, strict=True))
        ]
        choices.extend([options] * n)
    return {counts(v) for v in product(*choices)}


def agreement_rule(a, b):
    n, m = sum(a), sum(b)
    delta = [F(y, m) - F(x, n) for x, y in zip(a, b, strict=True)]
    r = delta[0] + delta[3]
    u = abs(delta[1] + delta[3]) + abs(delta[2] + delta[3])
    return (max(F(0), r - u) + min(F(0), r + u)) / 2


def matching_oracle(a, b):
    """All bijections after duplicating the two tables to equal depth."""
    n = lcm(sum(a), sum(b))

    def expanded(h):
        return tuple(k for k, v in enumerate(h) for _ in range(n * v // sum(h)))

    first = expanded(a)
    # Reversing a direction relabels 0 as 1 on the corresponding bit.
    return F(
        min(
            sum(bool((x ^ mask) & ~(y ^ mask)) for x, y in zip(first, z, strict=True))
            for z in set(permutations(expanded(b)))
            for mask in range(4)
        ),
        n,
    )


def badrow_oracle(a, b):
    def distance(r, t):
        return F(sum(abs(x - y) for x, y in zip(r, t, strict=True)), 2 * sum(r))

    return min(
        max(distance(x, a), distance(y, b))
        for x in hist(sum(a))
        for y in hist(sum(b))
        if not agreement_rule(x, y)
    )


def tail(a, n, b, m):
    """Condition on positive count, choose the n records of sample one."""
    return F(
        sum(comb(a + b, r) * comb(n + m - a - b, n - r) for r in range(a + 1)),
        comb(n + m, n),
    )


class TestThresholds(unittest.TestCase):
    def test_example(self):
        x = (25, 25, 25, 25)
        y = (40, 10, 10, 40)
        result = th.bounds(x, y)
        self.assertEqual(
            (result.lower, result.upper, result.forced, result.status),
            (F(3, 20), F(3, 20), F(3, 20), "together"),
        )
        self.assertEqual(th.bounds(y, x).status, "split")
        self.assertEqual(th.bounds(x, (0, 0, 0, 50)).status, "compatible")
        self.assertEqual(th.bounds((0, 0, 0, 0, 0, 0, 0, 0, 4), x).status, "unresolved")
        self.assertEqual(th.break_rate(x, y), F(8, 100))

    def test_match(self):
        for n, m in ((1, 1), (2, 3), (3, 3), (4, 4)):
            for x, y in product(hist(n), hist(m)):
                z = th.bounds(x, y)
                self.assertEqual(z.lower, z.upper)
                self.assertEqual(z.forced, agreement_rule(x, y))
                self.assertEqual(abs(z.forced), matching_oracle(x, y))
                v = th.matching(x, y)
                self.assertEqual(
                    [sum(t) for t in v.counts], [j * v.scale // n for j in x]
                )
                self.assertEqual(
                    list(map(sum, zip(*v.counts, strict=True))),
                    [j * v.scale // m for j in y],
                )
                mask = 2 * v.reverse_left + v.reverse_right
                opposites = sum(
                    v.counts[i][j]
                    for i, j in product(range(4), repeat=2)
                    if (i ^ mask) & ~(j ^ mask)
                )
                self.assertEqual(F(opposites, v.scale), abs(z.forced))
                self.assertEqual(v.exceptions, opposites)
                # Among complete rows, both the row cost and the summed
                # Hamming cost achieve their lower bounds in this match.
                mean = F(
                    sum(
                        v.counts[i][j] * (i ^ j).bit_count()
                        for i, j in product(range(4), repeat=2)
                    ),
                    v.scale,
                )
                margins = sum(
                    abs(F(x[i] + x[3], n) - F(y[i] + y[3], m)) for i in (1, 2)
                )
                self.assertEqual(mean, margins + 2 * abs(z.forced))

    def test_every_filling(self):
        for n, m in ((1, 1), (1, 2), (2, 2), (2, 3)):
            for x, y in product(hist(n, 9), hist(m, 9)):
                observed = {
                    agreement_rule(a, b) for a, b in product(complete(x), complete(y))
                }
                z = th.bounds(x, y)
                self.assertEqual((z.lower, z.upper), (min(observed), max(observed)))
                self.assertIn(z.forced, observed)
                self.assertEqual(abs(z.forced), min(map(abs, observed)))
                self.assertEqual(z.lower, -th.bounds(y, x).upper)
                self.assertEqual(th.break_rate(x, y) == 0, z.forced == 0)

    def test_row_budget(self):
        for n, m in ((2, 3), (3, 4), (4, 4)):
            for x, y in product(hist(n), hist(m)):
                if th.bounds(x, y).forced:
                    self.assertEqual(th.break_rate(x, y), badrow_oracle(x, y))
        x = (0, 3, 4, 0, 1, 0, 0, 0, 0)
        y = (4, 0, 0, 4, 0, 0, 1, 0, 0)
        self.assertEqual(
            th.break_rate(x, y),
            min(badrow_oracle(a, b) for a, b in product(complete(x), complete(y))),
        )

    def test_all_tail_directions_and_adverse_gaps(self):
        for x, y in product(hist(1, 9) + hist(2, 9), hist(2, 9)):
            result = th.tails(x, y)
            for direction, value in zip((True, False), result, strict=True):
                worst = max(
                    tail(a[t], sum(a), b[t], sum(b))
                    if (t in (0, 3)) == direction
                    else tail(b[t], sum(b), a[t], sum(a))
                    for a, b, t in product(complete(x), complete(y), range(4))
                )
                self.assertEqual(value, worst)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            th.matching((1, 0, 0, 0), (0, 0, 0, 0, 1, 0, 0, 0, 0))
        for function in (th.bounds, th.break_rate, th.tails):
            for v in (
                (1, 1),
                (0, 0, 0, 0),
                (True, 0, 0, 1),
                (1.2, 0, 0, 0),
                (1, 0, 0, -1),
                [0] * 9,
            ):
                with self.assertRaises(ValueError):
                    function(v, (1, 0, 0, 0))
