"""Brute-force the budget calculation independently of the analytical optimization."""

import itertools
import unittest

import numpy as np

from archived import decode, encode
from edit_check import labels, minimum, possible, profile
from test_reliability import all_words


def brute(a, b, positive):
    outcomes = []
    for values in itertools.product((False, True), repeat=len(a)):
        x = np.where(values, b, a)
        n = (x > 0).sum()
        if n:
            outcomes.append((sum(values), (x == positive).sum() / n))
    return outcomes


class Edits(unittest.TestCase):
    def test_costs(self):
        rng = np.random.default_rng(1729)
        for _ in range(350):
            a, b, c, d = rng.integers(0, 3, (4, 5))
            if max(a) == 0 or max(c) == 0:
                continue
            higher = brute(a, b, 2)
            lower = brute(c, d, 1)
            for u, v, target, values in [(a, b, 2, higher), (c, d, 1, lower)]:
                opt = profile(u, v, target)
                for n in range(len(a) + 1):
                    s, t = opt[min(n, len(opt) - 1)]
                    self.assertAlmostEqual(s / (s + t), min(q for k, q in values if k <= n))
            answer = minimum(a, b, c, d)
            costs = [n + m for n, x in higher for m, y in lower if x + y <= 1 + 1e-10]
            self.assertEqual(answer[0], min(costs, default=None))
            if answer[0] is not None:
                self.assertEqual(answer[0], answer[1] + answer[2])

    def test_one_cell_choices(self):
        p = np.array([3, 9, 69, 121, 123, 160, 195, 243, 311])
        x = all_words((0, 1), len(p))
        for i, j in [(1, 5), (0, 8), (2, 3)]:
            a = labels(x, p, i, j)
            for k in range(len(p)):
                if k in (i, j):
                    continue
                y = x.copy()
                y[:, k] = 1 - y[:, k]
                _, out = possible(x, p, i, j, k, a)
                np.testing.assert_array_equal(out, labels(y, p, i, j))

    def test_archive(self):
        m = np.random.default_rng(87).integers(0, 2, (128, 19), dtype=np.int8)
        np.testing.assert_array_equal(decode(encode(m), 19), m)
        with self.assertRaises(ValueError):
            encode(m[:10])
        with self.assertRaises(ValueError):
            decode(encode(m), 20)
