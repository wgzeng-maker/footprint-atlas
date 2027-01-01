"""Check exact sensitivity results against global fillings of small, overlapping networks."""

from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from statistics import mean
import unittest
from .originals import Link, Window, options
from .sensitivity import optimize, intervals, first, breakpoints


def brute(cells, edges, active):
    missing = [
        (i, j) for i, row in enumerate(cells) for j, v in enumerate(row) if not v
    ]
    stats = []
    groups = Counter()
    for h, c in enumerate(cells):
        # Project away pairs that do not belong to this molecule's cohort.
        groups[tuple(sorted({z & active[h] for z in options(c, edges)}))] += 1
    for j, (s, t) in enumerate(edges):
        retained = [c for i, c in enumerate(cells) if active[i] & (1 << j)]
        known = [row for row in retained if row[s] and row[t]]
        stats.append(
            Link(
                s,
                t,
                len(retained),
                len(known),
                sum(row[s] == row[t] for row in known),
                F([2, 1, 3][j], 4),
                F([1, 3, 3][j], 4),
            )
        )
    for e in stats:
        if e.seen == 0:
            raise ValueError("An edge needs a readable example")
    w = Window("toy", stats, groups)
    possibilities = []
    for vals in product((1, 2), repeat=len(missing)):
        z = [list(c) for c in cells]
        for (i, j), q in zip(missing, vals, strict=True):
            z[i][j] = q
        errors = []
        worst = F(0)
        v = []
        for j, e in enumerate(stats):
            a = sum(
                row[e.i] == row[e.j] for i, row in enumerate(z) if active[i] & (1 << j)
            )
            target = F(a, e.n)
            v.append(a - e.agrees)
            if e.missing:
                worst = max(worst, abs(e.y - F(a - e.agrees, e.missing)))
            errors.append((e.paired - target) ** 2 - (e.independent - target) ** 2)
        possibilities.append((worst, mean(errors), tuple(v)))
    return w, possibilities


class Fillings(unittest.TestCase):
    def test_every_row_pair(self):
        # Shared unknown endpoints in paths and triangles, including
        # unequal retained sets, repeated masks and zero-weight coordinates.
        for es in ([(0, 1), (1, 2)], [(0, 1), (1, 2), (0, 2)]):
            full = (1 << len(es)) - 1
            for two in combinations_with_replacement(product(range(3), repeat=3), 2):
                cells = [(1, 2, 2), (2, 1, 2), (2, 2, 1), *two]
                w, values = brute(
                    cells, es, [full, full, full, full, full if len(es) == 2 else 5]
                )
                self.assertEqual(
                    w.extremes(),
                    (min(x for _, x, _ in values), max(x for _, x, _ in values)),
                )
                for t in (F(0), F(1, 3), F(1, 2), F(2, 3), F(1)):
                    scores = [(x, v) for d, x, v in values if d <= t]
                    for sign in (-1, 1):
                        solution = optimize(w, t, sign)
                        if not scores:
                            self.assertIsNone(solution)
                        else:
                            self.assertIn(solution[:2], scores)
                            self.assertEqual(
                                solution[0] * sign, max(sign * x for x, _ in scores)
                            )

    def test_conflict(self):
        # Shared middle blank. The molecule cannot agree with both distinct flanks.
        w, _ = brute([(1, 1, 1), (1, 0, 2)], [(0, 1), (1, 2)], [3, 3])
        self.assertEqual(intervals(w, F(0)), [(1, 1), (1, 1)])
        self.assertIsNone(optimize(w, F(0), 1))
        self.assertEqual(breakpoints([w]), [0, 1])
        self.assertEqual(first([0, 1], lambda q: optimize(w, q, 1) is not None), 1)
        self.assertIsNone(first([0, 1], lambda q: False))

    def test_no_independent_filling(self):
        w, _ = brute([(1, 1, 1), (1, 0, 1)], [(0, 1), (1, 2)], [3, 3])
        low, high = w.extremes()
        a, b = w.independent_extremes()
        self.assertTrue(a < low < high < b)


if __name__ == "__main__":
    unittest.main()
