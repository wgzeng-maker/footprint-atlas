"""Full enumeration independent of the dynamic program and ratio solver."""

import itertools
import unittest
from collections import Counter

import numpy as np

from project import Rules, published
from test_reliability import all_words
from whole_read import Automaton, counts, metrics, share


def direct(row, labels):
    # Order actual runs explicitly. Use the authors' endpoint labels rather
    # than midpoint calculations, the automaton or the production regex.
    runs = []
    k = 0
    while k < len(row):
        if row[k] == 0:
            k += 1
            continue
        left = k
        while k < len(row) and row[k] == 1:
            k += 1
        runs.append((left, k, left > 0 and k < len(row) and labels[left] == 3))
    s = m = 0
    for (_, end, first), (start, _, second) in zip(runs, runs[1:]):
        if first and second:
            if start == end + 1:
                s += 1
            else:
                m += 1
    return s, m


class WholeRead(unittest.TestCase):
    def test_exhaustive(self):
        for p, threshold in [
            ([0, 45, 80, 124, 160, 223, 279, 382, 405], 70),
            ([0, 1, 2, 4, 46, 48, 121, 122], 35),
            ([1, 70, 139, 208, 277, 346, 415, 484], 70),
            ([0, 1, 2, 3, 4, 5, 6], 2),
            ([1, 2, 50], 20),
        ]:
            p = np.asarray(p)
            dp = Automaton(p, threshold)
            binary = all_words((0, 1), len(p))
            labels = published(binary, p, Rules(threshold, min(50, threshold)))
            target = [direct(row, y) for row, y in zip(binary, labels)]
            np.testing.assert_array_equal(counts(binary, p, threshold), target)
            # Enumerate all possible masks of every binary word.
            truth = {}
            for row, v in zip(binary, target):
                for word in itertools.product(*[(-1, int(b)) for b in row]):
                    truth.setdefault(word, set()).add(v)
            self.assertEqual(len(truth), 3 ** len(p))
            for word, outcomes in truth.items():
                self.assertEqual(set(dp.unpack(dp.counts(word))), outcomes, msg=word)

    def test_ratios(self):
        pairs = [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (1, 3)]
        rng = np.random.default_rng(2026)
        cases = [
            [((0, 0),)],
            [((0, 0), (1, 1))],
            [((0, 0), (0, 1))],
            [((0, 0), (1, 0))],
            [((0, 0), (1, 0)), ((0, 0), (2, 0), (1, 3))],
        ]
        for _ in range(500):
            cases.append(
                [
                    tuple(pairs[j] for j in np.flatnonzero(rng.integers(0, 2, len(pairs))))
                    or ((0, 0),)
                    for _ in range(4)
                ]
            )
        for items in cases:
            ref = [
                (sum(x), sum(y))
                for outcome in itertools.product(*items)
                for x, y in [zip(*outcome)]
            ]
            result = metrics(Counter(items))
            freq = [share(s, m) for s, m in ref if s + m]
            self.assertEqual(min(freq, default=None), result["low"])
            self.assertEqual(max(freq, default=None), result["high"])
            for key in ("low", "high"):
                self.assertIn((result[key + "_s"], result[key + "_m"]), ref)

    def test_consistency_can_matter(self):
        # The rightmost 0 permits but does not force the second event.
        p = np.arange(9) * 80
        dp = Automaton(p)
        x = [0, 1, 0, 1, 0, 1, -1, 1, 0]
        self.assertEqual(set(dp.unpack(dp.counts(x))), {(2, 0), (3, 0)})
        self.assertEqual(dp.unpack(dp.counts([1] * 9)), ((0, 0),))
