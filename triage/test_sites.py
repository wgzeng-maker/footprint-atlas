"""Small exhaustive references with no Markov, label or simulation assumptions."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from unittest import TestCase

from .sites import peaks, pick, triples
from .anchors import tied, touch_amount, top_pair


def all_edges(n):
    choices = list(combinations(range(n), 2))
    for mask in range(1 << len(choices)):
        yield {p for j, p in enumerate(choices) if mask & (1 << j)}


def tally(threes, edges):
    return (
        len(threes),
        sum(any(i in t and j in t for i, j in edges) for t in threes),
        sum(any(i in t or j in t for i, j in edges) for t in threes),
    )


class ExactEnumeration(TestCase):
    def test_all_triples(self):
        for n in (3, 4, 5):
            groups = list(combinations(range(n), 3))
            for edges in all_edges(n):
                size, both, one = tally(groups, edges)
                self.assertEqual(comb(n, 3), size)
                self.assertEqual(triples(range(n), edges), both)
                self.assertEqual(touch_amount(n, edges), one)
        with self.assertRaises(ValueError):
            triples(range(3), [(0, 1), (1, 0)])
        with self.assertRaises(ValueError):
            triples(range(3), [(0, 3)])

    def test_all_ties(self):
        # All score orderings with ties at or above the third position, every simple graph.
        for x in product(range(3), repeat=4):
            scores = dict(enumerate(x))
            g = list(combinations(range(4), 3))
            top = [ids for ids in g if sum(x[i] for i in ids) == sum(sorted(x)[-3:])]
            self.assertEqual(min(top), pick(scores))
            for edges in all_edges(4):
                self.assertEqual(tally(top, edges), tied(scores, edges))
        scores = {900: 5, 20: 8, 23: 2, 100: 5, 840: 5, 7: 1, 400: 6}
        edges = {(7, 20), (100, 400), (23, 900)}
        self.assertEqual(tied(scores, edges), (3, 1, 3))
        self.assertEqual(pick(scores), (20, 100, 400))

    def test_peaks_against_all_subsets(self):
        for n in range(1, 7):
            for x in product((0, 3, 16), repeat=n):
                for k in range(1, n + 1):
                    outcomes = [max(p) for p in combinations(x, k)]
                    self.assertEqual(
                        peaks(x, k),
                        (
                            F(sum(outcomes), len(outcomes)),
                            F(outcomes.count(max(x)), len(outcomes)),
                        ),
                    )
        for k in (-1, 0, 5):
            with self.assertRaises(ValueError):
                peaks([1, 2, 3], k)

    def test_pair_score_includes_negative_and_zero(self):
        pos = [1, 4, 7]
        z = {"WT": dict.fromkeys(pos, 0), "a": {1: 0, 4: 65535, 7: 0}}
        self.assertEqual(top_pair(z, "a", pos, 0), (1, 4, -16))
        self.assertEqual(top_pair(z, "a", pos, 48), (1, 4, 0))
        reverse = {"a": z["WT"], "WT": z["a"]}
        self.assertEqual(top_pair(reverse, "a", pos, 0), (1, 4, 16))
