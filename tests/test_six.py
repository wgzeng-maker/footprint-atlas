"""Slow, direct enumeration of small six-row examples."""

from collections import Counter
from itertools import combinations, product
import random
import unittest

from footprint_atlas import quartets as q
from quartets import six


def exhaustive(rows):
    p = len(rows[0])
    found = set()
    for ids in combinations(range(len(rows)), 6):
        for half in combinations(ids[1:], 2):
            left = [rows[i] for i in (ids[0], *half)]
            right = [rows[i] for i in ids[1:] if i not in half]
            flip = []
            for i in range(p):
                a = sorted(t[i] for t in left)
                b = sorted(t[i] for t in right)
                if a == b:
                    continue
                if sorted((a, b)) == [[0, 0, 0], [1, 1, 1]]:
                    flip.append(i)
                else:
                    flip = []
                    break
            if not flip:
                continue
            before = left + right
            after = [
                tuple(1 - x if i in flip else x for i, x in enumerate(t))
                for t in before
            ]
            if set(after) & set(before):
                continue

            def h(group, three):
                return Counter(tuple(t[i] for i in three) for t in group)

            triples = tuple(
                three
                for three in combinations(range(p), 3)
                if all(t[i] != -1 for t in before for i in three)
                and h(before, three) != h(after, three)
            )
            if triples:
                found.add((tuple(sorted(map(q.encode, before))), tuple(flip), triples))
    return found


def check(rows):
    codes = [q.encode(t) for t in rows]
    out = []
    p = len(rows[0])
    for m in six.moves(codes, p):
        q.verify(m, p)
        out.append(
            (
                tuple(sorted(m.rows)),
                tuple(q.positions(m.change)),
                tuple(sorted(m.triples())),
            )
        )
    if len(set(out)) != len(out):
        raise ValueError("Duplicate")
    return set(out)


BASE = [
    (1, 0, 0, 1),
    (0, 1, 0, 1),
    (0, 0, 1, 1),
    (1, 1, 1, 0),
    (0, 0, 0, 0),
    (0, 0, 0, 0),
]


class TestSix(unittest.TestCase):
    def test_needs_more_than_four(self):
        codes = list(map(q.encode, BASE))
        self.assertFalse(list(q.moves(codes, 4)))
        self.assertEqual(check(BASE), exhaustive(BASE))
        self.assertEqual(len(check(BASE)), 1)
        self.assertEqual(len(check(BASE[:-1])), 0)
        self.assertEqual(six.groups(codes), len(set(combinations(sorted(codes), 3))))
        self.assertEqual(check(BASE * 2), exhaustive(BASE * 2))
        self.assertEqual(len(check(BASE * 2)), 4)

    def test_total_and_missing(self):
        rows = [t + (1 - t[3], int(i > 0) if i % 3 else -1) for i, t in enumerate(BASE)]
        self.assertEqual(check(rows), exhaustive(rows))
        codes = list(map(q.encode, rows))
        r = six.summary(codes, [5, 10, 80, 150, 160, 180], [(0, 1), (0, 3), (3, 4)])
        self.assertEqual(r[None]["both"], 1)
        self.assertEqual(r[(0, 1)]["far"], 0)
        self.assertEqual(r[(0, 3)]["sets"], 1)
        self.assertEqual(r[(3, 4)]["sets"], 0)
        rows[0] = rows[0][:-1] + (1,)
        self.assertFalse(check(rows))
        self.assertEqual(check(rows), exhaustive(rows))
        # Unknown on all three of one group cannot count as an accessible call.
        rows = [t + (-1 if t[-1] else 0,) for t in BASE]
        self.assertFalse(check(rows))

    def test_cancellation(self):
        rows = [(a, b, a ^ b) for a, b in product((1, 0), repeat=2)]
        rows.extend([(0, 0, 1), (0, 0, 0)])
        self.assertTrue(list(q.moves(list(map(q.encode, rows)), 3)))
        self.assertFalse(check(rows))
        self.assertEqual(check(rows), exhaustive(rows))

    def test_crosscheck(self):
        rng = random.Random(1727)
        for i in range(125):
            p = 3 + i % 4
            choices = [1, 0] if i % 2 else [1, 0, 0, -1]
            rows = [tuple(rng.choices(choices, k=p)) for _ in range(6 + i % 5)]
            if i % 5 == 0:
                rows[:6] = [t + (0,) * (p - 4) for t in BASE] if p >= 4 else rows[:6]
            self.assertEqual(check(rows), exhaustive(rows))
            codes = sorted(map(q.encode, rows))
            self.assertEqual(six.groups(codes), len(set(combinations(codes, 3))))


if __name__ == "__main__":
    unittest.main()
