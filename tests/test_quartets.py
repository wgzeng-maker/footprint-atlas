"""Four-row switches compared with exhaustive histograms and explicit pair tables."""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
import unittest

from footprint_atlas import quartets as q


def signature(rows):
    p = len(rows[0])
    return tuple(
        tuple(sorted((r[i], r[j]) for r in rows)) for i, j in combinations(range(p), 2)
    )


def triplet(rows):
    return tuple(sorted(z[:3] for z in rows))


class Quartets(unittest.TestCase):
    def test_all_small_histograms(self):
        types = list(product((0, 1), repeat=4))
        for n in (1, 2, 3, 4):
            grouped = defaultdict(list)
            for rows in combinations_with_replacement(types, n):
                grouped[signature(rows)].append(rows)
            for options in grouped.values():
                for rows in options:
                    moves = list(q.moves([q.encode(r) for r in rows], 4))
                    self.assertEqual(len(moves), len(options) - 1)
                    if moves:
                        m = moves[0]
                        q.verify(m, 4)
                        self.assertIn(
                            tuple(sorted(q.unpack(z, 4) for z in m.alternative())),
                            options,
                        )

    def test_partial_flag(self):
        # Only the last column can be missing. No row can switch its mask.
        types = list(product((0, 1), (0, 1), (0, 1), (-1, 0, 1)))
        grouped = defaultdict(set)
        for rows in combinations_with_replacement(types, 4):
            grouped[signature(rows)].add(triplet(rows))
        for rows in combinations_with_replacement(types, 4):
            options = grouped[signature(rows)]
            codes = [q.encode(r) for r in rows]
            moves = list(q.moves(codes, 4))
            valid = [z for z in moves if q.choose(z.parts, [0, 1, 2, 3]) == (0, 1, 2)]
            self.assertEqual(bool(valid), len(options) > 1)
            if valid:
                q.verify(valid[0], 4)

    def test_missing_columns_can_block_all_three_switches(self):
        rows = list(product((0, 1), repeat=2))
        panel = [(x, y, x ^ y) for x, y in rows]
        for pins in (1, 2, 3):
            codes = [
                q.encode(row + tuple(-1 if b else 0 for b in row[:pins]))
                for row in panel
            ]
            moves = list(q.moves(codes, 3 + pins))
            self.assertEqual(len(moves), int(pins < 3))
            if pins < 3:
                q.verify(moves[0], 3 + pins)
                self.assertEqual(len(moves[0].free), 3 - pins)

    def test_anchored_sensitivity_and_duplicates(self):
        rows = [(a, 1 - a, b, a ^ b, a ^ b, 1) for a, b in product((1, 0), repeat=2)]
        coords = [1, 4, 55, 92, 106, 220]
        values = list(map(q.encode, rows)) * 2
        result = q.audit(values, coords, [(0, 2), (2, 0), (0, 1), (0, 3)])
        self.assertEqual(q.audit(values[::-1], coords)[None], result[None])
        self.assertEqual(result[(0, 2)]["both"], 1)
        self.assertEqual(result[(0, 3)]["far"], 0)
        self.assertEqual(result[(0, 1)]["sets"], 0)
        item = result[None]["certificate"]
        self.assertEqual((item["x"], item["y"], item["z"]), (1, 55, 106))
        self.assertEqual(item["flip"], (1, 4))
        self.assertEqual(item["original"], (2, 0, 0, 2, 0, 2, 2, 0))
        self.assertEqual(item["alternative"], (1, 1, 1, 1, 1, 1, 1, 1))
        self.assertEqual(result[(2, 0)]["certificate"]["x"], 55)

    def test_no_switch(self):
        for rows in (
            [(0, 0, 0)] * 4,
            list(product((0, 1), repeat=2)),
            [(0, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 0)],
        ):
            self.assertEqual(list(q.moves(list(map(q.encode, rows)), len(rows[0]))), [])
        self.assertEqual(list(q.moves([0, 1, 2, 3], 2)), [])

    def test_input(self):
        for z in (3, 4, -7):
            with self.assertRaises(ValueError):
                q.encode([0, 1, -1, z])
        for t in (-1, 64, 9):
            with self.assertRaises(ValueError):
                list(q.moves([t], 3))
        with self.assertRaises(ValueError):
            q.audit([0], [1, 2, 2])
        with self.assertRaises(ValueError):
            q.audit([0], [5, 6, 7], [(0, 0)])
        with self.assertRaises(ValueError):
            q.audit([0], [2, 3, 4], [(0, 3)])
