"""Check assignment products against exhaustive counting in deterministic examples."""

from fractions import Fraction
from itertools import permutations
import unittest
import numpy as np

from footprint_atlas import effects as e


class Effects(unittest.TestCase):
    def test_orders(self):
        pairs = np.triu_indices(8, 1)
        # Dependence is deliberate, including ties within and across sequences.
        x = np.array([[int(d) for d in f"{(i * 89) % 253:08b}"] for i in range(64)])
        y = np.roll(x, 3, axis=1)
        result = e.section(x, y, pairs)
        reverse = e.section(y, x, pairs)
        np.testing.assert_array_equal(reverse.d, -result.d)
        np.testing.assert_array_equal(reverse.h, result.h)
        for k, (i, j) in enumerate(zip(*pairs, strict=True)):

            def hist(v):
                return np.array(
                    [
                        np.bincount(2 * b[:, i] + b[:, j], minlength=4)
                        for b in np.split(v, 4)
                    ]
                )

            w, a = hist(x), hist(y)
            d = h = 0
            for u, v, r, s in permutations(range(4)):
                wt = w[u, 0] * w[v, 3]
                ws = w[u, 1] * w[v, 2]
                at = a[r, 0] * a[s, 3]
                ass = a[r, 1] * a[s, 2]
                d += at * ws - ass * wt
                h += (at + ass) * (wt + ws)
            self.assertEqual((d, h), (result.d[k], result.h[k]))

    def test_same_odds_different_margins(self):
        # Uniform cell probabilities vs an independent biased table.
        # The site means change from 1/2 to 3/4 and agreement also changes.
        def table(values):
            return np.repeat(np.array(values)[:, None, None], 4, axis=1)

        w = table([4] * 4)
        a = table([1, 3, 3, 9])
        pos = e.contrast(w, a)
        self.assertEqual(pos.d[0], 0)
        self.assertGreater(pos.h[0], 0)
        self.assertNotEqual(pos.shift[0], 0)  # Pseudocounts affect the pilot.
        delta = e.separate(pos, pos)
        self.assertEqual(delta.squared[0], 0)
        self.assertLess(delta.gain(pos.shift)[0], 0)

    def test_fixed_endpoints(self):
        w = np.tile([[0, 0], [1, 1]], (96, 1))
        a = np.tile([[0, 1], [1, 0]], (96, 1))
        pair = np.triu_indices(2, 1)
        pilot, result = e.split(w, a, pair)
        self.assertLess(pilot.shift[0], -0.99)
        self.assertEqual(pilot.d[0], -pilot.h[0])
        self.assertEqual(result.squared[0], result.weight[0])
        self.assertEqual(result.gain(-1)[0], result.squared[0])
        self.assertEqual(result.gain(1)[0], -3 * result.squared[0])
        _, zero = e.split(w, np.zeros_like(w), pair)
        self.assertEqual(zero.weight[0], 0)
        self.assertEqual(zero.gain(1)[0], 0)
        with self.assertRaises(ValueError):
            e.split(w[1:], a[1:], pair)
        with self.assertRaises(ValueError):
            e.split(w, -a, pair)

    def test_dependence_inside_block(self):
        # Each of four block types produces 16 identical calls. The two DNA
        # versions use the same seed. Averaging all possible sequences of
        # independent seed types recovers the population products exactly.
        import itertools

        ref = [0, 1, 2, 3]
        alt = [0, 0, 2, 3]
        states = list(itertools.product(range(4), repeat=4))

        def hist(calls):
            return np.array(
                [
                    [
                        [16 * int(calls[order[j]] == cell) for order in states]
                        for j in range(4)
                    ]
                    for cell in range(4)
                ]
            )

        out = e.contrast(hist(ref), hist(alt))
        self.assertEqual(
            Fraction(int(out.d.sum()), len(states) * e.DENOMINATOR), Fraction(2, 256)
        )
        self.assertEqual(
            Fraction(int(out.h.sum()), len(states) * e.DENOMINATOR), Fraction(4, 256)
        )
