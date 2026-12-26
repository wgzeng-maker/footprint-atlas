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


class Permutations(unittest.TestCase):
    def test_every_split(self):
        x = np.asarray([[int(d) for d in f"{(i * 31) % 251:08b}"] for i in range(128)])
        y = x.copy()
        y[::3, 1] = y[::3, 4]
        pairs = np.triu_indices(8, 1)
        w, a = (e.tables(z, pairs, 8) for z in (x, y))
        results = e.divisions(w, a)
        self.assertEqual(results.weight.shape, (35, 28))
        for row, g in enumerate(e.GROUPS[:35]):
            right = set(range(8)) - set(g)
            self.assertEqual(sorted(right), list(e.GROUPS[-row - 1]))

            def contrast(ids):
                arr = np.array(sorted(ids))
                return e.contrast(w[:, arr, :], a[:, arr, :])

            sep = e.separate(contrast(g), contrast(right))
            for k in ("squared", "linear", "weight"):
                np.testing.assert_array_equal(
                    getattr(results, k)[row] / e.DENOMINATOR**2, getattr(sep, k)
                )
        for idx in (np.arange(8)[::-1], [4, 1, 5, 2, 7, 6, 3, 0]):
            test = e.averaged(w[:, idx], a[:, idx])
            for k in ("squared", "linear", "weight"):
                np.testing.assert_array_equal(
                    getattr(test, k),
                    getattr(results, k).sum(0) / (35 * e.DENOMINATOR**2),
                )

    def test_eight_explicit(self):
        x = np.asarray([[int(d) for d in f"{(i * 29) % 127:07b}"] for i in range(128)])
        y = x.copy()
        y[::2, 3] = y[::2, 4]
        p, q = 3, 4
        ij = np.array([p]), np.array([q])

        def hist(z):
            return [
                list(map(int, np.bincount(2 * b[:, p] + b[:, q], minlength=4)))
                for b in np.split(z, 8)
            ]

        w, a = hist(x), hist(y)

        def product(i, j, k, m):
            tw = w[i][0] * w[j][3]
            uw = w[i][1] * w[j][2]
            ta = a[k][0] * a[m][3]
            ua = a[k][1] * a[m][2]
            return ta * uw - ua * tw, (ta + ua) * (tw + uw)

        num = den = linear = 0
        for order in permutations(range(8)):
            d, h = product(*order[:4])
            d2, h2 = product(*order[4:])
            num += d * d2
            den += h * h2
            linear += d * h2 + h * d2
        raw = e.divisions(e.tables(x, ij, 8), e.tables(y, ij, 8))
        # Each unordered division in the faster method represents two orders.
        self.assertEqual(
            (num, linear, den),
            tuple(2 * int(v.sum()) for v in (raw.squared, raw.linear, raw.weight)),
        )
        test = e.averaged(e.tables(x, ij, 8), e.tables(y, ij, 8))
        np.testing.assert_allclose(
            [test.squared[0], test.linear[0], test.weight[0]],
            np.array([num, linear, den]) / (40320 * 16**8),
            rtol=1e-13,
            atol=0,
        )
