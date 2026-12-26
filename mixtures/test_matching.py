"""Validate ordinal responses and partial-pattern bounds against explicit rows."""

from collections import Counter
from itertools import product
from statistics import fmean
import unittest

import numpy as np

from exposure import reads
from footprint_atlas import matching
from . import matched as m, partial


def all_fills(cells):
    """Independent replacements at all unknown positions in a tiny matrix."""
    coords = list(zip(*np.where(cells == 2)))
    for bits in product((0, 1), repeat=len(coords)):
        result = cells.copy()
        for k, x in zip(coords, bits):
            result[k] = x
        yield result


def outcomes(r):
    y = r[-3:] == 0
    n = sum(y)
    return np.array([n >= 2, n >= 1, n == 3, n / 3, *y], float)


def state(r, view):
    if view == "individual":
        return tuple(r[:-3])
    bits = tuple(r[i] == 1 and r[i + 1] == 1 for i in range(0, len(r) - 3, 2))
    return bits if view == "both" else sum(bits)


def point(first, second, view):
    return [
        outcomes(b) - outcomes(a)
        for a in first
        for b in second
        if state(a, view) == state(b, view)
    ]


class TestPartial(unittest.TestCase):
    def test_ternary_roundtrip(self):
        symbols = np.array([reads.C, reads.T, 0])
        for w in (3, 5, 7, 19):
            rng = np.random.default_rng(w)
            x = rng.integers(0, 3, (230, w))
            x[-1] = 2
            self.assertTrue(
                np.array_equal(partial.unpack(partial.record(symbols[x]), w), x)
            )

    def test_compression(self):
        def key(x):
            return "".join("01?"[v] for v in x)

        inp = np.array([(*v, 1, 1, 0) for v in product(range(3), repeat=4)])
        for view in m.VIEWS:
            masks = list(map(key, m.labels(inp, view)))
            for r, mask in zip(inp, masks):
                codes = {state(f[0], view) for f in all_fills(np.array([r]))}
                if view == "count":
                    expect = set(
                        range(mask.count("1"), 1 + len(mask) - mask.count("0"))
                    )
                else:
                    expect = {
                        tuple(map(int, x))
                        for x in product(*[z if z != "?" else "01" for z in mask])
                    }
                self.assertEqual(expect, codes)

    def test_all_responses(self):
        x = np.array(
            [[1, 0, 1, 1, 1, 0, 0], [0, 1, 2, 1, 1, 2, 0], [0, 1, 0, 0, 0, 1, 1]]
        )
        y = np.array(
            [[1, 0, 1, 1, 0, 0, 0], [1, 2, 1, 2, 2, 1, 1], [0, 1, 2, 0, 1, 0, 0]]
        )
        for view in m.VIEWS:
            a, b = (m.compress(z, np.ones(3, dtype=int), 4, view) for z in (x, y))
            observed, detail = m.comparison(a, b)
            simple = matching.binary([tuple(r.values()) for r in m.example(a, b)])
            self.assertAlmostEqual(observed[0]["lower"], simple["lower"])
            self.assertAlmostEqual(observed[0]["upper"], simple["upper"])
            self.assertAlmostEqual(detail["log_lower"], simple["log_e_lower"])
            complete = point(x[[0, 2]], y[:1], view)
            for i, r in enumerate(observed):
                self.assertAlmostEqual(r["effect"], np.mean(complete, axis=0)[i])
            for left, right in product(all_fills(x), all_fills(y)):
                values = point(left, right, view)
                for i, z in enumerate(np.mean(values, axis=0)):
                    r = observed[i]
                    self.assertTrue(r["lower"] - 1e-10 <= z <= r["upper"] + 1e-10)
                    self.assertTrue(
                        r["assigned_lower"]
                        <= r["lower"]
                        <= r["upper"]
                        <= r["assigned_upper"]
                    )

    def test_known_ordinal_and_weights(self):
        gen = np.random.default_rng(429)
        for k in (1, 3, 5):
            a = gen.integers(0, 2, (42, k * 2 + 3))
            b = gen.integers(0, 2, (39, k * 2 + 3))
            for view in m.VIEWS:
                values = point(a, b, view)
                if not values:
                    continue
                u, z = (
                    m.compress(t, np.ones(len(t), dtype=int), len(t), view)
                    for t in (a, b)
                )
                observed, detail = m.comparison(u, z)
                freq = Counter(state(x, view) for x in a)
                qty = Counter(state(x, view) for x in b)
                weights = {x: freq[x] * qty[x] for x in freq.keys() & qty.keys()}
                t = max(weights.values())
                for i, r in enumerate(observed):
                    self.assertEqual(r["pairs"], len(values))
                    self.assertAlmostEqual(r["largest"], t / len(values))
                    self.assertEqual(r["lower"], r["upper"])
                    self.assertAlmostEqual(r["effect"], r["lower"])
                    self.assertAlmostEqual(fmean(u[i] for u in values), r["effect"])
                    remain = [
                        outcomes(y)[i] - outcomes(x)[i]
                        for x in a
                        for y in b
                        if state(x, view) == state(y, view)
                        and weights[state(x, view)] < t
                    ]
                    if remain:
                        self.assertAlmostEqual(fmean(remain), r["without"])
                    else:
                        self.assertIsNone(r["without"])

    def test_no_support(self):
        a = m.compress(np.full((1, 7), 2), np.array([32]), 32, "both")
        r, detail = m.comparison(a, a)
        self.assertIsNone(r[0]["lower"])
        self.assertIsNone(r[0]["effect"])
        self.assertIsNone(detail["log_complete"])
        self.assertEqual(detail["losses"], 1024)
