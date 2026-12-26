"""Exhaustive solutions on tiny panels with unknown marks and wrong calls."""

from collections import Counter
from itertools import product
import random
import unittest

import numpy as np

from . import stability as s


def enumerate_labels(row, view):
    for x in product(*[("0", "1") if c == "?" else (c,) for c in row[:-3]]):
        if view == "individual":
            yield x
        else:
            bits = tuple(x[j : j + 2] == ("1", "1") for j in range(0, len(x), 2))
            yield sum(bits) if view == "count" else bits


def costs(row):
    out = {}
    for core in product("01", repeat=3):
        y = int(core.count("0") >= 2)
        price = sum(a != "?" and a != b for a, b in zip(row[-3:], core, strict=True))
        out[y] = min(out.get(y, 3), price)
    return out


def exact(records, view):
    a = len(records) // 2
    labels = [set(enumerate_labels(x, view)) for x in records]
    answers = [costs(x) for x in records]
    lowest = 10**6
    max_scale = 0
    net = 10**6
    for filled in product(*labels):
        e, late = Counter(filled[:a]), Counter(filled[a:])
        weights = [-late[k] for k in filled[:a]] + [e[k] for k in filled[a:]]
        max_scale = max(max_scale, sum(n * n for n in weights))
        for ys in product((0, 1), repeat=len(records)):
            delta = sum(u * v for u, v in zip(ys, weights, strict=True))
            price = sum(p[y] for p, y in zip(answers, ys, strict=True))
            if price == 0:
                net = min(net, delta)
            if delta <= 0:
                lowest = min(lowest, price)
    return lowest, max_scale, net


class StabilityTests(unittest.TestCase):
    def test_gain_sorting(self):
        rng = random.Random(483)
        for _ in range(80):
            gains = [(rng.choice((1, 2)), rng.randrange(9)) for _ in range(7)]
            threshold = rng.randrange(1 + sum(n for _, n in gains))
            exact = min(
                sum(y * c for (c, n), y in zip(gains, choice, strict=True))
                for choice in product((0, 1), repeat=7)
                if sum(y * n for (c, n), y in zip(gains, choice, strict=True))
                >= threshold
            )
            self.assertEqual(s.optimal(threshold, Counter(gains))[0], exact)

    def test_exhaustive(self):
        rng = random.Random(7190)
        positive = 0
        for _ in range(48):
            rows = []
            for i in range(6):
                edges = (
                    "1101"
                    if i % 3 == 0
                    else rng.choice(["1?01", "0?00", "110?", "1?11", "1101", "11??"])
                )
                core = rng.choice(
                    ["111", "1?1", "?10", "011"]
                    if i < 3
                    else ["000", "00?", "01?", "100"]
                )
                rows.append(edges + core)
            for view in ("individual", "count", "both"):
                matrix = np.array([["01?".index(k) for k in word] for word in rows])
                sides = [
                    s.classes(
                        matrix[3 * i : 3 * i + 3], np.ones(3, dtype=int), view, i == 0
                    )
                    for i in (0, 1)
                ]
                result = s.summarize(sides, view == "count")
                qty, scale, net = exact(rows, view)
                self.assertLessEqual(result["flips_lower"], qty)
                self.assertGreaterEqual(result["flips_example"], qty)
                self.assertGreaterEqual(result["scale_upper"], scale)
                self.assertLessEqual(result["net_lower"], net)
                self.assertGreaterEqual(result["net_example"], net)
                positive += int(qty > 0)
        self.assertGreater(positive, 20)

    def test_flip_both_calls(self):
        x = s.summarize([Counter({("00", 0, 2): 3}), Counter({("00", 1, 2): 6})], False)
        self.assertEqual(x["flips_lower"], 6)
        self.assertEqual(x["twos"], 3)
        self.assertEqual(x["scale_upper"], 162)
        self.assertEqual(x["exponent"], 4)
