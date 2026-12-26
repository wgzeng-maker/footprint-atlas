"""Direct read enumeration and independent small-grid acceptance checks."""

from collections import Counter
from fractions import Fraction
from math import comb, isclose
from itertools import product, combinations
from unittest import TestCase
import numpy as np
from footprint_atlas.patch_search import Windows, Span, choose, Part, Event, HUMAN
from footprint_atlas.patch_bounds import effect, independent
from footprint_atlas.patch_ties import sensitivity, spatial_choices


def catalog(pos, w, minimum, segments, fraction=(1, 2), flanks=False):
    for lo, hi in segments:
        length = w * (3 if flanks else 1)
        for start in range(lo, hi - length + 2):
            groups = []
            for j, b in enumerate((0, 1, 0) if flanks else (1,)):
                ix = [
                    i
                    for i, u in enumerate(pos)
                    if start + j * w <= u < start + (j + 1) * w
                ]
                if len(ix) < minimum:
                    break
                k = (fraction[0] * len(ix) + fraction[1] - 1) // fraction[1]
                groups.append(Part(tuple(ix), k, b))
            else:
                yield start, Event(tuple(groups))


def resolve(event, row):
    states = product(*([0, 1] if x < 0 else [x] for x in row))
    return {
        all(sum(x[i] == q.success for i in q.columns) >= q.k for q in event.parts)
        for x in states
    }


def pilot_score(rule, first, second):
    return (
        sum(rule(tuple(row)) for row in second) - sum(rule(tuple(row)) for row in first)
    ) / len(first)


def brute_transfer(rule, samples):
    def endpoints(x):
        completions = product(*([0, 1] if a < 0 else [a] for a in x))
        v = [int(rule(z)) for z in completions]
        return [min(v), max(v)]

    def rates(pop):
        return [Fraction(sum(t), len(pop)) for t in zip(*map(endpoints, pop))]

    rows = [(rates(x), rates(y)) for x, y in samples]
    return (
        sum(y[0] - x[1] for x, y in rows) / len(rows),
        sum(y[1] - x[0] for x, y in rows) / len(rows),
    )


def project(rule, first, second, samples):
    scores = [pilot_score(r, first, second) for r in rule]
    best = max(map(abs, scores))
    held = []
    for r, d in zip(rule, scores):
        if abs(d) == best:
            a, b = brute_transfer(r, samples)
            held.append((a, b) if d > 0 else ((-b, -a) if d < 0 else (0, 0)))
    return scores[list(map(abs, scores)).index(best)], (
        min(a for a, b in held),
        max(b for a, b in held),
    )


class WindowTests(TestCase):
    def test_base_intervals_and_empty_sides(self):
        pos = np.array(
            [
                -512,
                -511,
                -508,
                -495,
                -46,
                -40,
                -34,
                -33,
                33,
                34,
                35,
                46,
                47,
                502,
                503,
                511,
            ]
        )
        for w, limit in ((15, 3), (147, 10), (16, 1), (1, 1)):
            for frac in ((1, 2), (2, 3), (1, 1)):
                for flanks in (False, True):
                    scan = Windows(pos, Span(w, limit, flanks, frac))
                    oracle = list(catalog(pos, w, limit, HUMAN, frac, flanks))
                    self.assertEqual(list(scan.starts), [i for i, event in oracle])
                    self.assertEqual(
                        [scan.event(i) for i in range(len(oracle))],
                        [event for _, event in oracle],
                    )
        self.assertEqual(list(Windows(pos, Span(1, 1)).starts), pos.tolist())

    def test_literal_missing_completions(self):
        pos = np.arange(6)
        rows = np.array(list(product((-1, 0, 1), repeat=6)))
        for span in (
            Span(2, 1, True),
            Span(2, 1, True, (1, 1)),
            Span(4, 2, False, (3, 4)),
        ):
            scan = Windows(pos, span, ((0, 5),))
            for j in range(len(scan.starts)):
                q = scan.event(j)
                actual = [resolve(q, x) for x in rows]
                observed, blocks = q.sample(rows)
                self.assertEqual(
                    (observed.lo, observed.hi),
                    (sum(map(min, actual)), sum(map(max, actual))),
                )
                self.assertEqual(observed.lo, spatial_choices(scan, rows)[j])
                self.assertEqual(observed.hi, spatial_choices(scan, rows, True)[j])
                for part, b in zip(q.parts, blocks):
                    self.assertEqual(
                        [s.lo for s in b.sites],
                        list((rows[:, part.columns] == part.success).sum(0)),
                    )

    def test_independence_forecast_all_locations(self):
        pos = np.array([-100, -99, -97, -95, -94, -90, -88, 48, 49, 50, 53, 58, 60, 61])
        p = np.random.default_rng(9).integers(0, 11, (2, len(pos)))
        for length in (1, 4, 13, 15, 147):
            for frac in ((1, 2), (1, 1), (1, 3)):
                scan = Windows(pos, Span(length, 1, False, frac))
                ans = scan.prediction(p / 10)
                for j in range(len(scan.starts)):
                    part = scan.event(j).parts[0]
                    x, y = [
                        independent(tuple(map(int, a)), 10, part.k)
                        for a in p[:, part.columns]
                    ]
                    self.assertAlmostEqual(y - x, ans["independent"][j])
                    self.assertAlmostEqual(
                        np.diff(p[:, part.columns].mean(1))[0] / 10, ans["mean"][j]
                    )

    def test_reflected_interval(self):
        pos = np.array([-75, -73, -72, -66, 61, 63, 65, 72, 75])
        scan = Windows(pos, Span(8, 2))
        for i in range(len(scan.starts)):
            q = scan.pick("short", np.zeros(len(scan.starts)), i)

            def order(j):
                return (
                    abs(scan.starts[j] + q.right),
                    abs(
                        len(scan.event(j).parts[0].columns)
                        - len(q.event.parts[0].columns)
                    ),
                    scan.starts[j],
                )

            expected = min(
                (j for j, v in enumerate(scan.starts) if q.left * v < 0), key=order
            )
            self.assertEqual(expected, scan.mirror(q))
        scan = Windows(np.array([-45, -41]), Span(1, 1))
        self.assertIsNone(scan.mirror(scan.pick("site", np.zeros(2))))

    def test_almost_certain_is_not_exactly_certain(self):
        # Both tails round to 1. The first position matters precisely when
        # the remaining 74 sites contribute 37 protected calls.
        scan = Windows(np.arange(33, 108), Span(75, 75))
        p = np.full((2, 75), 15 / 16)
        p[1, 0] = 31 / 32
        exact = Fraction(comb(74, 37) * 15**37, 32 * 16**74)
        self.assertLess(exact, Fraction(1, 10**20))
        for side in (1, -1):
            delta = scan.prediction(p[::side])["independent"].item()
            self.assertTrue(
                isclose(delta, side * float(exact), rel_tol=1e-13, abs_tol=0)
            )

    def test_rules_and_ties_directly(self):
        rng = np.random.default_rng(73)
        pos = np.array([3, 4, 5])
        seg = ((3, 5),)
        spans = dict(short=Span(2, 1), long=Span(3, 2), flanked=Span(1, 1, True))
        words = list(product((0, 1), repeat=3))
        catalogues = {
            "site": [lambda x, i=i: int(x[i]) for i in range(3)],
            "count": [lambda x, k=k: sum(x) >= k for k in (1, 2, 3)],
            "full": [],
            "short": [lambda x: bool(x[0] or x[1]), lambda x: bool(x[1] or x[2])],
            "long": [lambda x: sum(x) >= 2],
            "flanked": [lambda x: x == (0, 1, 0)],
        }
        catalogues["pair"] = catalogues["site"] + [
            lambda x, a=a, b=b, k=k: x[a] + x[b] >= k
            for k in (2, 1)
            for a, b in combinations(range(3), 2)
        ]
        for val in product((0, 1), repeat=8):
            truth = dict(zip(words, val))
            if all(
                truth[x] <= truth[y]
                for x, y in product(words, repeat=2)
                if all(u <= v for u, v in zip(x, y))
            ):
                catalogues["full"].append(lambda x, t=truth: t[x])
        self.assertEqual(len(catalogues["full"]), 20)
        for i in range(40):
            a, b = rng.integers(0, 2, (2, 5, 3))
            if i == 0:
                b = a
            samples = [
                (rng.integers(-1, 2, (j, 3)), rng.integers(-1, 2, (j + 2, 3)))
                for j in (2, 5)
            ]
            chosen = choose(pos, a, b, seg, spans)
            limits = sensitivity(pos, a, b, samples, chosen, seg, spans)
            for t in chosen:
                r = t.event
                self.assertEqual(
                    (r.sample(b)[0].lo - r.sample(a)[0].lo) / 5, t.difference
                )
                letter, endpoints = project(catalogues[t.family], a, b, samples)
                self.assertEqual(
                    abs(letter) if t.family == "full" else letter,
                    abs(t.difference) if t.family == "full" else t.difference,
                )
                self.assertEqual(endpoints, limits[t.family])
                held = effect(
                    [[r.sample(x)[0] for x in pair] for pair in samples], t.sign
                )
                self.assertLessEqual(endpoints[0], held[0])
                self.assertGreaterEqual(endpoints[1], held[1])

    def test_sparse_does_not_drop_molecules(self):
        pos = np.array([-35, 35])
        x = np.array([[1, 1], [0, 0]])
        choices = choose(pos, x, x)
        self.assertEqual(Counter(t.tags for t in choices)["unresolved"], 3)
        self.assertTrue(all(t.sign == 0 for t in choices))
        for q in choices:
            if q.event is None:
                self.assertEqual(q.searched, 0)

    def test_invalid_definitions(self):
        for op in [
            lambda: Span(1, 2),
            lambda: Span(2, 1, False, (3, 2)),
            lambda: Windows(np.array([-44, 0]), Span(1, 1)),
            lambda: Windows(np.array([33, 33]), Span(1, 1)),
            lambda: Part((1, 1), 2),
            lambda: Event((Part((1,), 1),) * 2),
            lambda: Event(),
            lambda: Event((Part((1,), 1),)).sample([[0]]),
            lambda: choose(np.array([33]), np.array([[-1]]), np.array([[0]])),
        ]:
            with self.assertRaises(ValueError):
                op()
