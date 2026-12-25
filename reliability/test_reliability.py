"""Independent finite checks against the upstream caller on completed molecules."""

import io
import itertools
import unittest

import numpy as np

from benchmark import (
    GATES,
    MODES,
    chunks,
    cycle,
    evaluate,
    hidden,
    metrics,
    pairs,
    population,
)
from logic import Analysis, Evidence, Label, Twice, bounds
from project import Rules, pinned, published
from records import DATA, coord, overlapping, pack, packet, read, unpack


def site_fixture():
    p = np.array([0, 10, 65, 100, 135, 190, 200])
    x = np.array([[0, 1, -1, -1, -1, 1, 0], [0, 1, 1, 1, 1, 1, 0], [0, 1, 1, 0, 1, 1, 0]])
    return p, x


def all_words(alphabet, n):
    return np.array(list(itertools.product(alphabet, repeat=n)), np.int8)


class Finite(unittest.TestCase):
    def test_caller(self):
        pinned()
        # Long when equal to threshold. Test highly irregular coordinates,
        # borders, adjacent pairs, missing endpoints, and an alternative cutoff.
        for p, rules in [
            ([0, 10, 65, 100, 135, 190, 200], Rules()),
            ([2, 3, 70, 71, 72, 99, 169], Rules()),
            ([1, 4, 10, 18, 22, 23, 68], Rules(22, 22)),
            ([0, 2, 18, 80, 144, 245], Rules(90, 35)),
            ([4, 5, 7], Rules()),
        ]:
            binary = all_words((0, 1), len(p))
            x = all_words((-1, 0, 1), len(p))
            i, j = np.triu_indices(len(p), 1)
            labels = published(binary, p, rules)
            # Evaluate connectivity directly on binary substrings without
            # published prefix logic or shortcut code.
            target = np.stack(
                [
                    ((labels[:, a] == 3) & (labels[:, b] == 3)).astype(int)
                    * (1 + (binary[:, a : b + 1] == 1).all(axis=1).astype(int))
                    for a, b in zip(i, j)
                ],
                axis=1,
            )
            truth = np.zeros((len(x), len(i), 3), bool)
            for row, t in zip(binary, target):
                applies = ((x < 0) | (x == row)).all(1)
                truth[applies] |= np.eye(3, dtype=bool)[t]
            analysis = Analysis(x, p, rules)
            z, q = analysis.evidence(i, j)
            predicted, gates = analysis.claims(i, j, z, q)
            self.assertEqual(set(gates), set(GATES))
            for observed, expected in [
                (z.low, truth.argmax(2)),
                (z.high, 2 - truth[:, :, ::-1].argmax(2)),
                (z.split_real, truth[:, :, 1]),
                (q.same_can, truth[:, :, 2]),
                (q.both_must, ~truth[:, :, 0]),
                (q.same_must, truth[:, :, 2] & (truth.sum(2) == 1)),
                (q.split_must, truth[:, :, 1] & (truth.sum(2) == 1)),
                (gates["twice"], gates["paper"] & (truth.sum(2) == 1) & (predicted == z.low)),
                (gates["sharp"], gates["paper"] & (predicted == z.low)),
            ]:
                np.testing.assert_array_equal(observed, expected)
            complete = analysis.label.complete(i, j)
            self.assertFalse((complete & ((truth.sum(2) != 1) | (predicted != z.low))).any())
            self.assertFalse((gates["two_flanks"] & ~gates["sharp"]).any())
            self.assertFalse(
                (
                    gates["paper"]
                    & ~np.take_along_axis(truth, predicted[:, :, None], axis=2).squeeze(2)
                ).any()
            )

    def test_full_population_space(self):
        # Every ordered table of four nonempty feasible subsets of three classes.
        # Some such tables cannot arise on a shared grid, giving a stronger check.
        choices = [tuple(z for z in range(3) if k & (1 << z)) for k in range(1, 8)]
        combos = list(itertools.product(choices, repeat=4))
        a = np.array([[min(q) for q in row] for row in combos]).T
        b = np.array([[max(q) for q in row] for row in combos]).T
        split = np.array([[1 in q for q in row] for row in combos]).T
        z = Evidence(a, b, split, split | ((a == 0) & (b == 2)))
        f = bounds(z)
        lo = []
        hi = []
        for row in combos:
            values = [
                v.count(2) / (4 - v.count(0)) for v in itertools.product(*row) if v.count(0) < 4
            ]
            lo.append(min(values, default=np.nan))
            hi.append(max(values, default=np.nan))
        np.testing.assert_allclose(f["lo"], lo, equal_nan=True)
        np.testing.assert_allclose(f["hi"], hi, equal_nan=True)

    def test_hidden_split(self):
        p, x = site_fixture()
        i, j = np.array([1]), np.array([5])
        a = Analysis(x, p)
        z, _ = a.evidence(i, j)
        self.assertEqual(a.label.classes(i, j).ravel().tolist(), [2, 2, 1])
        keep = np.array([[1], [1], [0]], bool)
        f = bounds(z, keep)
        self.assertEqual(
            [f[k][0] for k in ("lo", "hi", "ext_low", "ext_high", "two")], [0.5, 1, 1, 1, 1]
        )
        shorter = [0, 10, 35, 45, 55, 80, 90]
        z, _ = Analysis(x, shorter).evidence(i, j)
        f = bounds(z, keep)
        self.assertEqual([f[k][0] for k in ("gap", "lo", "hi")], [0.5, 1, 1])

    def test_empty_denominator(self):
        p, x = site_fixture()
        i, j = np.array([1]), np.array([5])
        z, _ = Analysis(np.zeros_like(x), p).evidence(i, j)
        self.assertTrue(np.isnan(bounds(z)["lo"][0]))
        self.assertTrue(np.isnan(bounds(z)["hi"][0]))
        z, _ = Analysis(x[:1], p).evidence(i, j)
        f = bounds(z)
        self.assertEqual((f["lo"][0], f["hi"][0]), (0, 1))
        self.assertTrue(np.isnan(f["ext_low"][0]))
        self.assertEqual(metrics(f, None)["global_defined"], 0)

    def test_parameters(self):
        p, x = site_fixture()
        with self.assertRaises(ValueError):
            Twice.prepare(x, p, Rules(55, 60))
        with self.assertRaises(ValueError):
            Twice.prepare(x[:, :2], p[:2])
        with self.assertRaises(ValueError):
            Twice.prepare(x, p[::-1])
        with self.assertRaises(ValueError):
            Twice.prepare(x + 2, p)

    def test_evaluation_before_mask(self):
        p, x = site_fixture()
        # Half the original rows are joined, half separate. Lose the three
        # internal calls on all split rows and both endpoints on two rows.
        raw = np.tile(x[1:], (10, 1))
        ex = raw.copy()
        ex[1::2, 2:5] = -1
        ex[:2, [1, 5]] = -1
        i, j = np.array([1]), np.array([5])
        ref = Label.prepare(raw, p)
        analysis = Analysis(ex, p)
        z, q = analysis.evidence(i, j)
        _, masks = analysis.claims(i, j, z, q)
        self.assertEqual(int(masks["paper"].sum()), 18)
        self.assertEqual(int(masks["sharp"].sum()), 9)
        use = ref.complete(i, j)
        ok, g, y = population(z, ref.classes(i, j), use, len(raw))
        self.assertTrue(ok[0])
        self.assertEqual(y[0], 0.5)
        self.assertEqual(g["parent_min"][0], 9)
        self.assertEqual(g["parent_max"][0], 20)
        self.assertEqual(metrics(g, y)["global_miss"], 1)
        use[0] = False
        self.assertFalse(population(z, ref.classes(i, j), use, len(raw))[0][0])


class Pipeline(unittest.TestCase):
    def setUp(self):
        self.w = next(read(DATA / "active.bin.gz"))

    def test_pair_rules(self):
        p = np.array([0, 10, 19, 20, 21, 250, 251])
        i, j = pairs(p)
        self.assertEqual(
            list(zip(i, j)),
            [(0, 3), (0, 4), (0, 5), (1, 5), (1, 6), (2, 5), (2, 6), (3, 5), (3, 6), (4, 6)],
        )
        u, v = pairs(self.w.p)
        m = self.w.gc[u] & self.w.gc[v]
        a, b = map(np.concatenate, zip(*chunks(self.w, "context", 1200)))
        np.testing.assert_array_equal(a, u[m])
        np.testing.assert_array_equal(b, v[m])

    def test_erasure(self):
        w = self.w
        c = cycle(w)
        np.testing.assert_array_equal(np.sort(c), np.arange(len(w.x)))
        self.assertFalse((c == np.arange(len(w.x))).any())
        np.testing.assert_array_equal(c, cycle(w))
        for mode in MODES:
            raw = hidden(w, mode)
            self.assertFalse(((w.x != raw) & (raw >= 0)).any())
        np.testing.assert_array_equal(hidden(w, "donor") < 0, (w.x < 0) | (w.x[c] < 0))
        np.testing.assert_array_equal(hidden(w, "context") < 0, (w.x < 0) | ~w.gc)
        np.testing.assert_array_equal(hidden(w, "native"), w.x)

    def test_chunk_independence(self):
        for (a, cases), (b, other) in zip(evaluate(self.w), evaluate(self.w, 2900), strict=True):
            self.assertEqual(a.keys(), b.keys())
            for key, value in a.items():
                if isinstance(value, str):
                    self.assertEqual(value, b[key])
                else:
                    self.assertAlmostEqual(value, b[key], places=9, msg=key)
            self.assertEqual(cases, other)

    def test_io(self):
        w = self.w
        w.validate()
        np.testing.assert_array_equal(unpack(pack(w), *w.x.shape), w.x)
        with self.assertRaises(ValueError):
            unpack(bytes([3]), 1, 1)
        with self.assertRaises(ValueError):
            unpack(bytes([64]), 1, 1)
        with self.assertRaises(ValueError):
            unpack(bytes([1]), 1, 5)
        a = io.BytesIO()
        packet(w, a)
        self.assertEqual(len(a.getvalue().split(b"\n", 1)[1]), (w.x.size + 3) // 4)

    def test_intervals(self):
        self.assertEqual(coord("chr1:1-2115"), ("chr1", 0, 2114))
        occupied = {"chr1": [(0, 2114)]}
        self.assertTrue(overlapping("chr1:2114-2222", occupied))
        self.assertFalse(overlapping("chr1:2115-2222", occupied))
        self.assertFalse(overlapping("chr3:1-2115", occupied))
