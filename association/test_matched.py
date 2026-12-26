"""Direct permutations of six independent seed blocks on archived and synthetic tables."""

from itertools import permutations
import unittest
import numpy as np

from footprint_atlas import effects, data
from association import design, matched


def counts(calls, i, j):
    return [
        np.bincount(2 * part[:, i] + part[:, j], minlength=4)
        for part in np.split(calls, 6)
    ]


def direct(x, y, z, i, j):
    w, a, o = [counts(ds, i, j) for ds in (x, y, z)]
    lead = outside = h = 0
    for u, v, r, s, k, t in permutations(range(6)):
        tw, uw = w[u][0] * w[v][3], w[u][1] * w[v][2]
        ta, ua = a[r][0] * a[s][3], a[r][1] * a[s][2]
        to, uo = o[k][0] * o[t][3], o[k][1] * o[t][2]
        lead += (ta * uw - ua * tw) * (to + uo)
        outside += (to * uw - uo * tw) * (ta + ua)
        h += (tw + uw) * (ta + ua) * (to + uo)
    return lead, outside, h


class Matched(unittest.TestCase):
    def test_assignments(self):
        self.assertEqual(len(matched.ASSIGN), 90)
        self.assertEqual(len(set(matched.ASSIGN)), 90)
        for triple in matched.ASSIGN:
            self.assertEqual(
                sorted(q for i in triple for q in matched.IDS[i]), list(range(6))
            )

    def test_permute_real(self):
        rows = design.load()
        windows = {w.name: w for w in data.files("archive")}
        for r in rows[::29]:
            w = windows[r["window"]]
            ij = np.triu_indices(5, 1)
            for start in (0, 96):
                seq = [
                    w.predictions[t][start : start + 96, ::5][:, :5]
                    for t in ("WT", r["A"], r["outside"])
                ]
                tables = [effects.tables(q, ij, 6) for q in seq]
                a = matched.aligned(*tables)
                b = matched.aligned(tables[0], tables[2], tables[1])
                np.testing.assert_array_equal(a.lead, b.outside)
                np.testing.assert_array_equal(a.outside, b.lead)
                np.testing.assert_array_equal(a.weight, b.weight)
                for k, (i, j) in enumerate(zip(*ij, strict=True)):
                    self.assertEqual(
                        direct(*seq, i, j), (a.lead[k], a.outside[k], a.weight[k])
                    )

    def test_conditions(self):
        wt = np.tile([[0, 0], [1, 1]], (96, 1))
        change = 1 - wt
        change[:, 0] = wt[:, 0]
        ij = np.triu_indices(2, 1)
        result = matched.both(wt, change, wt, ij)
        self.assertEqual(result.weight[0], (1 / 4) ** 6)
        self.assertEqual(result.lead[0], result.weight[0])
        self.assertEqual(result.outside[0], 0)
        same = matched.both(wt, change, change, ij)
        self.assertEqual(same.lead[0], same.outside[0])
        absent = matched.both(wt, change, wt * 0, ij)
        self.assertEqual(
            (absent.weight[0], absent.lead[0], absent.outside[0]), (0, 0, 0)
        )
        high = matched.Matched(
            *(np.array([matched.DENOMINATOR], dtype=np.int64) for _ in range(3))
        )
        self.assertEqual(high.cross(high).outside[0], 1.0)
