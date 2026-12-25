import unittest

import numpy as np

import visible
from benchmark import chunks, cycle, evaluate, hidden
from logic import Analysis, bounds
from records import DATA, read


class Evidence(unittest.TestCase):
    def test_nested_conditions(self):
        regions = read(DATA / "active.bin.gz")
        next(regions)
        w = next(regions)
        main = list(evaluate(w))
        a, b, c = [r for r, _ in visible.score(w)]
        self.assertLessEqual(b["evaluated"], main[1][0]["evaluated"])
        self.assertLessEqual(c["reference"], b["reference"])
        self.assertLessEqual(c["evaluated"], b["evaluated"])
        self.assertLessEqual(a["evaluated"], main[0][0]["evaluated"])
        self.assertIsNone(a["two_miss"])
        self.assertEqual(b["exact_miss"], 0)
        self.assertEqual(c["exact_miss"], 0)
        raw = Analysis(w.x, w.p)
        x = hidden(w, "donor")
        m = (w.x[cycle(w)] >= 0).sum(1) * 2 >= len(w.p)
        expected = 0
        for i, j in chunks(w, "donor"):
            expected += (
                raw.label.complete(i, j) & m[:, None] & (x[:, i] == 1) & (x[:, j] == 1)
            ).sum()
            q = raw.evidence(i, j)[0]
            use = raw.label.direct(i, j)
            ok, g, _ = visible.restricted(q, use)
            full = bounds(q)
            np.testing.assert_array_equal(g["parent_min"], full["parent_min"][ok])
            self.assertTrue((g["parent_max"] <= full["parent_max"][ok]).all())
        self.assertEqual(c["reference"], expected)
