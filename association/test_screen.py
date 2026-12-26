"""Reference comparisons for choosing one edit before calculating its later signal."""

import unittest
import numpy as np
from . import cheap, screen, concentration, dense


class Selection(unittest.TestCase):
    def test_probability_at_boundary(self):
        x = np.array([1, 3, 1, 0, 1, -np.inf])
        p = dense.selection(x, 3)
        np.testing.assert_allclose(p, [2 / 3, 1, 2 / 3, 0, 2 / 3, 0])
        np.testing.assert_equal(dense.selection(x, len(x)), np.ones(len(x)))
        np.testing.assert_equal(dense.selection(x, 1), [0, 1, 0, 0, 0, 0])
        with self.assertRaises(ValueError):
            dense.selection(x, 0)

    def test_uint(self):
        x = np.ones((64, 5), dtype=np.uint8)
        y = x.copy()
        y[:32, 0] = 0
        self.assertAlmostEqual(cheap.mae(x, y), 0.1)
        self.assertEqual(cheap.mae(x, y), cheap.mae(y, x))
        self.assertEqual(
            cheap.mae(x, y),
            screen.score(
                x, y, np.arange(5) * 70, dict(prior="1", wt_bits="17", edit_bits="4")
            )["sites"],
        )

    def test_tied(self):
        rows = [
            dict(num=i, den=20 - i, sites=int(i > 1), edit=e)
            for i, e in ((1, "z"), (4, "c"), (2, "a"))
        ]
        self.assertEqual(
            cheap.projected(rows, "sites"),
            dict(choices="a|c", ties=2, smallest=2.0, largest=4.0, num=3.0, den=17.0),
        )

    def test_all_detectors(self):
        x = np.array([[int(d) for d in f"{i:06b}"] for i in range(64)], dtype=np.uint8)
        y = x[:, ::-1]
        p = np.arange(6) * 70
        r = screen.score(x, y, p, dict(prior="", wt_bits="", edit_bits=""))
        self.assertEqual(r["sites"], 0)
        self.assertEqual(r["agreement"], 0)
        y = x.copy()
        y[:, 1] = y[:, 0]
        r = screen.score(x, y, p, dict(prior="1", wt_bits="14", edit_bits="-3"))
        self.assertEqual(r["sites"], 0)
        self.assertEqual(r["agreement"], 0.5)
        self.assertGreater(r["peak_d"], 0)
        self.assertEqual(r["loss"], 17)

    def test_roles(self):
        self.assertEqual(len(concentration.annotations()), 303)
        self.assertEqual(sum(len(g) > 1 for g in concentration.roles().values()), 4)
        self.assertEqual(sum(k["draws"] == 51392 for k in cheap.cost(100, 303)), 1)
