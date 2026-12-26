"""Independent checks of response certificates and the public aggregate command."""

from contextlib import redirect_stdout, redirect_stderr
from importlib.util import find_spec
from io import StringIO
from itertools import product
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from numpy.testing import assert_allclose

from footprint_atlas import cli, response


class Certificate(unittest.TestCase):
    def test_all_extreme_responses(self):
        rng = np.random.default_rng(13)
        for patterns in (2, 5, 8):
            p = rng.dirichlet(np.ones(patterns), size=6)
            y = rng.random(6)
            c = rng.normal(size=6)
            c /= abs(c).sum()
            r = response.witness(p, y, c)
            maximum = max(c @ (p @ v) for v in product([0.0, 1.0], repeat=patterns))
            self.assertAlmostEqual(maximum, r["largest_pattern_contrast"])
            self.assertAlmostEqual(c @ y - maximum, r["signed_lower"])

    def test_effect_of_unusable_weights(self):
        for c in ([1, 1], [np.nan, 0], [], [1.2, 0.0]):
            with self.assertRaises(ValueError):
                response.witness(np.eye(2), [0, 1], c)

    def test_input_validation(self):
        for p, y in (
            ([0, 1], [0, 1]),
            ([[1.0], [0.5]], [0, 0]),
            ([[1], [1]], [0, np.nan]),
            ([[1, 0], [1, 0]], [0.1, 0.7, 0.9]),
            ([[0.5, 0.5], [-0.2, 1.2]], [0, 1]),
        ):
            with self.assertRaises(ValueError):
                response.validate(p, y)

    def test_csv_rejects_malformed_tables(self):
        for text in (
            "a,b,c\n1,0,1\n2,0,1",
            "sample,mean,a,a\n1,0,1,1\n2,0,1,1",
            "sample,mean,a\n1,0,1\n1,1,2",
            "sample,mean,a\n1,1.1,2\n2,0,1",
            "sample,mean,a\n1,0,-1\n2,0,1",
            "sample,mean,a\n1,0,1\n2,0,0",
            "sample,mean,a\n1,0,1\n2,0,1,3",
            "sample,mean,a\n1,nan,1\n2,0,1",
            'sample,mean,a\n"one,0,1\n2,0,1',
            "sample,mean,a\n,0,1\n2,0,1",
        ):
            with self.assertRaises(ValueError):
                response.read(StringIO(text))


@unittest.skipUnless(find_spec("scipy"), "Optional fixed-response solver")
class Solve(unittest.TestCase):
    def test_known_bound_and_identical_rows(self):
        p = np.array([[0.25, 0.75, 0.0]] * 3)
        gap, c = response.solve(p, [0.1, 0.9, 0.33])
        self.assertAlmostEqual(gap, 0.4)
        assert_allclose(c, [-0.5, 0.5, 0.0])
        self.assertAlmostEqual(
            response.witness(p, [0.7, 0.1, 0.5], c)["signed_lower"], -0.3
        )

    def test_compatible_changes_and_new_replicate(self):
        p = np.eye(2)
        assert_allclose(response.solve(p, [0.5, 0.25])[1], 0.0)
        train = StringIO("sample,mean,a,b\none,.1,25,75\ntwo,.9,25,75\n")
        held = StringIO("sample,mean,b,a\ntwo,.8,30,70\none,.4,30,70\n")
        row = response.from_tables(train, held)
        self.assertAlmostEqual(row["held"]["signed_lower"], 0.2)
        train.seek(0)
        with self.assertRaises(ValueError):
            response.from_tables(
                train, StringIO("sample,mean,a,b\none,1,5,5\ndiff,0,9,1\n")
            )

    def test_analytic_positive_bound(self):
        # A .2 shift in the unique pattern can explain only some of a .6 shift.
        p = [[0.6, 0.4], [0.4, 0.6]]
        self.assertAlmostEqual(response.solve(p, [0.2, 0.8])[0], 0.2)
        assert_allclose(response.solve([[0.5, 0.5], [0.5, 0.5]], [0.2, 0.8])[0], 0.3)

    def test_three_individually_compatible_pairs_can_conflict(self):
        p = np.array([[1.0, 0.0], [0.0, 1.0], [0.5, 0.5]])
        y = np.array([0.4, 0.4, 0.65])
        for pair in ([0, 1], [0, 2], [1, 2]):
            self.assertAlmostEqual(response.solve(p[pair], y[pair])[0], 0)
        self.assertAlmostEqual(response.solve(p, y)[0], 0.125)

    def test_only_valid_lower_bounds_survive_random_refits(self):
        rng = np.random.default_rng(8)
        for _ in range(15):
            p = rng.dirichlet(np.ones(5), size=6)
            y = rng.random(6)
            z, c = response.solve(p, y)
            self.assertAlmostEqual(
                response.witness(p, y, c)["signed_lower"], z, places=7
            )
            q = rng.dirichlet(np.ones(5), size=6)
            u = rng.random(6)
            target, _ = response.solve(q, u)
            self.assertLessEqual(
                response.witness(q, u, c)["signed_lower"], target + 1e-8
            )

    def test_cli_uses_distinct_populations(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "a.csv"
            dst = Path(tmp) / "b.csv"
            src.write_text("sample,mean,k\nA,0.2,30\nB,0.8,10\n", encoding="ascii")
            dst.write_text("sample,mean,k\nB,0.75,5\nA,0.5,2\n", encoding="ascii")
            stream = StringIO()
            with redirect_stdout(stream):
                cli.main(["response", str(src), "--held", str(dst), "--json"])
            out = json.loads(stream.getvalue())
            self.assertAlmostEqual(out["minimum_error"], 0.3)
            self.assertAlmostEqual(out["held"]["signed_lower"], 0.125)
            with redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                cli.main(["response", str(src), "--held", str(Path(tmp) / "unknown")])


if __name__ == "__main__":
    unittest.main()
