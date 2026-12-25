"""Check seed separation, archive alignment, support and ranking controls."""

from itertools import permutations
import unittest
import numpy as np
import scan


class VariantTests(unittest.TestCase):
    def test_two_factors_never_come_from_same_block(self):
        a = np.random.default_rng(4).normal(size=(5, 4, 9))
        b = np.random.default_rng(9).random((5, 4))
        expected = np.mean(
            [a[i] * b[j, :, None] for i, j in permutations(range(5), 2)], axis=0
        )
        np.testing.assert_allclose(scan.distinct(a, b), expected, atol=1e-12)

    def test_mixture_change_gives_zero_within(self):
        a = np.tile([0] * 4 + [3] * 12, 4)
        b = np.tile([0] * 12 + [3] * 4, 4)
        x = np.repeat((a == 3)[:, None], 5, axis=1)
        y = np.repeat((b == 3)[:, None], 5, axis=1)
        p = np.ones(5, bool)
        z = scan.split_score(x, y, a, b, p, p)
        self.assertEqual(z, dict(profile=0.25, pattern=0.5, within=0.0))

    def test_redistribution_hidden_in_site_averages(self):
        a = np.tile([0, 3], 32)
        x = (a == 3)[:, None].astype(int)
        y = 1 - x
        p = np.ones(1, bool)
        z = scan.split_score(x, y, a, a, p, p)
        self.assertEqual(z, dict(profile=0.0, pattern=0.0, within=0.125))

    def test_all_variants_share_one_mask(self):
        p = np.arange(900, 1110)
        records = ["WT", "T925A", "C1043G+G1046C"]
        meta, (left, right, outer, keep) = scan.grid(p, records, 64, 5)
        self.assertEqual(meta["center"], 985)
        np.testing.assert_equal(keep, left | right | outer)
        self.assertFalse(keep[p == 920][0])
        self.assertTrue(keep[p == 931][0])
        self.assertTrue(right[p == 985][0])
        self.assertFalse(left[p == 985][0])

    def test_no_evaluation_leak_and_no_double_winner(self):
        def row(name, a, z):
            return dict(
                window="R99",
                version=name,
                status="usable",
                changes=name.count("+") + 1,
                screen_profile=a,
                screen_within=a,
                screen_pattern=a,
                check_pattern=z,
                check_within=z,
            )

        values = [row("A", 1, -1), row("B", 1, 2), row("A+B", 100, 100)]
        for v in scan.select(values):
            self.assertEqual(v["choices"], 2)
            self.assertEqual(v["selected"], "A")
            self.assertEqual(v["later_choice"], "B")
            self.assertAlmostEqual(v["average"], 0.5)

    def test_no_missing_site_as_negative(self):
        p = np.arange(0, 100, 10)
        m, t = scan.grid(p, ["WT", "A70T"], 5, 5)
        x = np.zeros((192, len(p)), int)
        r, c = scan.compare("W00", "A70T", x, x, m, t, 50)
        self.assertEqual(r["status"], "unresolved")
        self.assertEqual(len(c), 0)
        self.assertNotIn("check_within", r)

    def test_reversing_versions_preserves_scores(self):
        p = np.arange(512, 1536, 10)
        m, t = scan.grid(p, ["WT", "A1000G"], 192, 5)
        rng = np.random.default_rng(7)
        x, y = rng.integers(0, 2, (2, 192, len(p)))
        a, _ = scan.compare("R00", "A1000G", x, y, m, t, 50)
        b, _ = scan.compare("R00", "A1000G", y, x, m, t, 50)
        for col in scan.SIGNALS:
            self.assertAlmostEqual(a["check_" + col], b["check_" + col])
        self.assertAlmostEqual(a["difference"], -b["difference"])
