"""Compare the terminal's exact fractions with the array implementation and export."""

import unittest

import numpy as np

from footprint_atlas import pair_limits as calc, pair_evidence as text


def ledger(c):
    return [
        int(c[i, j])
        for i, j in [
            (0, 0),
            (0, 1),
            (1, 0),
            (1, 1),
            (0, 2),
            (1, 2),
            (2, 0),
            (2, 1),
            (2, 2),
        ]
    ]


class PairEvidence(unittest.TestCase):
    def test_two_implementations(self):
        rng = np.random.default_rng(6576)
        a, b = rng.integers(0, 6, (2, 450, 3, 3))
        a[0, 1] = 0
        b[1, :, 1] = 0
        rows = calc.changes(a, b)
        reverse = calc.changes(a.swapaxes(1, 2), b.swapaxes(1, 2))
        for i in range(len(a)):
            v = text.payload(ledger(a[i]), ledger(b[i]))
            for j, kind in enumerate(text.EVENTS):
                for p, label in enumerate(text.STAGES):
                    h = getattr(rows[label], kind) if j != 2 else reverse[label].within
                    if np.isnan(h.low[i]):
                        self.assertIsNone(v[j][p])
                    else:
                        self.assertAlmostEqual(v[j][p][0], h.low[i])
                        self.assertAlmostEqual(v[j][p][1], h.high[i])

    def test_screen(self):
        rng = np.random.default_rng(9)
        a, b = rng.integers(0, 32, (2, 320, 3, 3))
        a[:130, :, 2] = a[:130, 2, :] = 0
        b[:130, :, 2] = b[:130, 2, :] = 0
        a[:7, 1] = 0
        lines = []
        for k, (x, y) in enumerate(zip(a, b, strict=True)):
            u, v = ledger(x), ledger(y)
            lines.append([1, 2 + k, *u[:4], *v[:4], *([0] * 6), *u[4:], *v[4:]])
        table = np.array(lines)
        overview, picks = calc.overview(table, 10)
        expected = [
            dict.fromkeys((*text.STAGES, "uncertain", "few", "below"), 0)
            for _ in range(4)
        ]
        for x, y in zip(a, b, strict=True):
            values = text.compare(ledger(x), ledger(y))
            for j, row in enumerate(values):

                def support(m):
                    if j == 1:
                        return m[1, :2].sum()
                    if j == 2:
                        return m[:2, 1].sum()
                    return m[:2, :2].sum()

                if min(support(x), support(y)) < 5:
                    flag = "few"
                else:
                    for name, (lo, hi) in zip(text.STAGES, row, strict=True):
                        if 10 * max(lo, -hi) >= 1:
                            flag = name
                            break
                    else:
                        flag = "below" if 10 * max(hi, -lo) < 1 else "uncertain"
                expected[j][flag] += 1
        for e, r in zip(expected, overview, strict=True):
            self.assertEqual(sum(e.values()), len(a))
            self.assertEqual(e, {k: r[k] for k in e})
        self.assertTrue(picks)
        self.assertEqual(
            set(row["right"] for row in overview if row["right"]),
            {k + 2 for k in picks},
        )

    def test_invalid(self):
        for v in ([1], [-1] * 9, [0] * 9):
            with self.assertRaises(ValueError):
                text.ranges(v)
