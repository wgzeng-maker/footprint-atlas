"""Audit sensitivity by assigning each missing bit in small tables."""

from fractions import Fraction
from itertools import combinations_with_replacement, product
from random import Random
import unittest

from footprint_atlas import link_evidence as le, resolution


def contrast(cells):
    a, b, c, d = cells
    if min(a + b, c + d) == 0:
        return None
    return Fraction(d, c + d) - Fraction(b, a + b)


def brute(rows):
    allowed = [(0,), (1,), (0, 1), (2,), (3,), (2, 3), (0, 2), (1, 3), range(4)]
    cells = [rows.count(j) for j in range(9)]
    original = [cells[k] for k in (0, 1, 3, 4)]
    observed = contrast(original)
    out = set()
    changes = {}
    risks = {}
    defined = True
    for choices in product(*(allowed[j] for j in rows)):
        complete = tuple(choices.count(j) for j in range(4))
        score = contrast(complete)
        if score is None:
            defined = False
            continue
        out.add(score)
        if observed:
            ids = (1, 2) if observed > 0 else (0, 3)
            amount = sum(complete[k] - original[k] for k in ids)
            risks.setdefault(amount, []).append(score)
            if score * observed <= 0:
                changes[complete] = amount
    return cells, observed, out, changes, defined, risks


class ExactLinks(unittest.TestCase):
    def test_exhaust_completions(self):
        for m in range(6):
            for rows in combinations_with_replacement(range(9), m):
                cells, observed, out, changes, defined, risks = brute(rows)
                if observed:
                    for m0 in range(len(rows) + 1):
                        scores = [v for k, arr in risks.items() if k <= m0 for v in arr]
                        self.assertEqual(
                            le.opposed(cells, m0),
                            (min if observed > 0 else max)(scores),
                        )
                r = le.gap(cells)
                f = le.tipping(cells)
                self.assertEqual(r.total, len(rows))
                self.assertEqual(r.observed, observed)
                self.assertEqual(r.guaranteed, defined)
                self.assertEqual(
                    (r.lower, r.upper), (min(out, default=None), max(out, default=None))
                )
                self.assertEqual(f.required, min(changes.values(), default=None))
                if changes:
                    self.assertEqual(changes[f.witness], f.required)
                else:
                    self.assertIsNone(f.witness)

    def test_reporter_example(self):
        x = [61, 13, 5, 11, 17, 4, 6, 1, 28]
        r = le.gap(x)
        self.assertEqual(r.observed, Fraction(17, 28) - Fraction(13, 74))
        self.assertEqual(le.tipping(x), le.Tipping(1, 44, 42, (63, 29, 37, 17)))
        self.assertLess(r.lower, 0)
        self.assertGreater(r.upper, Fraction(2, 3))

    def test_conditioning_at_fixed_margins(self):
        g = Random(1823)
        for _ in range(250):
            a, b = [
                [[g.randrange(60) for _ in range(4)] for _ in range(2)]
                for _ in range(2)
            ]
            laws = []
            for x, y in zip(a, reversed(b), strict=True):
                law = resolution.law(x, y)
                self.assertEqual(le.pair_law(x, y), law)
                laws.append(law)
            pair = le.crossed(a, b)
            score = min(max(z.tail(k) for z in laws) for k in (-1, 1))
            self.assertEqual(pair.tail(), score)
            self.assertEqual(pair.tail(), max(z.tail(pair.sign) for z in laws))
            self.assertEqual(
                pair.budget(), min(max(z.endpoint(k) for z in laws) for k in (-1, 1))
            )
            for n in (1, 10, 20, 599):
                self.assertEqual(pair.passes(n), score <= Fraction(1, 40 * n))
                self.assertEqual(pair.possible(n), pair.budget() <= Fraction(1, 40 * n))

    def test_validation(self):
        for fn in (le.gap, le.tipping):
            for x in ([], [-1] * 9, [True] * 9, [0] * 8):
                with self.assertRaises(ValueError):
                    fn(x)
        with self.assertRaises(ValueError):
            le.pair_law([0] * 3, [0] * 4)


if __name__ == "__main__":
    unittest.main()
