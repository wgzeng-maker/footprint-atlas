"""Local assay membership depends only on five neighboring bases."""

from itertools import product
import unittest
from . import inventory, design


class Selection(unittest.TestCase):
    def test_contexts(self):
        bases = inventory.ALPHABET

        def measurable(s):
            return {
                i
                for i, c in enumerate(s)
                if c == "C" and ((i and s[i - 1] == "G") or s[i + 1 : i + 2] == "G")
            }

        for word in product(bases, repeat=5):
            original = "GC" + "".join(word) + "CG"
            ref = measurable(original)
            for base in bases:
                if base == original[4]:
                    continue
                q = measurable(original[:4] + base + original[5:])
                kind = inventory.category(original, 4, base)
                self.assertEqual(
                    kind,
                    {
                        (False, False): "preserved",
                        (True, False): "adds",
                        (False, True): "loses",
                        (True, True): "both",
                    }[bool(q - ref), bool(ref - q)],
                )
                if 4 in ref:
                    self.assertTrue(ref - q)

    def test_inventory(self):
        pwm = inventory.matrices()
        self.assertEqual(len(pwm), 14)
        original = inventory.contexts()
        placements = [
            inventory.inventory(original[r["window"]], r, k, pwm)
            for r in design.load()
            for k in ("A", "B")
            if r[k]
        ]
        for r in placements:
            self.assertEqual(
                r["total"], sum(r[s] for s in ("preserved", "adds", "loses", "both"))
            )
            self.assertEqual(r["direct_kept"], 0)
            self.assertTrue(r["three_kept"] <= r["loss_kept"] <= r["preserved"])
        totals = list(inventory.summarize(placements))[-1]
        self.assertEqual((totals["matches"], totals["all_maxima_lost"]), (164, 64))
