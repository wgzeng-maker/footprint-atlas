"""Check the independent-assay accounting without downloading any data."""

import gzip
import shutil
import struct
import subprocess
import tempfile
import unittest
from types import SimpleNamespace
from pathlib import Path
import numpy as np
from source import HERE, lift
from reads import observe
from genome import feed, decode
from orthogonal.run import counts, weighted_corr, correlation, summarize, read, RESULTS


class External(unittest.TestCase):
    def test_primary(self):
        # First two ends collapse, next two conflict. Check both cut boundaries.
        rows = [
            (6, 0, 0, 25),
            (6, 0, 0, 25),
            (7, 0, 0, 10),
            (7, 0, 1, 12),
            (5, 0, 1, 30),
            (13, 1, 1, 1),
            (14, 1, 0, 4),
            (12, 1, 1, 30),
        ]

        def test(mode):
            return counts(rows, 20, [5, 6, 7, 13, 14], mode)

        self.assertEqual(
            test("primary"),
            dict(
                exact=8,
                buffer=6,
                unique=5,
                mapq=5,
                conflicts=1,
                conflict_reads=2,
                duplicates=1,
                wt=1,
                alt=1,
            ),
        )
        self.assertEqual(test("no_cut")["wt"], 2)
        self.assertEqual(test("no_cut")["alt"], 2)
        self.assertEqual(test("no_unique")["alt"], 2)
        self.assertEqual(test("uncollapsed")["wt"], 3)
        self.assertEqual(test("uncollapsed")["alt"], 2)
        self.assertEqual(test("mapq20")["alt"], 0)

    def test_filter_exact_versions(self):
        # Made-up local inputs with a single difference.
        a = "A" * 71
        b = "A" * 35 + "C" + "A" * 35

        def trial(dna, **options):
            obj = dict(
                flag=0,
                reference_name="test",
                reference_start=20,
                mapping_quality=1,
                cigartuples=[(0, 20)],
                query_sequence=dna[20:40],
                is_reverse=True,
                query_qualities=[23] * 20,
            )
            obj.update(options)
            return SimpleNamespace(**obj)

        rows = [
            trial(a),
            trial(b),
            trial(a, flag=0x100),
            trial(b, flag=0x400),
            trial(a, flag=1),
            trial(a, mapping_quality=0),
            trial(b, query_qualities=[19] * 20),
            trial(a, cigartuples=[(0, 19)]),
            trial("G" * 71),
            trial(b, reference_name="other"),
        ]
        self.assertEqual(
            observe(rows, ("test", 35, a, b), "Duke"),
            dict(raw=10, matched=[[15, 1, 0, 1], [15, 1, 1, 1]]),
        )

    def test_chains(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "test.gz"
            with gzip.open(path, "wt") as f:
                f.write(
                    "chain 5 test 500 + 10 165 other 350 + 20 175 1\n80 4 4\n71\n\n"
                )
                f.write("chain 2 test 500 + 10 81 other 350 + 30 101 2\n71\n")
                f.write("chain 1 rev 500 + 0 71 rc 350 - 110 181 3\n71\n")
            points = {
                "amb": ("test", 45),
                "left": ("test", 46),
                "gap": ("test", 70),
                "right": ("test", 129),
                "rev": ("rev", 35),
            }
            self.assertEqual(
                lift(path, points),
                {
                    "left": ("other", 56, "+"),
                    "right": ("other", 139, "+"),
                    "rev": ("rc", 204, "-"),
                },
            )

    def test_decode(self):
        blob = struct.pack("<8I", 7, 1, 2, 2, 1, 4, 2, 0) + bytes(
            [0b00011011, 0b11100100]
        )
        self.assertEqual(decode(blob, 0).tobytes(), b"TCNNGAC")

    def test_correlation(self):
        x = [0.1, 0.15, 0.5, 0.6, 0.6]
        y = [0.45, 0.05, 0.33, 0.14, 0.0]
        z = [
            dict(chromosome=str(i % 3), protection=a, alt_fraction=b)
            for i, (a, b) in enumerate(zip(x, y))
        ]
        out = correlation(z, ["0", "1", "2"])
        self.assertAlmostEqual(float(out["r"]), np.corrcoef(x, y)[0, 1], 8)
        self.assertTrue(np.isnan(weighted_corr([5, 1, 1, 0.2, 0.2, 0.2])))
        self.assertEqual(correlation([], ["1"])["r"], "")

    def test_accounting(self):
        rows = read(RESULTS / "exclusions.csv")
        self.assertEqual(len(rows), 7 * 236 * 5)
        self.assertEqual(sum(x["focal_covered"] for x in summarize(rows)["counts"]), 0)
        with self.assertRaises(ValueError):
            summarize(rows[1:])
        with self.assertRaises(ValueError):
            summarize(rows + [rows[-1]])
        rows[0]["wt"] = "12345"
        with self.assertRaises(ValueError):
            summarize(rows)

    @unittest.skipUnless(
        shutil.which("c++"), "Needs a C++17 compiler for the optional genome check"
    )
    def test_counter_against_exhaustive_both_strands(self):
        ref = "ACTGGATTCTCACCTCGTGAGGTCCCTTAATGTGAGCTGGACAA"
        refs = [ref, "N" * 9 + ref[11:] + "TCATG" + ref[:20], "A" * 10 + "T" * 10]
        queries = [
            ref[:20],
            ref[1:21],
            ref[5:41],
            ref[2:38],
            "A" * 10 + "T" * 10,
            "A" * 36,
        ]
        for seq in queries[:4]:
            for i in range(len(seq)):
                queries.append(seq[:i] + ("A" if seq[i] != "A" else "C") + seq[i + 1 :])

        def rev(s):
            return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

        queries.extend([rev(q) for q in queries])

        def direct(s):
            matches = 0
            for r in refs:
                for i in range(len(r) - len(s) + 1):
                    w = r[i : i + len(s)]
                    if "N" not in w:
                        for q in (s, rev(s)):
                            matches += sum(a != b for a, b in zip(q, w)) <= 1
            return min(matches, 2)

        with tempfile.TemporaryDirectory() as td:
            exe = Path(td) / "unique"
            subprocess.run(
                ["c++", "-std=c++17", "-O2", str(HERE / "unique.cpp"), "-o", str(exe)],
                check=True,
            )
            candidates = dict(enumerate(queries))
            self.assertEqual(
                feed(exe, candidates, [x.encode() for x in refs]),
                {k: direct(v) for k, v in candidates.items()},
            )


if __name__ == "__main__":
    unittest.main()
