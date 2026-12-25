import csv
from itertools import combinations_with_replacement, product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import xml.etree.ElementTree as ET

import numpy as np

import beyond
import compare
import verify_patterns as ref


def histogram(words):
    return tuple(words.count(k) for k in range(16))


class AlternativeTests(unittest.TestCase):
    def test_all_labelings(self):
        # Exhaustive joint tables, including all permutations, for four rows.
        counts = {}
        for words in combinations_with_replacement(range(16), 4):
            hist = histogram(words)
            signature = ref.project(hist)
            counts.setdefault(signature, set()).add(hist)
        for group in counts.values():
            h = next(iter(group))
            self.assertEqual(set(beyond.alternatives(h)), group)
            self.assertEqual(set(ref.enumerate_histograms(h)), group)
        self.assertTrue(any(len(g) > 1 for g in counts.values()))

    def test_multiplicity_is_label_count(self):
        h = histogram([0, 3, 5, 6])
        goal = ref.project(h)
        a = b = 0
        for word in product(range(8), repeat=4):
            if ref.project(histogram(word)) == goal:
                a += 1
                b += all(
                    i.bit_count() == j.bit_count()
                    for i, j in zip(word, [0, 3, 5, 6], strict=True)
                )
        base, extra = beyond.score(h, np.ones(16))
        self.assertEqual(base[1], a)
        self.assertEqual(extra[1], b)

    def test_loss_of_parity(self):
        nums = np.arange(16)
        h = histogram([int(i) for i in nums if int(i).bit_count() % 2 == 0])
        p = np.array([1 + 0.87 * (-1) ** i.bit_count() for i in range(16)])
        base, extra = beyond.score(h, p)
        self.assertGreater(base[-1][0], 1)
        self.assertAlmostEqual(extra[-1][0], 0)

    def test_identical_pair_counts_different_triples(self):
        a = histogram([4, 3, 10, 13])
        b = histogram([2, 5, 12, 11])
        self.assertEqual(ref.total(a), ref.total(b))
        self.assertEqual(ref.project(a), ref.project(b))
        x = np.random.default_rng(66).normal(size=(4, 4))
        w = np.array(
            [
                prod(
                    np.exp(x[i, j])
                    for i, j in product(range(4), repeat=2)
                    if k & (1 << i) and k & (1 << j)
                )
                for k in range(16)
            ]
        )
        triple = np.array([4 if (k & 13) == 13 else 1 for k in range(16)])
        for _, _, _, scores in beyond.score(a, np.stack([w, triple])):
            self.assertAlmostEqual(scores[0], 0)
            self.assertGreater(scores[1], 0)

    def test_example_checks(self):
        positions, (a, b) = ref.example()
        self.assertEqual(positions, [-55, -37, -7, 36])
        self.assertEqual(ref.project(histogram(a)), ref.project(histogram(b)))
        self.assertNotEqual(a, b)


class ExportTests(unittest.TestCase):
    def test_graph_and_summary(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "panel"
            first, second = compare.synthetic(10), compare.synthetic(12)
            summary = compare.run(first, second, path)
            self.assertEqual((summary["eligible"], summary["edges"]), (6, 1))
            graph = ET.parse(path / "changes.graphml")
            ns = "{" + compare.NS + "}"
            self.assertEqual(len(graph.findall(".//" + ns + "node")), 5)
            (link,) = graph.findall(".//" + ns + "edge")
            self.assertEqual(link.get("source"), "w0_p1")
            self.assertEqual(link.get("target"), "w0_p5")
            with (path / "sites.csv").open() as f:
                self.assertEqual(list(csv.DictReader(f))[-1]["eligibility"], "WT_only")
            with self.assertRaises(FileExistsError):
                compare.run(first, second, path)

    def test_no_invented_negatives(self):
        a, b = compare.synthetic(3), compare.synthetic(4)
        for doc, n in [(a, 6), (b, 8)]:
            doc["windows"][0]["samples"]["change"]["observed"] = ["????"] * n
        with TemporaryDirectory() as folder:
            info = compare.run(a, b, Path(folder) / "new")
            self.assertEqual(info["edges"], 0)
            self.assertIsNone(info["cutoff"])
            self.assertEqual(info["outcomes"], {"low_coverage": 6})

    def test_all_versions_in_family(self):
        a, b = compare.synthetic(5), compare.synthetic(6)
        for doc, n in [(a, 5), (b, 6)]:
            ss = doc["windows"][0]["samples"]
            ss["second"] = {
                "dna": "GCGA" + "GCTA" * 4,
                "observed": ["10101", "01010"] * n,
            }
        with TemporaryDirectory() as folder:
            info = compare.run(a, b, Path(folder) / "new")
            # WT position 17 is present but never observed. Only three
            # of the six candidate pairs in the second comparison qualify.
            self.assertEqual(info["eligible"], 9)
            self.assertEqual(info["cutoff"], "1/180")
            self.assertEqual(info["outcomes"]["low_coverage"], 3)
            for doc in (a, b):
                sample = doc["windows"][0]["samples"]["WT"]
                sample["observed"] = [r.replace("?", "1") for r in sample["observed"]]
            full = compare.run(a, b, Path(folder) / "with_17")
            self.assertEqual(full["eligible"], 12)
            self.assertEqual(full["cutoff"], "1/240")

    def test_invalid_inputs(self):
        a, b = compare.synthetic(3), compare.synthetic(5)
        with self.assertRaises(ValueError):
            list(compare.inputs(a, a))
        s = b["windows"][0]["samples"]["WT"]
        s["model"] = s.pop("observed")
        with self.assertRaises(ValueError):
            list(compare.inputs(a, b))
        with self.assertRaises(ValueError):
            list(compare.inputs(a, {"windows": []}))
