"""Make a conservative network of repeated changes in measured pair associations."""

import argparse
import csv
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb
from pathlib import Path
import sys
from xml.etree import ElementTree as ET

import numpy as np
from conditional import condition, repeated

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "whole"))
import panel  # noqa: E402

GROUPS = ("first_WT", "first_alt", "second_WT", "second_alt")
CELL_FIELDS = [f"{g}_{x}" for g in GROUPS for x in ("oo", "oP", "Po", "PP")]
SITE_FIELDS = ["window", "version", "position", "eligibility", *GROUPS]
PAIR_FIELDS = [
    "window",
    "version",
    "left",
    "right",
    "status",
    "p",
    "best_possible_p",
    *CELL_FIELDS,
]
NS = "http://graphml.graphdrawing.org/xmlns"


def synthetic(n):
    """A flip from opposite calls to matching ones with no frequency difference."""
    return {
        "windows": [
            {
                "name": "synthetic",
                "samples": {
                    "WT": {"dna": "GCTA" * 5, "observed": ["0101?", "1001?"] * n},
                    "change": {
                        "dna": "GCTA" * 4 + "ACTA",
                        "observed": ["0001", "1101"] * n,
                    },
                },
            }
        ]
    }


def inputs(first, second):
    """Use the existing Atlas loader. A restored unknown column still counts as a site."""
    panel.check(
        first != second,
        "The two input panels are identical. Use separate observed libraries.",
    )
    a, b = [{w.name: w for w in panel.from_json(doc)} for doc in (first, second)]
    panel.check(a.keys() == b.keys(), "Different regions between libraries")
    for key, w in a.items():
        z = b[key]
        panel.check(
            w.samples.keys() == z.samples.keys() and len(w.samples) > 1,
            "Require WT and the same versions in both inputs",
        )
        panel.check((w.lo, w.hi) == (z.lo, z.hi), "Intervals differ")
        for name, s in w.samples.items():
            panel.check(s.dna == z.samples[name].dna, "Different DNA across libraries")
            panel.check(
                len(s.observed) and len(z.samples[name].observed),
                "Each version needs observed molecules in each library",
            )
        for label, t in w.samples.items():
            if label == "WT":
                continue
            panel.check(
                t.dna != w.ref.dna, "A comparison requires two different DNA sequences"
            )
            sites = panel.common(w, t, guard=1)
            sites = sites[(sites > 0) & (sites < len(t.dna) - 1)]
            samples = (w.ref, t, z.ref, z.samples[label])
            yield (key, label), samples, sites


def observations(samples, sites):
    return [s.pick(sites) for s in samples]


def count_family(samples, sites, depth):
    """Coverage only. No protection values enter the multiple-testing denominator."""
    n = len(sites)
    if n < 2:
        return 0
    ok = np.ones((n, n), bool)
    for calls in observations(samples, sites):
        visible = (calls >= 0).astype(np.int64)
        ok &= visible.T @ visible >= depth
    return int(np.triu(ok, 1).sum())


def grid(samples, sites):
    available = set(sites)
    observed = [
        {int(x): int(n) for x, n in zip(s.sites, (s.observed >= 0).sum(axis=0))}
        for s in samples
    ]
    for j in sorted(set(observed[0]) | set(observed[1])):
        if j not in observed[0]:
            reason = "alternative_only"
        elif j not in observed[1]:
            reason = "WT_only"
        elif j in (0, len(samples[0].dna) - 1):
            reason = "missing_flank"
        elif j not in available:
            reason = "context_changed"
        else:
            reason = "common"
        yield [j, reason, *(g.get(j, "") for g in observed)]


def cells(samples, sites):
    """Obtain all four cell counts by matrix products, omitting unknowns at either end."""
    counts = []
    for row in observations(samples, sites):
        y = [(row == b).astype(np.int64) for b in range(2)]
        counts.extend(a.T @ b for a, b in product(y, repeat=2))
    for i, j in combinations(range(len(sites)), 2):
        yield int(sites[i]), int(sites[j]), [int(z[i, j]) for z in counts]


def classify(row, depth, cutoff):
    panel.check(len(row) == 16, "Four tables required")
    a, b, c, d = [tuple(row[i : i + 4]) for i in range(0, 16, 4)]
    if min(map(sum, (a, b, c, d))) < depth:
        return "low_coverage", "", ""
    x = condition(a, b)
    y = condition(c, d)
    p = repeated(x, y)
    floor = repeated(x, y, True)
    if not (x.variable and y.variable):
        label = "fixed"
    elif floor > cutoff:
        label = "insufficient_resolution"
    elif p > cutoff:
        label = "inconclusive"
    else:
        panel.check(
            x.direction == y.direction and x.direction != 0, "No consistent direction"
        )
        label = "higher_OR" if x.direction > 0 else "lower_OR"
    return label, str(p), str(floor)


def graph():
    root = ET.Element("graphml", xmlns=NS)
    for key, use in (
        ("window", "node"),
        ("version", "node"),
        ("position", "node"),
        ("eligibility", "node"),
        ("direction", "edge"),
        ("exact_p", "edge"),
    ):
        ET.SubElement(
            root,
            "key",
            {
                "id": key,
                "for": use,
                "attr.name": key,
                "attr.type": "int" if key == "position" else "string",
            },
        )
    return root, ET.SubElement(root, "graph", edgedefault="undirected")


def run(first, second, dest, depth=3):
    panel.check(type(depth) is int and depth > 0, "Minimum depth must be positive")
    comparisons = list(inputs(first, second))
    family = sum(count_family(s, g, depth) for _, s, g in comparisons)
    cutoff = Fraction(1, 20 * max(family, 1))
    root, g = graph()
    found = Counter()
    dest.mkdir(parents=True, exist_ok=False)
    with (
        panel.writing(dest / "pairs.csv.gz") as fp,
        panel.writing(dest / "sites.csv") as fs,
    ):
        links = csv.writer(fp, lineterminator="\n")
        ledger = csv.writer(fs, lineterminator="\n")
        links.writerow(PAIR_FIELDS)
        ledger.writerow(SITE_FIELDS)
        for k, (name, samples, sites) in enumerate(comparisons):

            def node(i):
                return f"w{k}_p{i}"

            for row in grid(samples, sites):
                ledger.writerow([*name, *row])
                point = ET.SubElement(g, "node", id=node(row[0]))
                for t, x in zip(SITE_FIELDS[:4], [*name, *row[:2]], strict=True):
                    ET.SubElement(point, "data", key=t).text = str(x)
            for i, j, row in cells(samples, sites):
                status, p, bound = classify(row, depth, cutoff)
                links.writerow([*name, i, j, status, p, bound, *row])
                found[status] += 1
                if status in {"higher_OR", "lower_OR"}:
                    edge = ET.SubElement(g, "edge", source=node(i), target=node(j))
                    ET.SubElement(edge, "data", key="direction").text = status
                    ET.SubElement(edge, "data", key="exact_p").text = p
    panel.check(
        sum(found.values()) == sum(comb(len(p), 2) for _, _, p in comparisons)
        and sum(found.values()) - found["low_coverage"] == family,
        "Inconsistent pair count",
    )
    ET.indent(root)
    ET.ElementTree(root).write(
        dest / "changes.graphml", encoding="utf-8", xml_declaration=True
    )
    info = {
        "comparisons": len(comparisons),
        "depth": depth,
        "eligible": family,
        "cutoff": str(cutoff) if family else None,
        "outcomes": dict(found),
        "edges": found["higher_OR"] + found["lower_OR"],
    }
    panel.dump(dest / "counts.json", info)
    return info


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--libraries", nargs=2, type=Path, metavar=("FIRST", "SECOND"))
    mode.add_argument("--demo", action="store_true", help="Artificial positive control")
    ap.add_argument(
        "--out", type=Path, required=True, help="New directory, never overwritten"
    )
    ap.add_argument(
        "--depth", type=int, default=3, help="Co-observed reads per version per library"
    )
    args = ap.parse_args()
    try:
        if args.demo:
            docs = [synthetic(10), synthetic(12)]
            print("Artificial positive control. These rows are simulated.")
        else:
            docs = [json.loads(p.read_text()) for p in args.libraries]
        counts = run(*docs, args.out, args.depth)
        print(json.dumps(counts, indent=2))
        print("An absent edge gives no proof that an association is unchanged.")
    except (ValueError, OSError, TypeError) as e:
        ap.error(str(e))
