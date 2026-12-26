"""Run the frozen all-triples search across the 742 archived mouse substitutions."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
from footprint_atlas import data, shapes, triple_scan as scan
from footprint_atlas.core import check
from activation.tables import table
from . import change_panel as cp
from .panel import ROOT
from .study import RESULTS


def run():
    src = ROOT / "support" / "provenance" / "recount.csv"
    check(
        sha256(src.read_bytes()).hexdigest()
        == "aac43e856dcde48ba5bdb21de8454ee30bf9e7166e1a6360e0c4ce718d65e7cf",
        "Wrong panel",
    )
    with src.open(encoding="ascii", newline="") as f:
        chrom = {r["window"]: r["region"].split(":")[0] for r in csv.DictReader(f)}
    items = []
    selected = []
    for i, w in enumerate(sorted(data.files("archive"), key=lambda w: w.name), 1):
        grid = shapes.prepare(w)
        calc = cp.Panel()
        picks = scan.select(grid, scan.choices(w, grid), 50, calc)
        items.extend(calc.collect(w.name, chrom[w.name]))
        for row in scan.rows(w, grid, picks, 50):
            selected.append(cp.flat(row, 0.05 / 742))
        if i % 10 == 0:
            print(
                i,
                "windows,",
                sum(r["triples"] for r in selected),
                "edit and triple combinations",
                flush=True,
            )
    inventory = Counter(r["band"] for r in selected)
    check(
        inventory == dict(spaced=742, nearby=742) and len(items) == 440,
        "Wrong inventory",
    )
    check(sum(r["triples"] for r in selected) == 81376368, "Triple count differs")
    windows, slopes = cp.evaluate(items)
    return dict(
        links=selected,
        nominations=list(cp.selections(selected)),
        change_windows=windows,
        change_slopes=slopes,
        changes=list(cp.summaries(windows)),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    results = run()
    for stem, rows in results.items():
        table(stem, rows, args.write, RESULTS)
    for r in results["nominations"]:
        if r["band"] == "spaced":
            print(
                r["panel"],
                r["repeat"],
                "of",
                r["selected"],
                "repeated.",
                r["attainable"],
                "attainable.",
                r["passed"],
                "passed.",
            )
    for x in results["changes"]:
        if x["band"] == "spaced" and x["add"] in ("direction", "full"):
            print(
                x["panel"],
                x["view"],
                x["base"],
                x["add"],
                f"{x['gain']:+.7f} ({x['low']:+.7f} to {x['high']:+.7f})",
            )


if __name__ == "__main__":
    main()
