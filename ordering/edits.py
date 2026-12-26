"""Search the archived predictions with the four definitions fixed in EDITS.md."""

import argparse
from collections import defaultdict
import csv
from fractions import Fraction
import gzip
from statistics import mean

from activation.extract import require
from activation.tables import encode, table
from footprint_atlas import annotation as ann, data, shapes
from .reporters import RESULTS

FILE = RESULTS / "labels.csv.gz"
SIZE = 742


def info(rows):
    """Averaging over edits and equal-window weighting answer different questions."""
    groups = defaultdict(list)
    for row in rows:
        groups[row["window"]].append(row)
    yes, no, unknown = [
        sum(r["original_" + k] for r in rows) for k in ("yes", "no", "unknown")
    ]
    return dict(
        edits=len(rows),
        windows=len(groups),
        repeated=sum(r["repeated"] for r in rows),
        passed=sum(r["passed"] for r in rows),
        positive=sum(r["low"] > 0 for r in rows),
        stable=sum(r["low"] >= 0.05 for r in rows),
        discovery=mean(r["early"] for r in rows),
        later=mean(r["later"] for r in rows),
        weighted=mean(mean(r["later"] for r in block) for block in groups.values()),
        width=mean(r["high"] - r["low"] for r in rows),
        no_measurement=sum(
            (r["original_yes"] + r["original_no"] + r["original_unknown"]) == 0
            for r in rows
        ),
        unknown_rate=unknown / (yes + no + unknown),
        never=sum(not r["clauses"] and not r["threshold"] for r in rows),
    )


def calculate():
    labels = []
    both = []
    for i, w in enumerate(sorted(data.files("archive"), key=lambda w: w.name), 1):
        grid = shapes.prepare(w)
        m = ann.measured(grid.original)
        for v, k in enumerate(grid.tags[1:], 1):
            case = dict(window=w.name, edit=w.key(k), positions=len(grid.sites))
            choices = ann.choose(grid, v, m)
            for choice in choices:
                labels.append(dict(**case, **choice.record(SIZE)))
            for family in ann.FAMILIES:
                two = [r for r in choices if r.family == family]
                require(len(two) == 2, "Opposing labels required")
                weakest = min(min(q.changes[1:]) for q in two) / 64
                early = min(r.changes[0] for r in two) / 64
                threshold = max(r.tail for r in two)
                repeated = min(weakest, early) >= 0.05
                both.append(
                    dict(
                        **case,
                        family=family,
                        early=early,
                        weakest=weakest,
                        tail=format(float(threshold), ".12g"),
                        repeated=int(repeated),
                        passed=int(
                            repeated
                            and threshold <= Fraction(1, 20 * len(ann.FAMILIES) * SIZE)
                        ),
                        floor=min(r.low for r in two) / 128,
                    )
                )
        if i % 20 == 0:
            print(i, "regions", flush=True)
    summary = []
    require(len(both) == 4 * SIZE and len(labels) == 8 * SIZE, "Missing edit scores")
    for family in ann.FAMILIES:
        for direction in ann.SIGNS:
            rows = [
                r
                for r in labels
                if (r["family"], r["direction"]) == (family, direction)
            ]
            summary.append(dict(family=family, direction=direction, **info(rows)))
    return labels, both, summary


def read():
    with gzip.open(FILE, "rt", encoding="ascii", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    opts = p.parse_args()
    labels, both, summary = calculate()
    text = encode(labels).encode("ascii")
    if opts.write:
        FILE.write_bytes(gzip.compress(text, mtime=0))
    require(gzip.decompress(FILE.read_bytes()) == text, "Edit annotations changed")
    table("opposing", both, opts.write, RESULTS)
    table("families", summary, opts.write, RESULTS)
    print(encode(summary))
    for family in ann.FAMILIES:
        subset = [r for r in both if r["family"] == family]
        print(
            family,
            "both repeated",
            sum(r["repeated"] for r in subset),
            "passed",
            sum(r["passed"] for r in subset),
            "tie positive",
            sum(r["floor"] > 0 for r in subset),
        )


if __name__ == "__main__":
    main()
