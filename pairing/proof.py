"""Reconstruct the strain result from the wider site grid and certify power.

This script can run with plain Python. It does not import the floating-point
convolution or the recursive enumerator used for the initial analysis.
"""

import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
import gzip
from math import prod
from pathlib import Path
from activation.tables import table
from . import envelope as e

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "visibility" / "inputs"
OUT = ROOT / "pairing" / "results"


def read(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def data():
    columns = defaultdict(list)
    positions = defaultdict(list)
    for r in read(FOLDER / "dual_sites.csv.gz"):
        k = int(r["locus"])
        if r["core"] == "1":
            e.require(r["B6"] == r["CAST"], "Context mismatch")
            columns[k].append(len(positions[k]))
        positions[k].append(r["offset"])
    hist = defaultdict(Counter)
    for r in read(FOLDER / "dual_fragments.csv.gz"):
        k = int(r["locus"])
        word = "".join(r["calls"][j] for j in columns[k])
        if set(word) <= set("oP"):
            index = sum((v == "P") * (8 >> j) for j, v in enumerate(word))
            for rule in ("primary", "strict") if r["tight"] == "1" else ("primary",):
                hist[k, r["library"], r["version"], rule][index] += 1
    weights = {}
    for r in read(FOLDER / "pilot.csv.gz"):
        k = int(r["locus"])
        e.require(
            r["offsets"].split("|") == [positions[k][j] for j in columns[k]],
            "Different prediction grid",
        )
        p = [Decimal(r[f"p{j:04b}"]) for j in range(16)]
        digits = -min(x.as_tuple().exponent for x in p)
        e.require(0 < digits < 26 and min(p) > 0, "Unexpected input precision")
        weights[k, r["version"]] = tuple(int(t.scaleb(digits)) for t in p)
    e.require(len(columns) == 66 and len(weights) == 132, "Panel size")
    return columns, hist, weights


def certificate(envelope, quantity):
    a, b = e.power(envelope)
    start = envelope.first
    # Each log likelihood ratio relative to the observed one is enclosed
    # between its integer index and the next. Thus a sum of indices >=0
    # always reaches the observed value. The upper pmf gives a lower bound
    # by subtracting the complementary probability.
    tail_low = max(
        0, e.UNIT - sum(m for j, m in enumerate(envelope.ordinary_null, start) if j < 0)
    )
    tail_high = min(
        e.UNIT,
        sum(
            m for j, m in enumerate(envelope.ordinary_null, start) if j + quantity >= 0
        ),
    )
    return dict(
        grid=envelope.base,
        bins=envelope.size,
        units=e.UNIT,
        lower=a,
        upper=b,
        tail_lower=tail_low,
        tail_upper=tail_high,
    )


def distributions(inputs, selection, mode, base, records):
    ids, hist, weights = inputs
    libs = ("CIII", "CIV") if selection == "additional" else ("CII", "CI")
    all_grids = []
    counts = []
    for lib in libs:
        pieces = []
        for k in sorted(ids):
            old = records[selection, mode, lib, str(k)]
            rule = "strict" if selection == "strict" else "primary"
            samples = [hist[k, lib, t, rule] for t in ("B6", "CAST")]
            a, b = [tuple(s[i] for i in range(16)) for s in samples]
            e.require(
                (sum(a), sum(b)) == (int(old["b6"]), int(old["cast"])), "Read counts"
            )
            left, right = weights[k, "B6"], weights[k, "CAST"]
            score = prod(
                u**x * v**y for u, v, x, y in zip(left, right, a, b, strict=True)
            )
            grid, values = e.grid(
                e.conditional_events(a, b, left, right, mode), score, base
            )
            for j in ("assignments", "allocations"):
                e.require(values[j] == int(old[j]), "Integer recount")
            e.require(
                abs(values["log_lr"] - float(old["log_lr"])) < 1e-9, "Allocation score"
            )
            pieces.append(grid)
        combined = e.joint(pieces)
        count = sum(z.size > 1 for z in pieces)
        all_grids.append(combined)
        counts.append(count)
        yield lib, combined, count
    yield "pooled", e.joint(all_grids), sum(counts)


def build(inputs, selection, mode, base, records):
    for lib, distribution, count in distributions(
        inputs, selection, mode, base, records
    ):
        yield lib, certificate(distribution, count)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    p = parser.parse_args()
    rows = {
        (r["selection"], r["condition"], r["library"], r["locus"]): r
        for r in read(OUT / "groups.csv")
    }
    estimate = {
        (r["selection"], r["condition"], r["library"]): r
        for r in read(OUT / "strains.csv")
    }
    inputs = data()
    report = []
    for rule, kind in dict.fromkeys((x[0], x[1]) for x in estimate):
        base = 50 if kind == "total" else 200
        for lib, result in build(inputs, rule, kind, base, rows):
            low, high = result["lower"] / e.UNIT, result["upper"] / e.UNIT
            item = estimate[rule, kind, lib]
            e.require(
                low <= float(item["numeric_high"]) + 1e-8
                and high >= float(item["numeric_low"]) - 1e-8,
                "Disjoint calculations",
            )
            e.require(
                float(item["tail_high"]) + 1e-8 >= result["tail_lower"] / e.UNIT
                and float(item["tail_low"]) - 1e-8 <= result["tail_upper"] / e.UNIT,
                "Tail check",
            )
            report.append(dict(selection=rule, condition=kind, library=lib, **result))
            print(
                f"{rule} {kind} {lib}     power {low:.6f} to {high:.6f}    null tail {result['tail_lower'] / e.UNIT:.4f} to {result['tail_upper'] / e.UNIT:.4f}",
                flush=True,
            )
    table("proof", report, p.write, directory=OUT)


if __name__ == "__main__":
    main()
