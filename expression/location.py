"""Map the published window and score both sides of its boundary."""

import argparse
import csv
import gzip
import hashlib
from itertools import combinations, product
from pathlib import Path
from statistics import mean, median

import numpy as np

from activation.tables import table
from .model import basis, logistic, loss, auc, split
from .source import MODES, DOSES, REPS, REGIONS, ROOT, REF_SHA, counts, require
from .wide import codes

UPSTREAM_SHA = "dc078b94c583e37addec6af96d060b20060cb8a3077424970f8f3bd30529df4b"
OFFSET = 7
LO, HI = 136 - OFFSET, 195 - OFFSET
OUT = ROOT / "results"


def verify_reference(geo, example):
    """Verify that the deposited reporter is the expected trimmed segment."""

    def reporter(raw):
        for block in raw.decode("ascii").split(">")[1:]:
            name, *rows = block.splitlines()
            if name.split()[0] == REGIONS["reporter"]:
                return "".join(rows).upper()
        raise ValueError("Missing reporter")

    require(hashlib.sha256(geo).hexdigest() == REF_SHA, "GEO reference version")
    require(hashlib.sha256(example).hexdigest() == UPSTREAM_SHA, "Example version")
    x = reporter(gzip.decompress(geo))
    y = reporter(example).translate(str.maketrans("ATGC", "TACG"))[::-1]
    require(
        len(x) == 600 and len(y) == 630 and y.count(x) == 1 and y.index(x) == OFFSET,
        "Unexpected strand or offset",
    )
    require(y[129:132] == x[122:125] == "GCG", "Shared landmark")
    print(f"600 of 600 bases agree at offset {OFFSET}. Mapped window {LO} to {HI}.")


def grid():
    groups = {}
    with gzip.open(ROOT / "positions.csv.gz", "rt", encoding="ascii", newline="") as f:
        for r in csv.DictReader(f):
            if r["assay"] == "reporter" and r["region"] == "promoter":
                require(r["called"] == r["rows"], "Missing promoter-side calls")
                groups.setdefault((r["mode"], r["gsm"]), []).append(int(r["position"]))
    rows = set(map(tuple, groups.values()))
    require(len(groups) == 32 and len(rows) == 1, "Inconsistent grids")
    positions = rows.pop()
    require(
        positions == (25, 34, 43, 75, 78, 90, 116, 152, 157, 183, 191), "Grid mismatch"
    )
    return positions


def blocks(positions):
    return {
        "all11": list(range(len(positions))),
        "mapped": [i for i, k in enumerate(positions) if LO <= k <= HI],
        "outside": [i for i, k in enumerate(positions) if k < LO or k > HI],
        "with191": [i for i, k in enumerate(positions) if k >= LO],
        "below": [i for i, k in enumerate(positions) if k < LO],
    }


def project(dist, bits, keep):
    """Pool probabilities over unselected binary positions in their original order."""
    require(
        keep
        and keep == sorted(set(keep))
        and 0 <= keep[0]
        and keep[-1] < bits.shape[1],
        "Invalid subset",
    )
    code = codes(bits[:, keep])
    return np.stack(
        [np.bincount(code, weights=w, minlength=1 << len(keep)) for w in dist]
    )


def designs(n):
    bits, x = basis(n)
    # No motif-pair grouping here, even for an even number of positions.
    i, j = np.triu_indices(n, 1)
    p = (2.0 * bits[:, i] - 1) * (2.0 * bits[:, j] - 1)
    p = (p - p.mean(axis=1, keepdims=True)) / np.sqrt(len(i))
    return {
        "count": x["count"],
        "baseline": x["baseline"],
        "full": np.column_stack([x["baseline"], p]),
    }


def analysis(data):
    positions = grid()
    bits, _ = basis(11)
    out = []
    for region, keep in blocks(positions).items():
        basis_map = designs(len(keep))
        for mode, (on, off), rep in product(
            MODES, [(d, d) for d in DOSES] + [(2, 4), (2, 5)], REPS
        ):
            tr, te = split(data, mode, "promoter", rep, on, off)
            train = project(tr, bits, keep)
            test = project(te, bits, keep)
            row = dict(
                mode=mode,
                region=region,
                n=len(keep),
                positions="|".join(str(positions[i]) for i in keep),
                on=on,
                off=off,
                rep=rep,
                n_on=data[mode, "promoter", on, rep, "ON"][0],
                n_off=data[mode, "promoter", off, rep, "OFF"][0],
            )
            for name, b in basis_map.items():
                z = logistic(b, train)
                row[name + "_bits"] = loss(z, test)
                row[name + "_auc"] = auc(z, test)
            out.append(row)
    return out


def triples(data, rows):
    """Compare equal-size footprints without selecting the best neighbors."""
    bits, _ = basis(11)
    layout = blocks(grid())
    n = len(layout["mapped"])
    design = designs(n)["baseline"]
    neighbors = [list(x) for x in combinations(layout["outside"], n)]
    require(n == 3 and len(neighbors) == 56, "Unexpected comparison grid")
    out = []
    for row in rows:
        if row["region"] != "mapped":
            continue
        key = {k: row[k] for k in ("mode", "rep", "on", "off")}
        tr, te = split(data, region="promoter", **key)
        scores = []
        for keep in neighbors:
            z = logistic(design, project(tr, bits, keep))
            test = project(te, bits, keep)
            scores.append((auc(z, test), loss(z, test)))
        a, b = zip(*scores, strict=True)
        out.append(
            dict(
                **key,
                triples=len(a),
                mapped_auc=row["baseline_auc"],
                mapped_bits=row["baseline_bits"],
                outside_mean_auc=mean(a),
                outside_mean_bits=mean(b),
                outside_median_auc=median(a),
                outside_median_bits=median(b),
                better_both=sum(
                    x > row["baseline_auc"] and y < row["baseline_bits"]
                    for x, y in scores
                ),
            )
        )
    return out


def check(rows):
    with (OUT / "held.csv").open(encoding="ascii", newline="") as f:
        old = {
            (r["mode"], int(r["on"]), int(r["rep"])): r
            for r in csv.DictReader(f)
            if r["region"] == "promoter"
        }
    seen = set()
    for x in rows:
        if x["region"] != "all11" or x["on"] != x["off"]:
            continue
        key = x["mode"], x["on"], x["rep"]
        for k, v in x.items():
            if k.endswith(("_bits", "_auc")) or k in ("n_off", "n_on"):
                require(abs(float(old[key][k]) - v) < 1e-8, "11-position replay")
        seen.add(key)
    require(seen == old.keys() and len(seen) == 16, "Missing 11-position comparison")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--references", nargs=2, type=Path, metavar=("GEO_FASTA_GZ", "OPJS45_FASTA")
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if args.references:
        verify_reference(*(x.read_bytes() for x in args.references))
    data = counts()
    rows = analysis(data)
    check(rows)
    table("location", rows, args.write, directory=OUT)
    table("location_triples", triples(data, rows), args.write, directory=OUT)
    print("Low-dose On against higher-dose Off. Rank for count, positions, pairs.")
    for mode, region in product(MODES, blocks(grid())):
        part = [
            x
            for x in rows
            if x["mode"] == mode and x["region"] == region and x["on"] != x["off"]
        ]
        print(
            f"{mode:5} {region:9}",
            " ".join(
                f"{mean(x[k + '_auc'] for x in part):6.2%}"
                for k in ("count", "baseline", "full")
            ),
        )


if __name__ == "__main__":
    main()
