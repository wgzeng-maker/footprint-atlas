"""What information is left in the locations of marks at fixed totals?"""

import argparse
import csv
import gzip
from itertools import product
from pathlib import Path

import numpy as np

from activation.tables import table
from .model import auc, logistic, loss
from .source import ROOT, MODES, REGIONS, DOSES, REPS, LABELS, content, require
from .wide import read_files

COUNTS = ROOT / "regions.csv.gz"
WIDTH = {"reporter": 53, "spike": 46}


def partition(valid, cols, assay):
    flank = [valid.index(i) for i in cols]
    other = [j for j in range(len(valid)) if j not in flank]
    if assay == "reporter":
        between = [j for j in other if min(flank) < j < max(flank)]
        require(
            all(
                not any(a < v < b for v in between)
                for a, b in zip(flank[::2], flank[1::2], strict=True)
            ),
            "Extra site within a motif",
        )
    else:
        # Index-matched regions on control DNA. The short promoter end is shared.
        between = [
            other[k] for k in np.rint(np.linspace(0, len(other) - 1, 13)).astype(int)
        ]
    outside = [j for j in other if j not in between]
    require(
        len(set(flank)) == 14
        and len(set(between)) == 13
        and len(outside) == WIDTH[assay] - 27,
        "Invalid partition",
    )
    return flank, between, outside


def summarize(arrays, valid, cols, mode, assay):
    groups = partition(valid, cols, assay)
    shape = tuple(len(g) + 1 for g in groups)
    rows = []
    for d, r, label in product(DOSES, REPS, LABELS):
        x = arrays[d, r, label]
        require(x.shape[1] == WIDTH[assay] and x.max() <= 1, "Need complete rows")
        # Count accessible marks (zero entries) within each part.
        marks = [len(g) - x[:, g].sum(axis=1, dtype=np.int32) for g in groups]
        code = np.ravel_multi_index(marks, shape)
        hist = np.bincount(code, minlength=int(np.prod(shape)))
        rows.append(
            dict(
                mode=mode,
                assay=assay,
                dose=d,
                rep=r,
                sort=label,
                complete=len(x),
                counts="|".join(map(str, hist)),
            )
        )
    return rows


def collect(directory, write=False):
    rows = []
    for mode, assay in product(MODES, REGIONS):
        rows.extend(summarize(*read_files(directory, mode, assay), mode, assay))
        print("Recounted complete rows", mode, assay, flush=True)
    encoded = content(rows)
    if write:
        COUNTS.write_bytes(gzip.compress(encoded, mtime=0))
    require(gzip.decompress(COUNTS.read_bytes()) == encoded, "Region counts differ")


def counts():
    data = {}
    with gzip.open(COUNTS, "rt", encoding="ascii", newline="") as f:
        for r in csv.DictReader(f):
            k = r["mode"], r["assay"], int(r["dose"]), int(r["rep"]), r["sort"]
            n = WIDTH[r["assay"]]
            x = np.array(r["counts"].split("|"), dtype=np.int64).reshape(15, 14, n - 26)
            require(
                k not in data and x.min() >= 0 and x.sum() == int(r["complete"]) > 0,
                "Unexpected region histogram",
            )
            data[k] = x
    require(
        set(data) == set(product(MODES, REGIONS, DOSES, REPS, LABELS)), "Missing cell"
    )
    return data


def strata(test):
    """Index by library, edge count, non-edge count and intervening count."""
    n, nm, ng, no = test.shape
    require(np.allclose(test.sum(axis=(1, 2, 3)), 1) and test.min() >= 0, "Bad mass")
    # Remaining marks equal the sum in the gap and outside.
    pooled = np.zeros((n, nm, ng + no - 1, ng))
    for k in range(ng):
        pooled[:, :, k : k + no, k] = test[:, :, k]
    return pooled


def common_support(test):
    pooled = strata(test)
    mass = pooled.sum(axis=-1)
    w = mass.min(0)
    use = w > 0
    require(use.any(), "No shared counts")
    average = (pooled[:, use] @ np.arange(test.shape[2])) / mass[:, use]
    return w.sum(), int(use.sum()), average @ (w[use] / w.sum())


def standardize(data):
    """Post hoc check using one common mix of count strata across all libraries."""
    rows = []
    for mode, assay in product(MODES, REGIONS):
        keys = list(product(REPS, DOSES, LABELS))
        raw = np.array([data[mode, assay, d, r, g] for r, d, g in keys])
        values = raw / raw.sum(axis=(1, 2, 3), keepdims=True)
        overlap, groups, means = common_support(values)
        for (rep, dose, label), mu in zip(keys, means, strict=True):
            rows.append(
                dict(
                    mode=mode,
                    assay=assay,
                    rep=rep,
                    dose=dose,
                    sort=label,
                    shared_strata=groups,
                    overlap=overlap,
                    between=mu,
                )
            )
    return rows


def conditional(test):
    """Match the total and number of motif-edge marks exactly within a test fold."""
    ng = test.shape[2]
    pooled = strata(test)
    mass = pooled.sum(axis=-1)
    overlap = mass.min(0)
    joint = mass.prod(0)
    use = overlap > 0
    require(use.any(), "No matched counts")
    off, on = pooled[:, use] / mass[:, use, None]
    more = (on * (off.cumsum(1) - off)).sum(1)
    tie = (on * off).sum(1)
    rank = more + tie / 2
    delta = (on - off) @ np.arange(ng)
    a = overlap[use] / overlap.sum()
    b = joint[use] / joint.sum()
    return dict(
        occupied_strata=int(use.sum()),
        overlap=float(overlap.sum()),
        matched_delta=a @ delta,
        matched_more=a @ more,
        matched_tie=a @ tie,
        matched_rank=a @ rank,
        product_delta=b @ delta,
        product_rank=b @ rank,
    )


def design(shape):
    edge, gap, outside = np.indices(shape).reshape(3, -1)
    total = edge + gap + outside

    def categories(index):
        return np.eye(index.max() + 1)[index]

    base = np.column_stack((categories(total), categories(edge)))
    return {
        "two": base,
        "contrast": np.column_stack((base, 2 * gap / (shape[1] - 1) - 1)),
        "three": np.column_stack(
            (categories(edge), categories(gap), categories(outside))
        ),
    }


def analysis(data):
    rows = []
    for mode, assay in product(MODES, REGIONS):
        x = {
            (d, r, label): f / f.sum()
            for (m, a, d, r, label), f in data.items()
            if (m, a) == (mode, assay)
        }
        shape = x[2, 1, "OFF"].shape
        models = design(shape)
        for rep, (on, off) in product(REPS, [(d, d) for d in DOSES] + [(2, 4), (2, 5)]):
            train = np.array(
                [
                    np.mean(
                        [x[d, 3 - rep, label] for d in DOSES if d not in (on, off)],
                        axis=0,
                    )
                    for label in LABELS
                ]
            )
            test = np.array([x[off, rep, "OFF"], x[on, rep, "ON"]])
            row = dict(mode=mode, assay=assay, rep=rep, on=on, off=off)
            for d, label, q in zip((off, on), LABELS, test, strict=True):
                tag = label.lower()
                row[tag + "_rows"] = int(data[mode, assay, d, rep, label].sum())
                for name, n, axis in zip(
                    ("edges", "between", "exterior"),
                    shape,
                    ((1, 2), (0, 2), (0, 1)),
                    strict=True,
                ):
                    row[tag + "_" + name] = q.sum(axis=axis) @ np.arange(n)
            row.update(conditional(test))
            for k, matrix in models.items():
                z = logistic(matrix, train.reshape(2, -1))
                row[k + "_bits"] = loss(z, test.reshape(2, -1))
                row[k + "_auc"] = auc(z, test.reshape(2, -1))
            rows.append(row)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--directory", type=Path, help="Recount from local GEO matrices first."
    )
    p.add_argument(
        "--write",
        action="store_true",
        help="Replace the analysis table. With --directory also replace the histograms.",
    )
    args = p.parse_args()
    if args.directory:
        collect(args.directory, args.write)
    data = counts()
    rows = analysis(data)
    table("regions", rows, args.write, directory=ROOT / "results")
    table("standardized", standardize(data), args.write, directory=ROOT / "results")
    for assay in REGIONS:
        same = [
            r
            for r in rows
            if r["assay"] == assay and r["mode"] == "dedup" and r["on"] == r["off"]
        ]
        avg = np.array(
            [[r[k] for k in ("overlap", "matched_rank", "matched_delta")] for r in same]
        ).mean(0)
        print(
            f"{assay:9}   overlap {avg[0]:.1%}   conditional rank {avg[1]:.1%}   mark difference {avg[2]:+.3f}"
        )


if __name__ == "__main__":
    main()
