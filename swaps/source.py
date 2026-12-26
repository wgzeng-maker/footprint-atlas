"""Recount all reporter positions from the public libraries, with optional cache."""

import argparse
from itertools import product
from pathlib import Path
from collections import defaultdict

import numpy as np

from exposure.source import REFERENCE
from mixtures import partial, time_source
from patches.tables import emit, require
from . import pairs, raw


def project(row, hist):
    """Project each mapping and compare a complete panel to one vote per pattern."""
    out = []
    meta = dict(series=row["series"], minute=int(row["minute"]), rep=int(row["rep"]))
    for (method, b, k), (grid, x, w) in sorted(hist.items()):
        require(
            len(grid) == len(set(grid)) and np.all(np.diff(grid) > 0),
            "Nonunique positions",
        )
        require(
            len(x) == len(w)
            and len(x) > 0
            and w.min() > 0
            and x.dtype == np.uint8
            and x.max() <= 2,
            "Invalid frequencies",
        )

        def append(view, calls, weights):
            h = pairs.Panel.from_counts(grid, calls, weights)
            record = dict(
                **meta,
                view=view,
                background=b,
                sites=k,
                **h.pack(view in ("complete", "unique")),
            )
            require(h.same(pairs.Panel.unpack(record)), "Lossy pair compression")
            out.append(record)

        append(method, x, w)
        if method == "gapped":
            keep = x.max(1) < 2
            require(keep.any(), "No complete read")
            append("complete", x[keep], w[keep])
            append("unique", x[keep], np.ones_like(w[keep]))
    require(len(out) == 80, "Missing library")
    return out


def verify(hist, row):
    """The new projection must give the exact archived partial-read histogram."""
    old = {
        (k["method"], int(k["background"]), int(k["sites"])): k
        for k in partial.stored()
        if k["run"] == row["run"] and int(k["background"])
    }
    for key, z in old.items():
        m, b, n = key
        grid, x, w = hist[key]
        positions = [p for k in range(1, n + 1) for p in pairs.edge(k)] + list(
            pairs.CORE
        )
        indices = [list(grid).index(p) for p in positions]
        powers = 3 ** np.arange(len(indices) - 1, -1, -1, dtype=np.int64)
        words = x[:, indices] @ powers
        codes, ix = np.unique(words, return_inverse=True)
        counts = np.bincount(ix, weights=w)
        result = "|".join(f"{i:x}.{int(v)}" for i, v in zip(codes, counts, strict=True))
        require(
            result == z["cells"] and w.sum() == int(z["converted"]),
            "Archived calls differ",
        )
    require(len(old) == 20, "Time archive overlap")


def finish(ref, records, write):
    emit("layout.csv", raw.layout(ref), write, pairs.OUT)
    require(records.keys() == set(product(pairs.LEVELS, pairs.REPS)), "Missing series")
    for (s, r), rows in sorted(records.items()):
        pairs.save(s, r, rows, write)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference", type=Path)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--directory", type=Path)
    source.add_argument("--download", action="store_true")
    p.add_argument("--run")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    if a.run and a.write:
        p.error("Write only whole panels")
    if not a.reference and not a.download:
        p.error("Supply --reference for offline replay")
    ref = a.reference.read_bytes() if a.reference else raw.recount.download(REFERENCE)
    records = defaultdict(list)
    libraries = time_source.libraries()
    if a.run:
        libraries = [r for r in libraries if r["run"] == a.run]
        require(len(libraries) == 1, "Unknown run")
    for row in libraries:
        hist = raw.recount_library(row, ref, a.directory)
        verify(hist, row)
        block = project(row, hist)
        print(row["run"], len(block), "design views", flush=True)
        if a.run:
            tag = (row["series"], int(row["rep"]))
            saved = pairs.stored(*tag, minute=int(row["minute"]))
            require(
                all(pairs.Panel.unpack(z).same(saved[pairs.key(z)]) for z in block),
                "Single library differs",
            )
            return
        records[row["series"], int(row["rep"])].extend(block)
    finish(ref, records, a.write)


if __name__ == "__main__":
    main()
