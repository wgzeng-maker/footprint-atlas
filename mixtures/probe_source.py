"""Project GEO matrices to disjoint target and context probes on one molecule."""

import argparse
import csv
import gzip
import hashlib
import io
from itertools import product
from pathlib import Path

import numpy as np

from activation.extract import require
from exposure import spike_source, recount
from expression import source
from .select import ROOT

OUT = ROOT / "probes.csv.gz"
TARGET = ("both", "left", "right")
CONTEXT = ("either", "both")
VIEWS = tuple(product(TARGET, CONTEXT))
POWERS = 1 << np.arange(6, -1, -1)


def columns(ref):
    result = {}
    for name, (width, grid, sel) in source.layout(ref).items():
        if name == "reporter":
            pairs = np.array(sel["motif"]).reshape(7, 2)
            cols = np.array(
                [
                    [grid[grid.index(a) - 1], a, b, grid[grid.index(b) + 1]]
                    for a, b in pairs
                ]
            )
        else:
            cols = np.array(grid[-28:]).reshape(7, 4)
        require(
            cols.shape == (7, 4) and np.diff(cols.ravel()).min() > 0,
            "Need 28 disjoint probes",
        )
        region = "motif" if name == "reporter" else "spike"
        result[name] = width, cols, region, sel[region]
    return result


def codes(block):
    """Input order along the DNA is outer, inner, inner, outer, seven times."""
    require(
        block.ndim == 3
        and block.shape[1:] == (7, 4)
        and np.isin(block, [0, 1, 2]).all(),
        "Expected 7 groups and 4 three-state measurements",
    )
    a, x, y, b = block[(block != 2).all(axis=(1, 2))].transpose(2, 0, 1)
    targets = dict(both=(x & y) @ POWERS, left=x @ POWERS, right=y @ POWERS)
    contexts = dict(either=(a | b) @ POWERS, both=(a & b) @ POWERS)
    return {(k, c): (contexts[c] << 7) | targets[k] for k, c in VIEWS}


def reduce(r, raw, layout, known):
    require(
        len(raw) == int(r["bytes"]) and hashlib.sha256(raw).hexdigest() == r["sha256"],
        "Matrix checksum",
    )
    w, cols, region, check = layout[r["assay"]]
    freq = {k: np.zeros(1 << 14, dtype=np.int64) for k in VIEWS}
    n = 0
    verify = np.zeros(1 << 14, dtype=np.int64)
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
        for block in source.chunks(stream, w, source.REGIONS[r["assay"]]):
            n += len(block)
            verify += source.encode_rows(block, check)
            for k, values in codes(block[:, cols]).items():
                freq[k] += np.bincount(values, minlength=1 << 14)
    key = r["mode"], region, int(r["dose"]), int(r["rep"]), r["sort"]
    total, expected = known[key]
    require(
        total == int(r["rows"]) == n and np.array_equal(verify, expected),
        "Marginal recount",
    )
    rows = []
    for (target, context), v in freq.items():
        active = np.flatnonzero(v)
        rows.append(
            dict(
                **{k: r[k] for k in ("gsm", "mode", "dose", "rep", "sort", "assay")},
                rows=n,
                complete=int(v.sum()),
                target=target,
                context=context,
                codes="|".join(map(str, active)),
                counts="|".join(map(str, v[active])),
            )
        )
    require(
        len({r["complete"] for r in rows}) == 1 and 0 < rows[0]["complete"] <= n,
        "Eligibility",
    )
    return rows


def finish(rows, write):
    require(len(rows) == 64 * len(VIEWS), "Incomplete tables")
    raw = source.content(rows)
    if write:
        OUT.write_bytes(gzip.compress(raw, mtime=0))
    require(raw == gzip.decompress(OUT.read_bytes()), "Probe tables differ")


def stored():
    with gzip.open(OUT, "rt", encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--directory", type=Path)
    src.add_argument("--download", action="store_true")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()

    def get(url, size=None):
        return (
            (a.directory / url.split("/")[-1]).read_bytes()
            if a.directory
            else recount.download(url, size)
        )

    layout = columns(get(source.REF))
    known = source.counts()
    rows = []
    for r in spike_source.inputs():
        rows.extend(reduce(r, get(r["url"], int(r["bytes"])), layout, known))
        print(
            r["gsm"],
            r["mode"],
            r["assay"],
            rows[-1]["complete"],
            "complete",
            flush=True,
        )
    finish(rows, a.write)


if __name__ == "__main__":
    main()
