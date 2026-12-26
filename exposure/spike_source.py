"""Verify shared coordinates and recount them in the paired reporter and spike-in."""

import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
import numpy as np
from activation.extract import require
from expression import source
from .panel_reads import SHORT_GRID
from .reads import OFFSET
from .recount import download
from .source import ROOT

FILE = ROOT / "matched.csv.gz"


def reference(data):
    layout = source.layout(data)
    seq = {}
    for b in gzip.decompress(data).decode("ascii").split(">")[1:]:
        key, *lines = b.splitlines()
        seq[key.split()[0]] = "".join(lines).upper()
    a, b = (seq[v] for v in source.REGIONS.values())
    require(a[:227] == b[:227] and a[227] != b[227], "Unexpected shared segment")
    positions = (SHORT_GRID - OFFSET).tolist()
    result = {}
    for k, (w, valid, _) in layout.items():
        require([x for x in valid if x < 226] == positions, "Different positions")
        result[k] = w, positions
    return result


def inputs():
    with (source.ROOT / "manifest.csv").open(encoding="ascii", newline="") as f:
        records = list(csv.DictReader(f))
    require(
        len(records) == len({r["url"] for r in records}) == 64, "Incomplete manifest"
    )
    for r in records:
        gsm, name = source.file_id(
            int(r["dose"]), int(r["rep"]), r["sort"], r["assay"], r["mode"]
        )
        require(
            r["gsm"] == gsm and r["url"] == f"{source.SOURCE}/{gsm}/suppl/{name}",
            "Unverified location",
        )
    return records


def recount(r, data, layout):
    require(
        len(data) == int(r["bytes"])
        and hashlib.sha256(data).hexdigest() == r["sha256"],
        "Matrix checksum",
    )
    w, cols = layout[r["assay"]]
    counts = np.zeros(1 << 14, dtype=np.int64)
    eleven = np.zeros(1 << 11, dtype=np.int64)
    n = 0
    called = np.zeros(14, dtype=np.int64)
    marked = called.copy()
    with gzip.GzipFile(fileobj=io.BytesIO(data)) as stream:
        for block in source.chunks(stream, w, source.REGIONS[r["assay"]]):
            n += len(block)
            called += (block[:, cols] != 2).sum(axis=0)
            marked += (block[:, cols] == 0).sum(axis=0)
            eleven += source.encode_rows(block, cols[:11])
            # The earlier binary codes use protection. Complement every bit.
            counts += source.encode_rows(block, cols)[::-1]
    require(
        n == int(r["rows"]) and n >= eleven.sum() >= counts.sum() > 0, "Matrix size"
    )
    if r["assay"] == "reporter":
        key = r["mode"], "promoter", int(r["dose"]), int(r["rep"]), r["sort"]
        n0, ref = source.counts()[key]
        require(n == n0 and np.array_equal(eleven, ref), "11-site recount")
    nz = np.flatnonzero(counts)
    return dict(
        **{k: r[k] for k in ("gsm", "mode", "dose", "rep", "sort", "assay")},
        rows=n,
        short_complete=counts.sum(),
        called="|".join(map(str, called)),
        marks="|".join(map(str, marked)),
        codes="|".join(map(str, nz)),
        counts="|".join(map(str, counts[nz])),
    )


def stored():
    with gzip.open(FILE, "rt", encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def finish(rows, write=False):
    require(len(rows) == 64, "Missing paired samples")
    raw = source.content(rows)
    if write:
        FILE.write_bytes(gzip.compress(raw, mtime=0))
    require(gzip.decompress(FILE.read_bytes()) == raw, "Shared interval differs")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--directory", type=Path)
    src.add_argument("--download", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()

    def fetch(url, expected=None):
        return (
            (args.directory / url.split("/")[-1]).read_bytes()
            if args.directory
            else download(url, expected)
        )

    layout = reference(fetch(source.REF))
    rows = []
    for r in inputs():
        rows.append(recount(r, fetch(r["url"], int(r["bytes"])), layout))
        print(r["gsm"], r["mode"], r["assay"], "checked", flush=True)
    finish(rows, args.write)


if __name__ == "__main__":
    main()
