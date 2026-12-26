"""Keep every partially observed edge and promoter call on the time-course panel."""

import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path
import numpy as np

from activation.extract import require
from exposure import panel, panel_reads, reads, recount
from exposure.source import REFERENCE
from expression.source import content
from . import availability_source, time_source, time_reads
from .select import ROOT

OUT = ROOT / "partial.csv.gz"
DESIGNS = tuple((b, n) for b in range(3) for n in (0, 5, 6, 7, 8))


def record(calls):
    """Each digit is marked C=0, unmarked T=1 or missing=2. Core comes last."""
    width = calls.shape[1]
    require(3 <= width <= 19, "Probe count")
    cells = np.where(calls == reads.C, 0, np.where(calls == reads.T, 1, 2))
    return cells @ (3 ** np.arange(width - 1, -1, -1, dtype=np.int64))


def unpack(codes, width):
    shifts = 3 ** np.arange(width - 1, -1, -1, dtype=np.int64)
    return codes[:, None] // shifts % 3


def project(row, ref, directory=None, *, raw=None):
    """Stream an ENA library and retain aggregated ternary patterns."""
    motifs = availability_source.landmarks(ref)
    positions = {
        d: [x for motif in motifs.get(d, []) for x in motif[1]]
        + time_reads.CORE.tolist()
        for d in DESIGNS
    }
    require(
        all(
            len(seq) == 2 * d[1] + 3 and len(set(seq)) == len(seq)
            for d, seq in positions.items()
        ),
        "Target layout",
    )
    hist = {}

    def observe(i, method, block, grid, neutral):
        d = panel.DESIGNS[i]
        if d not in positions:
            return
        _, keep = reads.conversion(block[:, neutral])
        calls = block[keep][:, positions[d]]
        hist.setdefault((method, *d), Counter()).update(record(calls).tolist())

    if raw is None:
        raw = list(recount.pair(row, directory))
    previous = {
        (r["method"], int(r["background"]), int(r["sites"])): r
        for r in time_reads.stored()
        if r["run"] == row["run"]
    }
    results = []
    for r in panel_reads.analyze(row, *raw, ref, observe=observe):
        key = (r["method"], r["background"], r["sites"])
        if key[1:] not in DESIGNS:
            continue
        earlier = previous[key]
        require(
            all(str(r[k]) == earlier[k] for k in panel_reads.FIELDS),
            "Different original read selection",
        )
        counts = hist[key]
        z = dict(
            series=row["series"],
            minute=row["minute"],
            rep=row["rep"],
            run=row["run"],
            method=r["method"],
            background=r["background"],
            sites=r["sites"],
            assigned=r["assigned"],
            converted=r["converted"],
            cells="|".join(f"{k:x}.{v}" for k, v in sorted(counts.items())),
        )
        decode(z, earlier)
        results.append(z)
    require(len(results) == len(DESIGNS) * len(panel_reads.RULES), "Incomplete panel")
    return results


def decode(r, earlier):
    for k in (
        "series",
        "minute",
        "rep",
        "run",
        "method",
        "background",
        "sites",
        "assigned",
        "converted",
    ):
        require(str(r[k]) == earlier[k], "Sample metadata")
    width = 2 * int(r["sites"]) + 3
    parts = [pair.split(".") for pair in r["cells"].split("|")]
    codes = np.array([int(c, 16) for c, h in parts], dtype=np.int64)
    w = np.array([int(h) for c, h in parts], dtype=np.int64)
    require(
        len(w) > 0
        and (w > 0).all()
        and (np.diff(codes) > 0).all()
        and codes[0] >= 0
        and codes[-1] < 3**width
        and w.sum() == int(r["converted"]) <= int(r["assigned"]),
        "Ternary histogram",
    )
    x = unpack(codes, width)
    y = (x[:, -3:] == 0).sum(1)
    complete = (x[:, -3:] < 2).all(1)
    core = np.bincount(y[complete], weights=w[complete], minlength=4)
    require(
        np.array_equal(core, np.array(earlier["core"].split("|"), int)), "Core recovery"
    )
    keep = (x < 2).all(1)
    ids = (
        4 * (x[keep, :-3] @ (1 << np.arange(width - 4, -1, -1, dtype=np.int64)))
        + y[keep]
    )
    table = np.bincount(ids, weights=w[keep])
    require(
        "|".join(f"{j:x}.{int(table[j])}" for j in np.flatnonzero(table))
        == earlier["patterns"],
        "Joint recovery",
    )
    return x, w


def stored():
    prev = csv.field_size_limit(1 << 21)
    try:
        with gzip.open(OUT, "rt", encoding="ascii", newline="") as f:
            return list(csv.DictReader(f))
    finally:
        csv.field_size_limit(prev)


def finish(rows, write=False, run=None):
    require(not (run and write), "Write only the full panel")
    groups = 1 if run else len(time_source.libraries())
    require(
        len(rows) == groups * len(DESIGNS) * len(panel_reads.RULES), "Time coverage"
    )
    b = content(rows)
    if write:
        OUT.write_bytes(gzip.compress(b, mtime=0))
    expected = (
        content([k for k in stored() if k["run"] == run])
        if run
        else gzip.decompress(OUT.read_bytes())
    )
    require(expected == b, "Partial archive mismatch")
    print(len(rows), "ternary histograms verified")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--directory", type=Path)
    src.add_argument("--download", action="store_true")
    p.add_argument("--run", choices=[r["run"] for r in time_source.libraries()])
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    require(not (args.run and args.write), "Single run cannot overwrite archive")
    ref = (
        (args.directory / REFERENCE.split("/")[-1]).read_bytes()
        if args.directory
        else recount.download(REFERENCE)
    )
    rows = []
    for r in time_source.libraries():
        if args.run and args.run != r["run"]:
            continue
        rows.extend(project(r, ref, args.directory))
        print(r["run"], "checked", flush=True)
    finish(rows, args.write, args.run)


if __name__ == "__main__":
    main()
