"""Recount chemical marks at paired motif edges and three promoter probes."""

import argparse
from collections import Counter
import csv
from functools import lru_cache
import gzip
from pathlib import Path

import numpy as np
from activation.extract import require
from exposure import panel, panel_reads, reads, recount
from exposure.source import REFERENCE
from expression.source import content
from . import availability_source, time_source
from .select import ROOT

OUT = ROOT / "time_reads.csv.gz"
CORE = panel_reads.SHORT_GRID[7:10]


def project(matrix, grid, edges, neutral):
    """Each code stores the edge protection bits followed by the core mark count."""
    require(
        CORE.tolist() == [159, 164, 190]
        and set(edges).issubset(grid)
        and set(CORE).issubset(grid),
        "Unknown positions",
    )
    _, converted = reads.conversion(matrix[:, neutral])
    x = matrix[converted]
    a = x[:, CORE]
    b = x[:, edges]
    ok = ((a == reads.C) | (a == reads.T)).all(1)
    use = ok & ((b == reads.C) | (b == reads.T)).all(1)
    core = (a == reads.C).sum(1)
    code = (b[use] == reads.T) @ (1 << np.arange(len(edges) - 1, -1, -1))
    return np.bincount(core[ok], minlength=4), Counter((4 * code + core[use]).tolist())


@lru_cache(maxsize=1)
def prior():
    return {
        (r["run"], r["method"], int(r["background"]), int(r["sites"])): r
        for r in panel_reads.stored()
    }


def process(row, ref, directory=None, raw=None):
    targets = availability_source.landmarks(ref)
    probes = {
        d: [x for motif in slots for x in motif[1]] for d, slots in targets.items()
    }
    core = Counter()
    data = {}

    def observe(i, method, block, grid, neutral):
        d = panel.DESIGNS[i]
        k = method, *d
        a, b = project(block, grid, probes.get(d, []), neutral)
        core[k] += a
        data.setdefault(k, Counter()).update(b)

    if raw is None:
        raw = list(recount.pair(row, directory))
    initial = panel_reads.analyze(row, *raw, ref, observe=observe)
    result = []
    for r in initial:
        key = r["method"], r["background"], r["sites"]
        if row["series"] == "control" and int(row["minute"]) == 1440:
            known = prior()[r["run"], *key]
            require(
                all(str(x) == known[k] for k, x in r.items()), "Common read mismatch"
            )
        counts = core.get(key, np.zeros(4, dtype=int))
        cells = data.get(key, {})
        require(
            r["converted"] >= counts.sum() >= sum(cells.values()) >= r["all_complete"],
            "Order of read exclusions",
        )
        result.append(
            dict(
                series=row["series"],
                minute=row["minute"],
                rep=row["rep"],
                **{k: v for k, v in r.items() if k not in ("codes", "counts")},
                core="|".join(map(str, counts)),
                joint=sum(cells.values()),
                patterns="|".join(f"{k:x}.{v}" for k, v in sorted(cells.items())),
            )
        )
    return result


def stored():
    old = csv.field_size_limit()
    try:
        csv.field_size_limit(1 << 21)
        with gzip.open(OUT, "rt", encoding="ascii", newline="") as f:
            return list(csv.DictReader(f))
    finally:
        csv.field_size_limit(old)


def finish(rows, write=False):
    require(len(rows) == 12 * 29 * len(panel_reads.RULES), "Reporter coverage")
    data = content(rows)
    if write:
        OUT.write_bytes(gzip.compress(data, mtime=0))
    require(gzip.decompress(OUT.read_bytes()) == data, "Time recount differs")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--directory", type=Path)
    src.add_argument("--download", action="store_true")
    p.add_argument("--write", action="store_true")
    p.add_argument("--run", choices=[r["run"] for r in time_source.libraries()])
    args = p.parse_args()
    require(not (args.write and args.run), "Write only with the full panel")
    ref = (
        (args.directory / REFERENCE.split("/")[-1]).read_bytes()
        if args.directory
        else recount.download(REFERENCE)
    )
    out = []
    for row in time_source.libraries():
        if args.run and row["run"] != args.run:
            continue
        out.extend(process(row, ref, args.directory))
        print(row["run"], "checked", flush=True)
    if args.run:
        require(
            content(out) == content([x for x in stored() if x["run"] == args.run]),
            "Single library mismatch",
        )
    else:
        finish(out, args.write)


if __name__ == "__main__":
    main()
