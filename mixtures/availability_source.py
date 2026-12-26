"""Reconcile joint TF and inferred nucleosome overlap on the published reporters."""

import argparse
from collections import Counter
import csv
from functools import lru_cache
import gzip
import io
from pathlib import Path
import re
from zipfile import ZipFile

from activation import extract
from activation.extract import require, member
from exposure import reads, panel, recount
from exposure.source import REFERENCE, catalog
from expression.source import content
from . import source
from .select import ROOT

RULES = ("middle", "edge", "flank", "gpc")
FILE = ROOT / "availability.csv.gz"


def landmarks(fasta):
    refs = reads.templates(fasta)
    slots = {d: refs[key] for key, d in panel.names().items() if 5 <= d[1] <= 8}

    def common(k):
        sets = []
        for (_, n), s in slots.items():
            hist = Counter(s[i : i + k] for i in range(len(s) - k + 1))
            sets.append({word for word, val in hist.items() if val == n})
        return set.intersection(*sets)

    (block,) = common(23)
    require(not common(24), "Repeat width")
    out = {}
    for d, s in slots.items():
        bg, n = d
        starts = [a.start() for a in re.finditer(block, s)]
        require(
            len(starts) == n
            and all(b - a == (37 if bg else 40) for a, b in zip(starts, starts[1:])),
            "Site period",
        )
        grids = [
            [m.start() + 1 for m in re.finditer(p, s)] for p in (b"GC(?!G)", b"GC")
        ]
        targets = []
        for x in starts:
            edges = x + 1, x + 22
            expanded = []
            for grid in grids:
                j = grid.index(edges[0])
                require(
                    j >= 1 and tuple(grid[j : j + 2]) == edges and j + 2 < len(grid),
                    "Check motif edges",
                )
                expanded.append(tuple(grid[j - 1 : j + 3]))
            targets.append(((x + 11,), edges, *expanded))
        out[d] = tuple(targets)
    return out


def intervals(cells):
    require(len(cells) == 18, "Six nucleosome slots expected")
    values = []
    for i in range(0, 18, 3):
        on, start, end = cells[i : i + 3]
        if on == b"":
            require(not start and not end, "Partial nucleosome label")
            continue
        require(on == b"True" and start and end, "Unexpected nucleosome label")
        a, b = float(start), float(end)
        require(
            a.is_integer() and b.is_integer() and a <= b, "Expected integral boundaries"
        )
        values.append((int(a), int(b)))
    return values


def encode(sites, spans):
    """One byte of blocked sites per rule. First site is the high bit."""
    n = len(sites)
    value = 0
    for j, features in enumerate(sites):
        for r, positions in enumerate(features):
            if any(a <= p <= b for p in positions for a, b in spans):
                value |= 1 << (8 * r + n - 1 - j)
    return value


def decode(value):
    return tuple((value >> (8 * i)) & 255 for i in range(5))


def combine(path, fasta):
    catalog(path)
    targets = landmarks(fasta)
    with ZipFile(path) as z:
        with io.TextIOWrapper(member(z, "Table 3.txt"), encoding="utf-8") as f:
            text = f.read()
        records = source.metadata(io.StringIO(text))
        for key, (info, r) in extract.metadata(
            csv.DictReader(io.StringIO(text), delimiter="\t")
        ).items():
            series, bg, n, rep, t = info
            if series == "main" and 5 <= n <= 8:
                records[key] = ((series, bg, n, rep, t, 1000, rep, r["sample"]), r)
        require(len(records) == 456, "Input coverage")
        design = {k: (info[1], info[2]) for k, (info, r) in records.items()}
        group = {k: Counter() for k in records}

        @lru_cache(maxsize=32768)
        def span_value(locations, a, b):
            return encode(targets[locations], [(a, b)])

        @lru_cache(maxsize=65536)
        def blocked(d, cells):
            word = 0
            for a, b in intervals(cells):
                word |= span_value(d, a, b)
            return word

        def update(key, bound, cells):
            code = bound | (blocked(design[key], cells) << 8)
            group[key][code] += 1

        with member(z, "Table 4.txt.gz") as raw, gzip.GzipFile(fileobj=raw) as f:
            hist = extract.reduce_calls(f, records, observe=update)
    rows = []
    for key, (info, r) in sorted(records.items(), key=lambda item: item[1][0]):
        series, bg, n, rep, t, level, reported, _ = info
        size, _ = extract.reconcile(hist[key], n, r)
        require(size == sum(group[key].values()), "Annotation totals")
        rows.append(
            dict(
                series=series,
                design=f"b{bg}_{n}sites",
                name_rep=rep,
                table_rep=reported,
                level=level if series == "dose" else t,
                molecules=size,
                histogram="|".join(
                    f"{code:x}.{v}" for code, v in sorted(group[key].items())
                ),
            )
        )
    return rows


def stored():
    old = csv.field_size_limit()
    try:
        csv.field_size_limit(1 << 21)
        with gzip.open(FILE, "rt", encoding="ascii", newline="") as f:
            return list(csv.DictReader(f))
    finally:
        csv.field_size_limit(old)


def cells(r):
    for item in r["histogram"].split("|"):
        code, num = item.split(".")
        yield decode(int(code, 16)), int(num)


def conflict(rows):
    errors = [0] * len(RULES)
    for r in rows:
        for (bound, *masks), size in cells(r):
            for j, mask in enumerate(masks):
                if bound & mask:
                    errors[j] += size
    return errors


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--fasta", type=Path, help="Official opJS45 amplicon reference")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    fasta = args.fasta.read_bytes() if args.fasta else recount.download(REFERENCE)
    rows = combine(args.archive, fasta)
    data = content(rows)
    if args.write:
        FILE.write_bytes(gzip.compress(data, mtime=0))
    require(gzip.decompress(FILE.read_bytes()) == data, "Joint counts differ")
    print(sum(r["molecules"] for r in rows), "molecule calls")
    for name, count in zip(RULES, conflict(rows), strict=True):
        print(name, count, "incompatible calls")


if __name__ == "__main__":
    main()
