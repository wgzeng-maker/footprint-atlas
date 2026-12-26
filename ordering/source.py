"""Recount Table 4 occupancy and coverage by inferred nucleosomes at both motif edges."""

import argparse
from collections import Counter
import csv
from functools import lru_cache
import gzip
import io
from pathlib import Path
from zipfile import ZipFile

from activation import extract
from activation.extract import require
from activation.tables import encode
from exposure.source import catalog
from mixtures import availability_source as previous

from .reporters import WIDTHS, TIMES, read_tf

FILE = Path(__file__).resolve().with_name("joint.csv.gz")


def coverage(landmarks, intervals):
    """Separate the two edges before taking their intersection, not their union."""
    both = middle = either = 0

    def in_span(x):
        return any(a <= x <= b for a, b in intervals)

    for (x,), (lft, rgt), *_ in landmarks:
        i, j = in_span(lft), in_span(rgt)
        both = 2 * both + int(i and j)
        middle = 2 * middle + int(in_span(x))
        either = 2 * either + int(i or j)
    return both, middle, either


def compress(tf, both, middle, either):
    require(
        tf & either == 0 and both & either == both and middle & either == middle,
        "Incompatible overlap",
    )
    return tf | (both << 8) | (middle << 16) | (either << 24)


def unpack(code):
    require(0 <= code < 1 << 32, "Oversized mask")
    return tuple((code >> (8 * i)) & 255 for i in range(4))


def rebuild(archive, fasta):
    catalog(archive)
    motifs = previous.landmarks(fasta.read_bytes())
    with ZipFile(archive) as source:
        with io.TextIOWrapper(
            extract.member(source, "Table 3.txt"), encoding="utf-8"
        ) as f:
            all_rows = extract.metadata(csv.DictReader(f, delimiter="\t"))
        keep = {
            key: v
            for key, v in all_rows.items()
            if v[0][2] in WIDTHS and v[0][-1] in TIMES
        }
        require(len(keep) == 96, "Unexpected sample inventory")
        sets = {key: Counter() for key in keep}

        @lru_cache(maxsize=131072)
        def tags(pair, cells):
            return coverage(motifs[pair], previous.intervals(cells))

        def save(name, tf, values):
            _, b, n, _, _ = keep[name][0]
            sets[name][compress(tf, *tags((b, n), values))] += 1

        with (
            extract.member(source, "Table 4.txt.gz") as f,
            gzip.GzipFile(fileobj=f) as stream,
        ):
            tf = extract.reduce_calls(stream, keep, observe=save)
    rows = []
    for key, (index, metadata) in sorted(keep.items(), key=lambda x: x[1][0]):
        s, b, n, r, t = index
        size, _ = extract.reconcile(tf[key], n, metadata)
        require(sum(sets[key].values()) == size, "Missing joint records")
        rows.append(
            dict(
                series=s,
                background=b,
                sites=n,
                rep=r,
                minute=t,
                molecules=size,
                cells="|".join(f"{k:x}.{v}" for k, v in sorted(sets[key].items())),
            )
        )
    return encode(rows).encode("ascii")


def read(raw=None):
    """Match each group against both earlier processing paths before using it."""
    hist = read_tf()
    earlier = {
        (r["series"], r["design"], int(r["name_rep"]), int(r["level"])): r
        for r in previous.stored()
        if r["series"] != "dose"
    }
    data = gzip.decompress(FILE.read_bytes()) if raw is None else raw
    out = {}
    for r in csv.DictReader(io.StringIO(data.decode("ascii"))):
        n, t, b, rep = map(int, (r["sites"], r["minute"], r["background"], r["rep"]))
        s = r["series"]
        key = n, t, b, s, rep
        require(key in hist and key not in out, "Unexpected reporter")
        old = earlier[s, f"b{b}_{n}sites", rep, t]
        require(rep == int(old["table_rep"]), "Inconsistent replicate")
        h = Counter()
        for states, num in previous.cells(old):
            h[states[:3]] += num
        seen = {}
        tf_only = Counter()
        merged = Counter()
        for cell in r["cells"].split("|"):
            value, size = cell.split(".")
            tf, both, mid, either = w = unpack(int(value, 16))
            require(
                compress(*w) == int(value, 16)
                and max(w) < 1 << n
                and int(size) > 0
                and w not in seen,
                "Invalid joint state",
            )
            seen[w] = int(size)
            tf_only[tf] += int(size)
            merged[tf, mid, either] += int(size)
        require(
            tf_only == hist[key]
            and merged == h
            and sum(seen.values()) == int(r["molecules"]),
            "Joint reconstruction failed",
        )
        out[key] = seen
    require(out.keys() == hist.keys(), "Missing groups")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Doughty supplementary ZIP")
    parser.add_argument("--fasta", type=Path, help="Public opJS45 reference")
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    if bool(opts.archive) != bool(opts.fasta) or (opts.write and not opts.archive):
        parser.error("Recounting requires both --archive and --fasta")
    raw = rebuild(opts.archive, opts.fasta) if opts.archive else None
    data = read(raw)
    if opts.write:
        FILE.write_bytes(gzip.compress(raw, mtime=0))
    if raw is not None:
        require(gzip.decompress(FILE.read_bytes()) == raw, "Saved counts changed")
    print(
        len(data),
        "matched samples and",
        sum(sum(v.values()) for v in data.values()),
        "joint calls",
    )


if __name__ == "__main__":
    main()
