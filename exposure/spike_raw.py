"""Direct audit of the low-dose calibration pair against both GEO references."""

import argparse
import io
import gzip
import re
import numpy as np
from pathlib import Path
from activation.extract import require
from activation.tables import table
from expression import source
from . import reads, spike_source, panel_reads, recount
from .source import library_table
from .run import OUT

METHODS = ("gapped", "converted", "exact_short")


def layout(data):
    _, positions = spike_source.reference(data)["reporter"]
    seq = {}
    for b in gzip.decompress(data).split(b">")[1:]:
        key, *lines = b.splitlines()
        seq[key.split()[0].decode()] = b"".join(lines).upper()
    s = [seq[k] for k in source.REGIONS.values()]
    require([len(x) for x in s] == [600, 520], "GEO reference widths")
    grid = [
        [m.start() + 1 for m in re.finditer(b"GC(?!G)", x) if 25 <= m.start() + 1 < 224]
        for x in s
    ]
    require(
        grid[0] == grid[1] == positions and positions[6] < len(s[1]) - reads.LONG,
        "Downstream overlap",
    )
    # Same set of non-target sites in the shared short segment. Only this
    # segment is used to filter on conversion.
    neutral = [
        j
        for j in range(25, 224)
        if s[0][j] == reads.C and 71 not in (s[0][j - 1], s[0][j + 1])
    ]
    a = [x[: reads.SHORT].translate(reads.COLLAPSE) for x in s]
    b = [x[-reads.LONG :].translate(reads.COLLAPSE) for x in s]
    return a, b, positions, neutral


def projected(lo, hi, short, long):
    """Assign the separate templates by the long mate only. Trace the short mate."""
    from edlib import align

    idx, tags, _ = panel_reads.nearest(
        [x.translate(reads.COLLAPSE) for x in hi], long, limit=15
    )
    mapped = np.zeros((len(idx), reads.SHORT), dtype=np.uint8)
    cost = np.full(len(idx), 10, dtype=np.int8)
    for j, i in enumerate(idx):
        a = align(lo[i].translate(reads.COLLAPSE), short[tags[j]], k=9, task="path")
        if a["editDistance"] < 0:
            continue
        cost[j] = a["editDistance"]
        mapped[j] = reads.as_array(reads.restore(lo[i], a["cigar"], reads.SHORT))
    return tags, cost, mapped


def recount_pair(row, ref, first, second):
    short, long, positions, neutral = layout(ref)
    n = 0
    out = {(j, k): np.zeros(5 + len(positions), int) for j in (0, 1) for k in METHODS}
    for lo, hi in reads.batches(io.BytesIO(first), io.BytesIO(second), batch=8192):
        n += len(lo)
        tags, cost, x = projected(lo, hi, short, long)
        neutral_calls = x[:, neutral]
        ok, pass_conversion = reads.conversion(neutral_calls)
        y = x[:, positions]
        complete = ((y == reads.C) | (y == reads.T)).all(1)
        for (j, k), counts in out.items():
            assigned = (tags == j) & (cost <= 9)
            use = assigned & complete
            if k == "converted":
                use &= pass_conversion
            if k == "exact_short":
                use &= cost == 0
            counts[:5] += [
                assigned.sum(),
                use.sum(),
                (neutral_calls[use] == reads.C).sum(),
                ok[use].sum(),
                (y[use, :7] == reads.C).sum(),
            ]
            counts[5:] += (y[use] == reads.C).sum(axis=0)
    require(n == int(row["pairs"]), "Paired count")
    result = []
    for (j, k), values in out.items():
        assigned, kept, background, support, marks = values[:5]
        require(
            marks == values[5:12].sum() and assigned >= kept > 0, "Calibration support"
        )
        result.append(
            dict(
                run=row["run"],
                group=row["group"],
                assay=tuple(source.REGIONS)[j],
                method=k,
                assigned=assigned,
                kept=kept,
                marks=marks,
                down=float(marks / (7 * kept)),
                residual_marks=background,
                residual_calls=support,
                residual=float(background / support),
                profile="|".join(map(str, values[5:])),
            )
        )
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--directory", type=Path)
    src.add_argument("--download", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    ref = source.get_bytes(
        args.directory / source.REF.split("/")[-1] if args.directory else None,
        source.REF,
    )
    out = []
    for r in library_table():
        if r["study"] == "costa":
            out.extend(recount_pair(r, ref, *recount.pair(r, args.directory)))
    table("spike_reads", out, args.write, directory=OUT)
    for k in METHODS:
        a, b, c, d = [r["down"] for r in out if r["method"] == k]
        print(
            k,
            "reporter",
            f"{c - a:+.2%}",
            "control",
            f"{d - b:+.2%}",
            "difference",
            f"{c - a - d + b:+.2%}",
        )


if __name__ == "__main__":
    main()
