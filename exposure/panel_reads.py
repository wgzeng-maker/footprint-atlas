"""Count short-read patterns on every reporter, assigning designs from the other mate."""

import argparse
import csv
import gzip
import io
import re
from pathlib import Path

import numpy as np
from activation.extract import require
from expression.source import content
from . import panel, reads, recount
from .source import ROOT, REFERENCE

SHORT_GRID = reads.PROBES[reads.PROBES < reads.SHORT]
RULES = {"gapped": (9, 15), "relaxed": (12, 19)}
FILE = ROOT / "patterns.csv.gz"
POWERS = 1 << np.arange(13, -1, -1)


def prepare(ref):
    sequences = reads.templates(ref)
    design = panel.names()
    require(sequences.keys() == design.keys(), "Different reference panel")
    reverse = {v: sequences[k] for k, v in design.items()}
    short = reverse[panel.TARGET][: reads.SHORT].translate(reads.COLLAPSE)
    templates = []
    targets = []
    controls = []
    for d in panel.DESIGNS:
        seq = reverse[d]
        templates.append(seq[-reads.LONG :].translate(reads.COLLAPSE))
        grid = np.array(
            [
                m.start() + 1
                for m in re.finditer(b"GC(?!G)", seq)
                if 32 <= m.start() + 1 <= 601
                and (
                    m.start() + 1 < reads.SHORT
                    or m.start() + 1 >= reads.BP - reads.LONG
                )
            ]
        )
        require(
            np.array_equal(grid[grid < reads.SHORT], SHORT_GRID), "Different short read"
        )
        if d == panel.TARGET:
            require(np.array_equal(grid, reads.PROBES), "Reference mismatch")
        targets.append(grid)
        controls.append(reads.non_targets(seq))
    return short, templates, targets, controls


def nearest(raw, templates, limit=19, margin=4):
    """Exhaustive edit distances, clipped just beyond the ambiguity threshold."""
    from rapidfuzz import process
    from rapidfuzz.distance import Levenshtein

    require(
        0 <= limit and margin >= 1 and limit + margin < 127 and len(templates) > 1,
        "Distance threshold",
    )
    scores = process.cdist(
        raw,
        templates,
        scorer=Levenshtein.distance,
        score_cutoff=limit + margin - 1,
        dtype=np.int8,
    )
    best = scores.argmin(axis=1)
    first = scores[np.arange(len(raw)), best]
    second = np.partition(scores, 1, axis=1)[:, 1]
    keep = np.flatnonzero((first <= limit) & (second - first >= margin))
    return keep, best[keep], first[keep]


def map_batch(lo, hi, short, templates):
    from edlib import align

    high = [s.translate(reads.COLLAPSE) for s in hi]
    idx, design, cost = nearest(high, templates)
    row = np.zeros((len(idx), reads.BP), dtype=np.uint8)
    dist = np.full(len(idx), 13, dtype=np.int8)
    for j, i in enumerate(idx):
        s = align(lo[i].translate(reads.COLLAPSE), short, k=12, task="path")
        if s["editDistance"] < 0:
            continue
        h = align(high[i], templates[design[j]], k=19, task="path")
        require(h["editDistance"] == cost[j], "Aligners disagree")
        dist[j] = s["editDistance"]
        row[j, : reads.SHORT] = reads.as_array(
            reads.restore(lo[i], s["cigar"], reads.SHORT)
        )
        row[j, -reads.LONG :] = reads.as_array(
            reads.restore(hi[i], h["cigar"], reads.LONG)
        )
    return row, design, dist, cost


def accumulate(bucket, a, grid, neutral):
    """One mask for the common segment. Track all assigned rows in the bounds."""
    controls = a[:, neutral]
    ok, keep = reads.conversion(controls)
    markers = a[keep][:, grid]
    valid = (markers == reads.C) | (markers == reads.T)
    complete = valid[:, :14].all(axis=1)
    valid_d = valid[:, :7]
    short = markers[complete, :14]
    code = (short == reads.C) @ POWERS
    non = neutral < reads.SHORT
    counts = np.array(
        [
            len(a),
            len(markers),
            valid.all(axis=1).sum(),
            len(short),
            (markers[:, :7] == reads.C).sum(),
            valid_d.sum(),
            (controls[keep][:, non] == reads.C).sum(),
            ok[keep][:, non].sum(),
            (controls[keep][:, ~non] == reads.C).sum(),
            ok[keep][:, ~non].sum(),
        ],
        dtype=np.int64,
    )
    bucket[0][:] += counts
    # A dense vector during the run, sparse sorted frequencies in the archive.
    np.add.at(bucket[1], code, 1)


FIELDS = (
    "assigned",
    "converted",
    "all_complete",
    "short_complete",
    "down_marks",
    "down_calls",
    "residual_short",
    "neutral_short",
    "residual_long",
    "neutral_long",
)


def analyze(row, first, second, ref, *, observe=None):
    short, templates, targets, controls = prepare(ref)
    records = {
        (i, k): (
            np.zeros(len(FIELDS), dtype=np.int64),
            np.zeros(1 << 14, dtype=np.int64),
        )
        for i in range(len(templates))
        for k in RULES
    }
    count = 0
    for a, b in reads.batches(io.BytesIO(first), io.BytesIO(second), batch=16384):
        count += len(a)
        raw, index, low, high = map_batch(a, b, short, templates)
        for k, (n, m) in RULES.items():
            eligible = (low <= n) & (high <= m)
            for i in np.unique(index[eligible]):
                use = (index == i) & eligible
                selected = raw[use]
                accumulate(records[i, k], selected, targets[i], controls[i])
                if observe is not None:
                    observe(int(i), k, selected, targets[i], controls[i])
    require(count == int(row["pairs"]), "Library size")
    out = []
    for (i, k), (stats, h) in records.items():
        bg, n = panel.DESIGNS[i]
        nz = np.flatnonzero(h)
        require(h.sum() == stats[3], "Read totals")
        out.append(
            dict(
                run=row["run"],
                method=k,
                background=bg,
                sites=n,
                **dict(zip(FIELDS, stats, strict=True)),
                codes="|".join(map(str, nz)),
                counts="|".join(map(str, h[nz])),
            )
        )
    return out


def stored():
    with gzip.open(FILE, "rt", encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def finish(rows, write=False):
    require(
        len(rows) == len(panel.libraries()) * len(RULES) * len(panel.DESIGNS),
        "Panel size",
    )
    raw = content(rows)
    if write:
        FILE.write_bytes(gzip.compress(raw, mtime=0))
    require(raw == gzip.decompress(FILE.read_bytes()), "Pattern recount differs")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--directory", type=Path)
    src.add_argument("--download", action="store_true")
    p.add_argument("--run")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    inputs = panel.libraries()
    if args.run:
        inputs = [x for x in inputs if x["run"] == args.run]
        require(
            len(inputs) == 1 and not args.write,
            "Need a known single run without --write",
        )
    ref = (
        recount.download(REFERENCE)
        if args.download
        else (args.directory / "opJS45.amplicon.fa").read_bytes()
    )
    saved = stored() if not args.write else []
    out = []
    for x in inputs:
        part = analyze(x, *recount.pair(x, args.directory), ref)
        if not args.write:
            require(
                content(part) == content([r for r in saved if r["run"] == x["run"]]),
                "Pattern mismatch",
            )
        print(x["run"], "checked", flush=True)
        out.extend(part)
    if not args.run:
        finish(out, args.write)


if __name__ == "__main__":
    main()
