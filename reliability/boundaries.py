"""Count a fully bracketed break once, regardless of how many pairs span it."""

from __future__ import annotations

import argparse
import re
from collections import Counter
from pathlib import Path

import numpy as np

from benchmark import flags
from logic import Label
from project import OUT, panel, pinned
from records import DATA, FILES_BY_GROUP, read
from summaries import sample_stats

# Overlap is intentional. -1 (missing) has byte value 255 and matches neither code.
PATTERN = re.compile(rb"(?=\x00(\x01+)(\x00+)(\x01+)\x00)")
CHOICES = ((60, 1), (70, 1), (80, 1), (70, 2))


def spans(x, p):
    mid = (p[1:] + p[:-1]) / 2
    for r, row in enumerate(x):
        for m in PATTERN.finditer(row.tobytes()):
            a, b = m.span(1)
            c, d = m.span(3)
            left = mid[b - 1] - mid[a - 1] + 1
            right = mid[d - 1] - mid[c - 1] + 1
            yield r, a, b, c, d, min(left, right)


def count(w, reference=True):
    p = w.p
    if w.x.dtype != np.int8:
        raise ValueError("Need signed-byte calls")
    if reference:
        label = Label.prepare(w.x, p)
    totals = {key: np.zeros((len(w.x), 4), np.int64) for key in CHOICES}
    nsite = Counter()
    pairs = Counter()
    first = {}
    for r, a, b, c, d, size in spans(w.x, p):
        if reference:
            pub = bool(label.is_long[r, b - 1] and label.is_long[r, c])
            if pub != (size >= 70):
                raise AssertionError("Long size mismatch")
        left, right = b - a, d - c
        single = c == b + 1
        n = left * right
        for key in CHOICES:
            cutoff, minimum = key
            if size >= cutoff and min(left, right) >= minimum:
                t = totals[key][r]
                t[0] += 1
                t[2] += n
                if single:
                    t[1] += 1
                    t[3] += n
        if not single or size < 70:
            continue
        nsite[b] += 1
        pairs[b] += n
        if b not in first:
            first[b] = (r, a, d)
    stats = []
    for key, u in totals.items():
        c, k = key
        name = f"long{c}_min{k}"
        all_breaks, one, num_pairs, dependent = u.sum(0)
        any_break = u[:, 0] > 0
        per_read = np.divide(u[:, 1], u[:, 0], where=any_break, out=np.zeros(len(u))).sum()
        stats.append(
            flags(w, name)
            | dict(
                reads=len(u),
                with_break=any_break.sum(),
                with_single=(u[:, 1] > 0).sum(),
                per_read=per_read,
                breaks=all_breaks,
                single=one,
                endpoint_pairs=num_pairs,
                dependent=dependent,
            )
        )
    if sum(nsite.values()) != stats[1]["single"] or sum(pairs.values()) != stats[1]["dependent"]:
        raise AssertionError("Site totals disagree")
    return stats, nsite, pairs, first


def representative(w, nsite, pairs, first):
    if not nsite:
        return None
    b = min(nsite, key=lambda k: (-nsite[k], k))
    r, a, d = first[b]
    p = w.p
    return flags(w, "long70_min1") | dict(
        site=p[b],
        n=nsite[b],
        pairs=pairs[b],
        row=w.index[r],
        left=p[a],
        right=p[d - 1],
        before=b - a,
        after=d - b - 1,
        positions=panel.pack(p[a - 1 : d + 1]),
    )


def scan(group, inputs=DATA, out=OUT):
    pinned()
    records = []
    examples = []
    rates = []
    for w in read(inputs / (group + ".bin.gz")):
        if w.info["group"] != group:
            raise ValueError("Wrong archive")
        data, nsite, pairs, first = count(w)
        records.extend(data)
        case = representative(w, nsite, pairs, first)
        if case:
            examples.append(case)
    for c, k in CHOICES:
        mode = f"long{c}_min{k}"
        part = [r for r in records if r["mode"] == mode]
        chrom = [r["chrom"] for r in part]
        for den, fields in (
            ("breaks", ["single"]),
            ("with_break", ["with_single", "per_read"]),
            ("reads", ["with_break", "with_single"]),
            ("endpoint_pairs", ["dependent"]),
        ):
            metrics = [(key + "_of_" + den, key) for key in fields]
            rates.extend(sample_stats(group, mode, den, part, chrom, metrics))
    panel.save(out / (group + "_boundaries.csv.gz"), records)
    panel.save(out / (group + "_boundary_cases.csv.gz"), examples)
    panel.save(out / (group + "_boundary_rates.csv"), rates)
    print(group, len(examples), "regions with a single-site break at 70 bp")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--inputs", type=Path, default=DATA)
    cli.add_argument("--out", type=Path, default=OUT)
    scan(**vars(cli.parse_args()))
