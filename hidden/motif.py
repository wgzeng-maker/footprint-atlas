"""Exploratory local CTCF score at affected placements. See DATA.md for limits."""

import re

import numpy as np
from saved import HERE, verify


def matrix():
    path = HERE / "MA0139.1.txt"
    verify(path, "620a615d5b2c106e80c2e2cb41fac72c0d516e1c186c54e61295e5752dcebd83")
    counts = (
        np.array(
            [
                list(map(int, re.findall(r"\d+", line)))
                for line in path.read_text().splitlines()[1:]
            ]
        )
        + 0.5
    )
    return np.log2(4 * counts / counts.sum(axis=0))


def annotation(sequence, edit, pwm):
    alt = list(sequence)
    where = set()
    for change in edit.split("+"):
        i = int(change[1:-1]) - 510
        if i < 18 or i >= len(alt) - 18:
            return dict(motif_status="edge")
        if sequence[i] != change[0] or i in where:
            raise ValueError("Incorrect original nucleotide")
        alt[i] = change[-1]
        where.add(i)
    if any(set(sequence[i - 18 : i + 19]) - set("ACGT") for i in where):
        return dict(motif_status="ambiguous")
    scores = []
    for j in sorted({k for i in where for k in range(i - 18, i + 1)}):
        for strand in ("+", "-"):

            def score(s):
                idx = ["ACGT".index(b) for b in s[j : j + 19]]
                if strand == "-":
                    idx = [3 - v for v in reversed(idx)]
                return pwm[idx, np.arange(19)].sum()

            scores.append((score(sequence), j + 510, strand, score(alt)))
    original, pos, strand, after = max(scores, key=lambda row: row[0])
    return dict(
        motif_status="scored",
        motif_start=pos,
        strand=strand,
        wt_bits=original,
        edit_bits=after,
        edit_best=max(s[3] for s in scores),
        prior=int(original >= 12 and original - after >= 3),
    )
