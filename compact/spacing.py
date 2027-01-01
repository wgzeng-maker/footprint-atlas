"""Count non-overlapping readouts and check original CTCF proximity in repeated edits."""

import argparse
from collections import defaultdict
from itertools import combinations
from math import log2
import re

from triage.flags import data, emit, require
from .reuse import METHODS, coordinates
from .side_scores import success
from .study import OUT

ROOT = OUT.parent.parent


def offset(edit):
    return int(edit.split("-")[1][1:-1])


def largest(group, gap, include_edits):
    """Maximum compatible subset, number of ties and first witness in ID order."""
    edits = tuple(sorted(group))
    require(0 < len(edits) <= 16 and gap >= 0, "Small archive comparison only")
    conflicts = set()
    for a, b in combinations(edits, 2):
        x, y = group[a], group[b]
        if include_edits:
            x, y = x + (offset(a),), y + (offset(b),)
        if offset(a) == offset(b) or min(abs(i - j) for i in x for j in y) <= gap:
            conflicts.add((a, b))
    for k in range(len(edits), 0, -1):
        winners = [
            s
            for s in combinations(edits, k)
            if conflicts.isdisjoint(combinations(s, 2))
        ]
        if winners:
            return winners[0], len(winners)
    raise ArithmeticError("Missing one-item set")


def comparisons(groups):
    for method in METHODS:
        for include in (False, True):
            for gap in (0, 5, 10, 20, 50):
                ties, selected = 1, []
                for window, group in sorted(groups[method].items()):
                    require(all(e[:3] == window for e in group), "Mixed windows")
                    keep, k = largest(group, gap, include)
                    ties *= k
                    selected.extend(keep)
                yield dict(
                    method=method,
                    include_edits=int(include),
                    gap=gap,
                    maximum=len(selected),
                    ties=ties,
                    witness="|".join(selected),
                )


def matrix():
    """Same column convention and half-count as hidden/motif.py, in Python."""
    lines = (ROOT / "hidden/MA0139.1.txt").read_text().splitlines()
    require(
        lines[0].startswith(">MA0139.1") and "".join(x[0] for x in lines[1:]) == "ACGT",
        "Profile labels",
    )
    rows = [[int(x) + 0.5 for x in re.findall(r"\d+", line)] for line in lines[1:]]
    require(all(len(r) == 19 for r in rows), "CTCF width")
    return [
        dict(zip("ACGT", [log2(4 * z / sum(col)) for z in col], strict=True))
        for col in zip(*rows, strict=True)
    ]


def profile(sequence, pwm):
    for j in range(len(sequence) - len(pwm) + 1):
        text = sequence[j : j + len(pwm)]
        if set(text) - set("ACGT"):
            continue
        reverse = text.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        for strand, key in (("+", text), ("-", reverse)):
            yield j + 510, strand, sum(col[b] for col, b in zip(pwm, key, strict=True))


def annotations(edits):
    labels = {
        r["region"]: r["window"] for r in data(ROOT / "support/provenance/recount.csv")
    }
    seqs = {
        labels[r["region"]]: r["context"]
        for r in data(ROOT / "visibility/inputs/contexts.csv.gz")
        if r["group"] == "active" and r["region"] in labels
    }
    ref = {r["edit"]: r for r in data(ROOT / "hidden/results/primary.csv")}
    pwm = matrix()
    profiles = {w: list(profile(seqs[w], pwm)) for w in {e[:3] for e in edits}}
    for edit in sorted(edits):
        w = edit[:3]
        i = offset(edit)
        r = ref[edit]
        require(
            len(seqs[w]) == 1028 and seqs[w][i - 510] == edit[4], "Inconsistent context"
        )
        a, s, z = max(
            (t for t in profiles[w] if t[0] <= i < t[0] + 19), key=lambda t: t[2]
        )
        require(
            a == int(r["motif_start"])
            and s == r["strand"]
            and abs(z - float(r["wt_bits"])) < 1e-6,
            "Motif mismatch",
        )
        near = [
            (max(a - i, i - a - 18, 0), -score, a, strand)
            for a, strand, score in profiles[w]
            if score >= 12
        ]
        row = dict(
            edit=edit,
            methods="|".join(sorted(edits[edit])),
            overlapping_start=a,
            overlapping_strand=s,
            overlapping_score=r["wt_bits"],
            edited_score=r["edit_bits"],
            prior=r["prior"],
            matches=len(near),
            distance="",
            nearest_start="",
            nearest_strand="",
            nearest_score="",
        )
        if near:
            dist, loss, pos, label = min(near)
            row.update(
                distance=dist,
                nearest_start=pos,
                nearest_strand=label,
                nearest_score=f"{-loss:.6f}",
            )
        yield row


def run(write=False):
    groups = defaultdict(lambda: defaultdict(dict))
    hits = defaultdict(list)
    for row in data(OUT / "side_control.csv") + data(OUT / "side_odds.csv"):
        method, e = row["method"], row["edit"]
        if method in METHODS and success(row, 10):
            groups[method][e[:3]][e] = coordinates(row)
            hits[e].append(method)
    rows = list(comparisons(groups))
    for r in rows:
        if not r["include_edits"] and r["gap"] in (0, 20):
            print(r)
    emit("side_spacing.csv", rows, write, OUT)
    emit("side_motifs.csv", annotations(hits), write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
