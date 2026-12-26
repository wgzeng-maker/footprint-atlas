"""Recount which changes the assay grid allowed within each historical motif match."""

import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
from hashlib import sha256
from math import log2
import re
from statistics import mean, median

from footprint_atlas.core import check
from activation.tables import table
from . import design, compare

SCORES = {
    "MA0039.4": "3763abf39e6a4ac9d062b92abe91ff7175256acbad0b6ba173e959a05d8c831d",
    "MA0079.5": "48f493cb08d94295a9bb0fc2603b09ec4cd7ceab0d861adc20e005ca00f6511a",
    "MA0095.3": "61744852eece33eb7af9d08f244c93c6b3de08259f564ae3b06ccb53e7245dcb",
    "MA0139.1": "620a615d5b2c106e80c2e2cb41fac72c0d516e1c186c54e61295e5752dcebd83",
    "MA0142.1": "d6f19dbcc3d0edfa2e4e3e38d7c09c1562c7f45024e1b98ce7b8af7507e6c3ad",
    "MA0143.4": "342a2f28b78ddca4ca1d158da49f3befbf0b232bca36ac44fa2e9e0f8201fb81",
    "MA0144.2": "330a0348f25a89b9120e10c7a95af6348a2d7777794200da41a4dcdb0cd17c02",
}
ALPHABET = "ACGT"
START = 510


def matrices():
    scores = {}
    for accession, digest in SCORES.items():
        base = (
            design.HERE.parent / "hidden"
            if accession == "MA0139.1"
            else design.HERE / "profiles"
        )
        raw = (base / (accession + ".txt")).read_bytes()
        check(sha256(raw).hexdigest() == digest, "Unexpected JASPAR matrix")
        header, *data = raw.decode("ascii").splitlines()
        original, label = header.split()
        check(
            original == ">" + accession and "".join(q[0] for q in data) == ALPHABET,
            "JASPAR labels",
        )
        freq = [list(map(float, re.findall(r"[\d.]+", s))) for s in data]
        values = [
            {
                c: log2(4 * (x + 0.5) / (sum(t) + 2))
                for c, x in zip(ALPHABET, t, strict=True)
            }
            for t in zip(*freq, strict=True)
        ]
        scores[label + "+"] = values
        scores[label + "-"] = [
            dict(zip(ALPHABET, reversed(v.values()), strict=True))
            for v in reversed(values)
        ]
    return scores


def contexts():
    source = design.HERE.parent / "visibility/inputs/contexts.csv.gz"
    check(
        sha256(source.read_bytes()).hexdigest()
        == "270f34036e943e06deec84f4aba328e83f634e320772b68b0f2b35649700574d",
        "Unknown contexts",
    )
    ids = {r["region"]: r["window"] for r in design.assignments()}
    out = {}
    with gzip.open(source, "rt", encoding="ascii") as f:
        for r in csv.DictReader(f):
            if r["group"] == "active" and r["region"] in ids:
                name = ids[r["region"]]
                check(
                    name not in out and len(r["context"]) == 1028,
                    "Invalid reference crop",
                )
                out[name] = r["context"]
    check(len(out) == 110, "Missing reference")
    return out


def targets(dna):
    return {
        j
        for j in range(1, len(dna) - 1)
        if dna[j] == "C" and (dna[j - 1] == "G" or dna[j + 1] == "G")
    }


def category(dna, index, alt):
    check(2 <= index < len(dna) - 2, "Insufficient local context")
    crop = dna[index - 2 : index + 3]
    before = targets(crop)
    after = targets(crop[:2] + alt + crop[3:])
    if before == after:
        return "preserved"
    if before < after:
        return "adds"
    if after < before:
        return "loses"
    return "both"


def full_inputs(fasta, crops):
    raw = fasta.read_bytes()
    check(
        sha256(raw).hexdigest()
        == "0721d39ede018f6c26aa1fea7ac9142602d42131f313d52ca3119a743fb7d08b",
        "Expected the pinned demo.fa",
    )
    ref = {
        row.split()[0]: "".join(row.split()[1:]).upper()
        for row in raw.decode("ascii").split(">")[1:]
    }
    active = design.HERE.parent / "reliability/inputs/active.bin.gz"
    check(
        sha256(active.read_bytes()).hexdigest()
        == "e23c3bcddf027bbef47e64ccb340aa8a78da37477d9b733a9d0fb96f0a392846",
        "Unknown interval mapping",
    )
    lookup = {r["region"]: r["window"] for r in design.assignments()}
    sequences = {}
    with gzip.open(active, "rb") as stream:
        while line := stream.readline():
            record = json.loads(line)
            info = record["info"]
            stream.read((info["rows"] * len(record["p"]) + 3) // 4)
            if info["region"] not in lookup:
                continue
            identifier = lookup[info["region"]]
            chrom, lo, _ = re.split("[:-]", info["demo"])
            start = int(lo) + 32
            dna = ref[chrom][start : start + 2048]
            check(
                len(dna) == 2048 and dna[START : START + 1028] == crops[identifier],
                "Reference alignment",
            )
            sequences[identifier] = dna
    check(set(sequences) == set(crops), "Incomplete full reference")
    return sequences


def inventory(dna, r, role, pwm, start=START):
    left = role == "A"
    motif = r["motif" if left else "second"]
    offset = int(r["start" if left else "start_b"]) - start
    score = float(r["bits" if left else "bits_b"])
    matrix = pwm[motif]
    h = sum(col[dna[offset + j]] for j, col in enumerate(matrix))
    check(abs(h - score) < 0.000051, "Original match score")
    read = targets(dna)
    alternatives = []
    for j, col in enumerate(matrix):
        k = j + offset
        for b in ALPHABET:
            if dna[k] != b:
                alternatives.append((col[dna[k]] - col[b], k, b, category(dna, k, b)))
    loss, k, b, _ = max(q for q in alternatives if q[-1] == "preserved")
    check(
        abs(loss - float(r["loss_" + role])) < 1e-9
        and r[role] == f"{dna[k]}{k + start}{b}",
        "Historical choice differs",
    )
    verified = None
    if left:
        verified = offset - 100 >= 2
        if verified:
            u = next(
                q
                for q in range(offset - 100, offset - 40)
                if dna[q] == dna[k] and category(dna, q, b) == "preserved"
            )
            check(r["outside"] == f"{dna[u]}{u + start}{b}", "Upstream choice differs")
    highest = max(row[0] for row in alternatives)
    tally = Counter(q[3] for q in alternatives)
    stats = {}
    for key, test in (
        ("direct", lambda val, i: i in read),
        ("loss", lambda val, i: val > 0),
        ("three", lambda val, i: val >= 3),
    ):
        subset = [q for q in alternatives if test(q[0], q[1])]
        stats[key] = len(subset)
        stats[key + "_kept"] = sum(q[-1] == "preserved" for q in subset)
    return dict(
        window=r["window"],
        panel=r["panel"],
        design=r["design"],
        role=role,
        motif=motif,
        offset=offset + start,
        bases=len(matrix),
        total=len(alternatives),
        **{k: tally[k] for k in ("preserved", "adds", "loses", "both")},
        **stats,
        all_maxima_lost=int(highest - loss > 1e-10),
        best=highest,
        kept_best=loss,
        gap=highest - loss,
        full_upstream=int(verified) if left else None,
    )


def summarize(rows):
    unique = {}
    groups = {}
    for r in rows:
        unique[r["window"], r["motif"], r["offset"]] = r
        groups.setdefault(r["panel"] + "_" + r["role"], []).append(r)
    groups["unique"] = list(unique.values())
    for k, group in groups.items():
        yield dict(
            group=k,
            matches=len(group),
            windows=len({r["window"] for r in group}),
            **{
                x: sum(r[x] for r in group)
                for x in "bases total preserved adds loses both direct direct_kept loss loss_kept three three_kept all_maxima_lost".split()
            },
            mean_gap=mean(r["gap"] for r in group),
            median_gap=median(r["gap"] for r in group),
            largest_gap=max(r["gap"] for r in group),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--fasta",
        type=Path,
        help="Optional full demo.fa to verify upstream positions beyond the crop",
    )
    args = parser.parse_args()
    pwm = matrices()
    dna = contexts()
    rows = [
        inventory(dna[r["window"]], r, role, pwm)
        for r in design.load()
        for role in ("A", "B")
        if r[role]
    ]
    summary = list(summarize(rows))
    if args.fasta:
        full = full_inputs(args.fasta, dna)
        for r in design.load():
            entry = inventory(full[r["window"]], r, "A", pwm, start=0)
            check(entry["full_upstream"] == 1, "Upstream interval unavailable")
        print("All 117 upstream assignments verified against the full reference")
    table("inventory", rows, args.write, directory=compare.OUT)
    table("opportunities", summary, args.write, directory=compare.OUT)
    print(
        len(rows),
        "historical assignments checked,",
        sum(t["full_upstream"] == 1 for t in rows),
        "complete upstream search intervals",
    )


if __name__ == "__main__":
    main()
