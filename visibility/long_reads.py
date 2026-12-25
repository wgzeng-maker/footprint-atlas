"""Audit what shared-coordinate filtering alone could remove from the mouse ONT panel.

Each alternative nucleotide changes only the eligibility of the edited base
and its immediate neighbors. Keep the observed row fixed throughout.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import sys
import numpy as np

from records_io import INPUT, OUTPUT, ROOT, check, write_csv, read_csv

sys.path.insert(0, str(ROOT.parent / "reliability"))
from boundaries import spans  # noqa: E402
from records import DATA, FASTA, content, coord, read  # noqa: E402
from project import panel, pinned, published  # noqa: E402

GROUPS = ("active", "background")
A, C, G, T = map(ord, "ACGT")
BASES = np.array([A, C, G, T], dtype=np.uint8)[:, None]
FIRST = 512
LENGTH = 1024


def get_sequences(fasta):
    dna = {
        r.split()[0]: "".join(r.split()[1:]).upper()
        for r in content(FASTA, fasta, False).decode().split(">")[1:]
    }
    for group in GROUPS:
        for w in read(DATA / (group + ".bin.gz")):
            chrom, start, stop = coord(w.info["demo"])
            check(stop - start == 2114, "Wrong interval")
            left = start + 33 + FIRST - 2
            yield group, w.key, dna[chrom][left : left + LENGTH + 4]


def context(left, center, right):
    # 1 = GpC only, 2 = CpG only, 3 = both. Zero is ineligible.
    return (center == C) * (
        (left == G).astype(np.uint8) + 2 * (right == G).astype(np.uint8)
    )


def geometry(seq):
    """For each substitution, list losses and count gains or enzyme-context changes.

    seq has two flanking bases on each side of the target interval. A change
    in eligibility outside the central interval is ignored.
    """
    check(
        len(seq) >= 5 and set(seq) <= set("ACGT"),
        "Expected unambiguous DNA with flanks",
    )
    s = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    ll, prev, x, r, rr = s[:-4], s[1:-3], s[2:-2], s[3:-1], s[4:]
    old = [context(ll, prev, x), context(prev, x, r), context(x, r, rr)]
    new = [context(ll, prev, BASES), context(prev, BASES, r), context(BASES, r, rr)]
    old[0][0] = old[2][-1] = 0
    new[0][:, 0] = new[2][:, -1] = 0
    edited = BASES != x
    gains = np.zeros(edited.shape, dtype=np.uint8)
    changed = np.zeros_like(gains)
    lost = np.zeros_like(gains)
    for bit, (a, b) in enumerate(zip(old, new, strict=True)):
        gains += (a == 0) & (b > 0)
        changed += (a > 0) & (b > 0) & (a != b)
        lost += ((a > 0) & (b == 0)).astype(np.uint8) << bit
    # A target is lost through replacing its C or removing its sole G neighbor.
    # Directly calculate all alternatives before combining identical loss masks.
    codes = lost.max(axis=0)
    check(np.all((~edited) | (lost == codes)), "Alternative-dependent loss list")
    check(
        not np.any((codes & 2 > 0) & (codes != 2)),
        "A deleted C cannot simultaneously be a G flank",
    )
    return edited, old[1], codes, gains, changed


def positions(i, code):
    return tuple(i + d for d in (-1, 0, 1) if code & (1 << (d + 1)))


def verify_blocks(matrix, p, removed, entries):
    """Compare the original and filtered lists on the very same native rows."""
    if not entries:
        return
    # Run the original classifier on actual full rows with and without the columns.
    rows = sorted({r[1] for r in entries})
    row_index = {r: i for i, r in enumerate(rows)}
    keep = ~np.isin(p, removed)
    index = np.cumsum(keep) - 1
    original = matrix[rows, :]
    short = original[:, keep]
    before = published(original, p)
    after = published(short, p[keep])
    for i, row, left, right, b, c in entries:
        u = row_index[row]
        check(
            before[u, left] == before[u, right] == 3
            and 0 in original[u, left : right + 1],
            "Unexpected original labels",
        )
        l1, r1 = index[left], index[right]
        check(np.all(short[u, l1 : r1 + 1] == 1), "Interior mark survived deletion")
        joined = int(after[u, l1] == after[u, r1] == 3)
        yield i, row, left, right, b, c, joined


def measure(seq, w):
    edited, reference, codes, gains, changed = geometry(seq)
    check(len(seq) == LENGTH + 4, "Bad context length")
    p = w.p.astype(int)
    check(
        np.array_equal(p, np.flatnonzero(reference) + FIRST),
        "Reference criteria changed",
    )
    check(
        np.array_equal(panel.assay(seq, 2, LENGTH + 2) + FIRST - 2, p),
        "Original eligibility disagrees",
    )
    check(
        np.array_equal(w.gc, (reference[p - FIRST] & 1) > 0), "GpC membership changed"
    )
    at = reference > 0
    drop = codes > 0
    two = codes == 5

    def count(x):
        return int(np.count_nonzero(x))

    stat = Counter(
        windows=1,
        rows=len(w.x),
        edits=count(edited),
        at_target=3 * count(at),
        any_loss=3 * count(drop),
        neighbor_loss=3 * count(drop & ~at),
        two_lost=3 * count(two),
        gain_only=count((gains > 0) & ~drop),
        loss_only=count((gains == 0) & edited & drop),
        loss_gain=count((gains > 0) & drop),
        same_list=count((gains == 0) & edited & ~drop),
        same_list_changed_context=count((gains == 0) & (changed > 0) & ~drop),
    )
    check(
        stat["any_loss"] == stat["at_target"] + stat["neighbor_loss"],
        "Wrong loss grouping",
    )
    check(
        stat["edits"]
        == sum(stat[f] for f in ("same_list", "gain_only", "loss_only", "loss_gain")),
        "Bad edit counts",
    )
    blocks = defaultdict(list)
    touched = set()
    for row, a, b, c, d, size in spans(w.x, p):
        if size < 70:
            continue
        stat["breaks"] += 1
        stat["single_mark"] += int(c == b + 1)
        stat["two_marks"] += int(c == b + 2)
        if c - b > 2:
            continue
        # No outside site can remove the first separator. If two sites are
        # removed, both must lie either side of a common G.
        first = p[b]
        for i in range(max(first - 1, FIRST), min(first + 2, FIRST + LENGTH)):
            removed = positions(i, int(codes[i - FIRST]))
            if not removed or not all(q in removed for q in p[b:c]):
                continue
            left = next(
                (h for h in range(b - 1, a - 1, -1) if p[h] not in removed), None
            )
            right = next((h for h in range(c, d) if p[h] not in removed), None)
            if left is None or right is None:
                stat["lost_anchor_edits"] += 3
                continue
            blocks[removed].append((i, row, left, right, b, c))
            touched.add((row, b))
    stat["breaks_with_anchors"] = len(touched)
    events = []
    for removed, entries in blocks.items():
        for i, row, left, right, b, c, joined in verify_blocks(
            w.x, p, removed, entries
        ):
            events.append(
                (
                    i,
                    seq[i - FIRST + 2],
                    "|".join(map(str, removed)),
                    int(w.index[row]),
                    "|".join(map(str, p[b:c])),
                    int(p[left]),
                    int(p[right]),
                    joined,
                )
            )
    passed = [e for e in events if e[-1]]
    affected = {e[0] for e in passed}
    stat["hidden_edits"] = 3 * len(affected)
    stat["hidden_neighbor_edits"] = 3 * sum(not at[i - FIRST] for i in affected)
    stat["hidden_two_lost_edits"] = 3 * sum(int(two[i - FIRST]) for i in affected)
    stat["hidden_breaks"] = len({(e[3], e[4]) for e in passed})
    stat["hidden_multi_breaks"] = len({(e[3], e[4]) for e in passed if "|" in e[4]})
    stat["hidden_reads"] = len({e[3] for e in passed})
    stat["incidences"] = 3 * len(passed)
    stat["other_relabels"] = 3 * (len(events) - len(passed))
    stat["windows_hit"] = int(bool(passed))
    stat["hidden_by_neighbor"] = len({(e[3], e[4]) for e in passed if e[1] == "G"})
    return stat, sorted(events)


def analyze(out, inputs=INPUT):
    pinned()
    seqs = {
        (r["group"], r["region"]): r["context"]
        for r in read_csv(inputs / "contexts.csv.gz")
    }
    windows = []
    cases = []
    totals = defaultdict(Counter)
    for group in GROUPS:
        for w in read(DATA / (group + ".bin.gz")):
            stats, events = measure(seqs.pop((group, w.key)), w)
            totals[group].update(stats)
            totals["all"].update(stats)
            windows.append((group, w.key, stats))
            cases.extend((group, w.key, *e) for e in events)
    check(not seqs, "Unmatched contexts")
    check(
        (totals["all"]["breaks"], totals["all"]["single_mark"]) == (51496, 13501),
        "Original break count changed",
    )
    keys = sorted(totals["all"])
    write_csv(
        out / "ont_windows.csv.gz",
        "group region " + " ".join(keys),
        ((g, k, *(int(c[f]) for f in keys)) for g, k, c in windows),
    )
    write_csv(
        out / "ont_summary.csv",
        "group " + " ".join(keys),
        ((g, *(int(c[f]) for f in keys)) for g, c in sorted(totals.items())),
    )
    write_csv(
        out / "ont_events.csv.gz",
        "group region edit_position ref dropped read separator left right joined",
        cases,
    )
    return totals


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--fasta",
        type=Path,
        help="Optional pinned demo.fa to regenerate the minimal sequence cache",
    )
    ap.add_argument("--inputs", type=Path, default=INPUT)
    ap.add_argument("--out", type=Path, default=OUTPUT)
    args = ap.parse_args()
    if args.fasta:
        write_csv(
            args.inputs / "contexts.csv.gz",
            "group region context",
            get_sequences(args.fasta),
        )
    for group, stats in analyze(args.out, args.inputs).items():
        print(group, dict(stats))
