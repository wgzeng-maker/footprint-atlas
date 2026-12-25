"""Targeted, complete central-window GM12878 extraction for the matched test."""

import argparse
from collections import Counter
import hashlib
import io
import json
from pathlib import Path

import numpy as np

import ranges
from sources import cache_root, local_write, require, sha

DECODER_SHA = "f29e3c25c579a19807a2694c9cf43cac43d99aa151371340c75fc5fa48e8e809"


def digest(x):
    return hashlib.sha256(x.encode()).hexdigest()


def matched(row, x, sequence, audit):
    """Call the authors' decoder on the overlap, clipping coordinates to the local reference.

    A missing base or mismatched base is -1. The focal base is masked on
    both sides. The caller receives the reference in this window only.
    """
    import fiberbam_to_calls as decoder

    query = row.query_sequence.upper()
    coords = decoder.query_to_ref(row.cigarstring, row.reference_start)
    require(len(query) == len(coords), "Read length mismatch")
    if audit:
        independent = row.get_reference_positions(full_length=True)
        require(
            coords.tolist() == [x if x is not None else -1 for x in independent],
            "CIGAR decoding mismatch",
        )
    coords[coords < 0] = -1
    start = x - 1024
    inside = (coords >= start) & (coords < start + 2048)
    coords[~inside] = -1
    coords[inside] -= start
    at_center = np.flatnonzero(coords == 1024)
    center = query[at_center[0]] if len(at_center) else "-"
    mm = row.get_tag("MM")
    ml = np.asarray(row.get_tag("ML"), dtype=np.int64)
    ref = np.frombuffer(sequence.encode(), dtype=np.uint8)
    indices = decoder.aligned_span(coords)
    require(indices is not None, "No aligned positions")
    _, a, b = indices
    if a > 512 or b < 1536:
        return None
    row_calls = decoder.molecule_row(query, coords, row.is_reverse, mm, ml, ref, 230)
    calls = row_calls[512 - a : 1536 - a].astype(np.int8) - 1
    require(len(calls) == 1024, "Truncated extraction")
    if audit:
        # Compare the upstream MM parser with htslib without using any allele outcomes.
        prob, known = decoder.m6a_query_calls(query, row.is_reverse, mm, ml)
        parsed = row.modified_bases
        require(parsed is not None, "htslib failed to decode modification tags")
        external = np.full(len(coords), -1, dtype=int)
        for (_, _, mod), entries in parsed.items():
            if mod == "a":
                for pos, value in entries:
                    external[pos] = max(external[pos], value)
        require(np.array_equal(prob, external), "ML decoder disagreement")
        direct = np.full(1024, -1, dtype=np.int8)
        bases = np.frombuffer(query.encode(), dtype=np.uint8)
        q = np.flatnonzero((coords >= 512) & (coords < 1536) & known)
        r = coords[q]
        ok = (ref[r] == bases[q]) & np.isin(ref[r], [65, 84])
        direct[r[ok] - 512] = (external[q[ok]] < 230).astype(np.int8)
        require(np.array_equal(direct, calls), "Call disagreement")
    calls[512] = -1
    return center, calls


def extract(rows, x, seq, alt, audit=False):
    import fiberbam_to_calls as decoder

    require(sha(Path(decoder.__file__)) == DECODER_SHA, "Use the pinned author decoder")
    counts = Counter()
    out = []
    unique = set()
    for r in rows:
        counts["overlap"] += 1
        if r.flag & decoder.EXCLUDE_FLAGS or r.mapping_quality < 20:
            continue
        counts["quality"] += 1
        if r.reference_start > x - 512 or r.reference_end < x + 512:
            continue
        if not r.has_tag("MM") or not r.has_tag("ML") or not r.query_sequence:
            continue
        ans = matched(r, x, seq, audit)
        if ans is None:
            continue
        counts["span"] += 1
        focal, calls = ans
        version = 0 if focal == seq[1024] else 1 if focal == alt else -1
        hp = int(r.get_tag("HP")) if r.has_tag("HP") else 0
        require(hp in (0, 1, 2), "Unexpected HP tag")
        # Short identifiers below remain in the local cache only.
        key = digest(r.query_name)
        require(key not in unique, "Repeated primary molecule")
        unique.add(key)
        out.append((key, version, hp, int(r.mapping_quality), int(r.is_reverse), calls))
    require(out, "No usable central reads")
    names, v, hp, mq, rev, calls = zip(*sorted(out), strict=True)
    return dict(
        counts=np.array([counts[k] for k in ("overlap", "quality", "span")]),
        sequence=np.array(seq),
        alt=np.array(alt),
        keys=np.array(names),
        version=np.array(v),
        hp=np.array(hp),
        mapq=np.array(mq),
        rev=np.array(rev),
        calls=np.stack(calls),
    )


def agreement(data):
    """Return counts, orientation and HP agreement within focal base groups."""
    hp = data["hp"]
    allele = data["version"]
    tab = np.array(
        [[((hp == h) & (allele == v)).sum() for h in (1, 2)] for v in (0, 1)]
    )
    orientation = (
        np.array([1, 2])
        if np.trace(tab) >= np.trace(tab[:, ::-1])
        else np.array([2, 1])
    )
    score = tab[[0, 1], orientation - 1] / np.maximum(1, tab.sum(axis=1))
    return tab, orientation, score


def summary(data):
    tab, orient, score = agreement(data)
    return [
        *data["counts"],
        *(tab.sum(axis=1)),
        *(round(float(x), 4) for x in score),
        int(np.median((data["calls"] >= 0).sum(axis=1))),
    ]


def readback(d, key):
    with np.load(d / (key + ".npz"), allow_pickle=False) as a:
        return dict(a)


def stage(d, dev, refresh=False, holdout=False):
    names = json.loads((d / "cohort.json").read_text())
    seen = set()
    if holdout:
        require(not dev, "Holdout must use test chromosomes")
        for key, *_ in names:
            seen.update(readback(d, key)["keys"])
        names = json.loads((d / "holdout.json").read_text())
    selected = [row for row in names if (row[1] == "chr20") == dev]
    stage_selected(d, selected, audit=dev, refresh=refresh, seen=seen)


def stage_selected(d, names, *, audit=False, refresh=False, seen=None):
    """Extract only the selected regions, checking molecule identity across the set."""
    seen = set() if seen is None else seen
    ref, idx = None, None
    for key, c, x, a, b in names:
        loc = d / (key + ".npz")
        if loc.is_file() and not refresh:
            data = readback(d, key)
            require(
                str(data["site_sha"]) == digest(f"{c}:{x}:{a}:{b}"),
                "Wrong cached window",
            )
        else:
            if ref is None:
                ref, idx = ranges.Reference(), ranges.index(d)
            seq = ref.window(c, x)
            require(seq[1024] == a, "Reference disagreement")
            reads, size = ranges.records(*idx, c, x - 1024, x + 1024)
            if audit:
                early, extra = ranges.records(*idx, c, x - 1024, x + 1024, earlier=True)
                require(
                    [r.to_string() for r in reads] == [r.to_string() for r in early],
                    "Different window after moving tile",
                )
                size += extra
            data = extract(reads, x, seq, b, audit=audit)
            data.update(
                site_sha=np.array(digest(f"{c}:{x}:{a}:{b}")), transfer=np.array(size)
            )
            stream = io.BytesIO()
            np.savez_compressed(stream, **data)
            local_write(loc, stream.getvalue())
        require(
            not seen.intersection(data["keys"]), "Repeated molecule in another region"
        )
        seen.update(data["keys"])
        print(key, *summary(data), "MiB", int(data["transfer"]) >> 20, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("split", choices=["dev", "test"])
    ap.add_argument("--refresh", action="store_true")
    args = ap.parse_args()
    stage(cache_root(args.directory), args.split == "dev", args.refresh)
