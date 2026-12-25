"""Preview evidence at risk before comparing only shared positions. Never edits the input."""

from __future__ import annotations

import argparse
from itertools import pairwise
from pathlib import Path
import json
import numpy as np

from long_reads import DATA, pinned, read, spans, verify_blocks
from predictions import targets, parse_edit
from records_io import INPUT, check, read_csv
from compare import series, align  # exposed by the pinned project adapter

CASES = {
    "one": ("chr17:33513079-33515193", "G754A"),
    "two": ("chr8:92488000-92490114", "G797A"),
}


def inspect_side(p, matrix, common, ids):
    """Preview one side independently, without treating two unrelated reads as paired."""
    p = np.asarray(p, dtype=int)
    check(matrix.shape == (len(ids), len(p)), "Wrong call shape")
    check(
        np.all(np.diff(p) > 0) and set(common) <= set(p) and len(common) >= 3,
        "Need three or more retained positions",
    )
    check(np.isin(matrix, (-1, 0, 1)).all(), "Unknown code")
    x = matrix.astype(np.int8, copy=False)
    keep = np.isin(p, common)
    removed = p[~keep].tolist()
    result = dict(
        rows=len(ids),
        sites=len(p),
        dropped=removed,
        observations=[],
        intervals=[],
        breaks=[],
        lost_anchor=0,
    )
    if not removed:
        return result
    for h in np.flatnonzero(~keep):
        result["observations"].append(
            dict(
                position=int(p[h]),
                accessible=int(sum(x[:, h] == 0)),
                protected=int(sum(x[:, h] == 1)),
                unknown=int(sum(x[:, h] < 0)),
            )
        )
    # First report raw differences, independently of the minimum length used for a long run.
    for i, j in pairwise(np.flatnonzero(keep)):
        if j == i + 1:
            continue
        ends = (x[:, i] == 1) & (x[:, j] == 1)
        block = x[:, i + 1 : j]
        signal = np.any(block == 0, axis=1)
        unknown = ~signal & np.any(block < 0, axis=1)
        result["intervals"].append(
            dict(
                left=int(p[i]),
                right=int(p[j]),
                protected_ends=int(ends.sum()),
                unobserved_ends=int(((x[:, i] < 0) | (x[:, j] < 0)).sum()),
                erased=ids[signal & ends].tolist(),
                unresolved=ids[unknown & ends].tolist(),
            )
        )
    entries = []
    for row, a, b, c, d, size in spans(x, p):
        if size < 70 or np.any(keep[b:c]):
            continue
        left = np.flatnonzero(keep[a:b])
        right = np.flatnonzero(keep[c:d])
        if not len(left) or not len(right):
            result["lost_anchor"] += 1
            continue
        entries.append((0, row, int(a + left[-1]), int(c + right[0]), b, c))
    for _, r, i, j, b, c, joined in verify_blocks(x, p, removed, entries):
        result["breaks"].append(
            dict(
                row=int(ids[r]),
                left=int(p[i]),
                right=int(p[j]),
                separator=p[b:c].tolist(),
                joined=bool(joined),
            )
        )
    return result


def reference(region, version):
    seq = next(
        (r for r in read_csv(INPUT / "contexts.csv.gz") if r["region"] == region), None
    )
    check(seq is not None, "Region absent from measured panel")
    s = seq["context"]
    alt = list(s)
    details = []
    for pos, (a, b) in parse_edit(version).items():
        check(
            512 <= pos < 1536 and a == s[pos - 510],
            "Expected a central edit matching the reference",
        )
        alt[pos - 510] = b
    alt = "".join(alt)
    before, after = targets(s), targets(alt)
    for loc in sorted(
        before.keys() ^ after.keys()
        | {p for p in before.keys() & after.keys() if before[p] != after[p]}
    ):
        details.append(
            dict(
                position=loc,
                context=s[loc - 511 : loc - 508],
                alternative=alt[loc - 511 : loc - 508],
            )
        )
    shared = sorted(before.keys() & after.keys())
    window = next(w for w in read(DATA / (seq["group"] + ".bin.gz")) if w.key == region)
    check(tuple(window.p) == tuple(before), "Wrong reference sequence")
    return dict(
        source="reference only",
        window=region,
        version=version,
        contexts=details,
        default="different lists" if before.keys() != after.keys() else "same list",
        added=sorted(after.keys() - before.keys()),
        common=len(shared),
        reference=inspect_side(window.p, window.x, shared, window.index),
    )


def supplied(a, b):
    info, _ = align(a, b, False)
    record = dict(
        source=a.source,
        window=a.window,
        version=b.version,
        default=info["status"],
        common=info["common_sites"],
    )
    # Do not confuse incomplete input columns with genuine differences in eligibility.
    if info["status"] not in ("matched", "grid_changed") or a.omitted or b.omitted:
        record["skipped"] = (
            "omitted input positions" if a.omitted or b.omitted else info["status"]
        )
        return record
    common = sorted(set(map(int, a.p)) & set(map(int, b.p)))
    record["contexts"] = []
    record["unresolved_edges"] = []
    record["added"] = sorted(set(map(int, b.p)) - set(common))
    for p in sorted(set(map(int, a.p)) | set(map(int, b.p))):
        if p == 0 or p == len(a.dna) - 1:
            record["unresolved_edges"].append(p)
            continue
        u, v = a.dna[p - 1 : p + 2], b.dna[p - 1 : p + 2]
        if u != v:
            record["contexts"].append(dict(position=p, context=u, alternative=v))
    for name, x in (("reference", a), ("alternative", b)):
        record[name] = inspect_side(
            x.p, x.matrix, common, np.arange(1, len(x.matrix) + 1)
        )
    return record


def show(result):
    print(
        f"{result['window']}   {result['version']}   {result['source']}   {result['default']}"
    )
    if "skipped" in result:
        print("  Skipped because of", result["skipped"])
        return
    if result["source"] == "reference only":
        print("  Hypothetical comparison. The measured reference stays intact.")
    if result.get("unresolved_edges"):
        print("  Flanks outside the input are unknown at", *result["unresolved_edges"])
    for loc in result["contexts"]:
        print(
            f"  Position {loc['position']}   {loc['context']} -> {loc['alternative']}"
        )
    print("  Shared positions", result["common"], "  New positions", result["added"])
    for name in ("reference", "alternative"):
        if name not in result:
            continue
        r = result[name]
        print(
            f"  {name.capitalize()}    {r['rows']} rows    {r['sites']} sites    would omit {r['dropped']}"
        )
        if not r["dropped"]:
            continue
        erased = {row for g in r["intervals"] for row in g["erased"]}
        unresolved = {row for g in r["intervals"] for row in g["unresolved"]}
        print(
            f"    {len(erased)} rows lose an accessible mark between protected neighbors."
        )
        print(
            f"    {len(unresolved)} rows have an unresolved interior between protected neighbors."
        )
        joined = [e for e in r["breaks"] if e["joined"]]
        print(
            f"    {len(joined)} observed long breaks would appear joined on the shorter list."
        )
        if r["lost_anchor"]:
            print("    Long breaks losing an entire side", r["lost_anchor"])
        if joined:
            e = joined[0]
            print(
                f"    Example row {e['row']}    {e['left']} protected   {e['separator']} accessible   {e['right']} protected"
            )
    print(
        "  This describes filtering. A biological response requires separate evidence."
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--example", choices=CASES)
    group.add_argument("--region", help="Measured panel region, used with --edit")
    group.add_argument(
        "--input", type=Path, help="Footprint Atlas JSON or SMFNet sample HDF5"
    )
    ap.add_argument("--edit", help="Local substitution(s), e.g. G754A")
    ap.add_argument("--source", choices=("observed", "predicted"))
    ap.add_argument("--map", type=Path, help="Native sample ID mapping")
    ap.add_argument("--out", type=Path, help="New JSON file with per-row evidence")
    args = ap.parse_args()
    if (
        bool(args.edit) != bool(args.region)
        or bool(args.input) != bool(args.source)
        or (args.map and not args.input)
    ):
        ap.error(
            "Pair --edit with --region or --source with --input. Use --map only for input files."
        )
    pinned()
    try:
        if args.input:
            results = [
                supplied(a, b) for a, b in series(args.input, args.source, args.map)
            ]
            check(results, "No comparisons found")
        else:
            pair = (
                (args.region, args.edit)
                if args.region
                else CASES[args.example or "one"]
            )
            results = [reference(*pair)]
        for r in results:
            show(r)
        if args.out:
            with args.out.open("x", encoding="utf-8") as f:
                json.dump(results, f, indent=2, allow_nan=False)
                f.write("\n")
    except (ValueError, OSError) as e:
        ap.error(str(e))


if __name__ == "__main__":
    main()
