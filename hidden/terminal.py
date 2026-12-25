"""Plain-text review of the archived comparison. Uses only the standard library."""

import gzip
import json
from pathlib import Path
import re

from .audit import columns, rows

ROOT = Path(__file__).resolve().parents[1]


def summary():
    r = next(rows("summary.csv"))
    limits = list(rows("limits.csv"))
    exclusions = sum(int(x["excluded"]) for x in limits)
    gate = next(
        g
        for g in rows("gates_summary.csv")
        if g["panel"] == "all" and g["screen"] == "sites" and g["points"] == "10"
    )
    extra = [
        x
        for x in rows("diagnosis.csv")
        if x["selected"] == "1" and x["part"] == "extra"
    ]
    print("SIMULATED MOUSE EDITS    What can a single-site screen miss?")
    print(
        f"{r['edits']} edits in {r['windows']} windows. {int(r['pairs']):,} edit–pair comparisons."
    )
    print("A large shift means agreement moved at least 10 percentage points.")
    print("Quiet means a site's protection rate moved by at most 5 points.\n")
    print("Same pair and direction in the first 64 and next 128 draws")
    print(f"  {r['two_repeat_edits']} edits with both sites quiet")
    print(f"  {r['whole_repeat_edits']} with EVERY retained site quiet")
    print(f"The bounds rule out the full-profile effect in {exclusions} edits.\n")
    print("A different question    Which edits deserve another look?")
    print(
        f"  {gate['pair']} had a large shift at some pair in both later batches of 64."
    )
    print(
        f"  Keeping {gate['kept']} edits by the biggest early site change kept {gate['pair_kept']} of them."
    )
    print(
        f"  Of {len(extra)} with further draws, {sum(int(r['reproduced']) for r in extra)} repeated at the chosen pair."
    )
    print("No matching edited molecules were measured.\n")
    print("Try   python3 -S review.py hidden W13-G913T")
    print("      python3 -S review.py hidden W17-C924G --pair 1068 1115")
    print("      python3 -S review.py hidden R01-G922A")


def measured(window, grid, i, j):
    key = next(
        r["region"]
        for r in rows("recount.csv", ROOT / "support/provenance")
        if r["window"] == window
    )
    with gzip.open(ROOT / "reliability/inputs/active.bin.gz", "rb") as f:
        while line := f.readline():
            meta = json.loads(line)
            n, m = meta["info"]["rows"], len(meta["p"])
            data = f.read((n * m + 3) // 4)
            if meta["info"]["region"] != key:
                continue
            if grid != meta["p"]:
                raise ValueError("Different observed grid")

            def state(row, site):
                index = row * m + site
                return ((data[index // 4] >> (2 * (index % 4))) & 3) - 1

            counts = [0] * 4
            for t in range(n):
                x, y = state(t, i), state(t, j)
                if min(x, y) >= 0:
                    counts[2 * x + y] += 1
            return counts, n
    raise ValueError("No matching original data")


def histogram(vectors, left, right, start, end):
    mask = ((1 << (end - start)) - 1) << start
    a, b = vectors[left], vectors[right]
    return [(mask & u & v).bit_count() for u in (~a, a) for v in (~b, b)]


def extra_columns(record, grid):
    n = int(record["n"])
    line = (
        f"{int.from_bytes(bytes.fromhex(record['calls']), 'little'):0{len(grid) * n}b}"[
            ::-1
        ]
    )
    return {p: int(line[j :: len(grid)][::-1], 2) for j, p in enumerate(grid)}


def counts(key, pair=None):
    result = next((r for r in rows("primary.csv") if r["edit"] == key), None)
    if result is None:
        raise ValueError("Select an archived edit, for example W13-G913T")
    w, t = key.split("-", 1)
    marked = next(
        r for r in rows("diagnosis.csv") if r["edit"] == key and r["part"] == "check"
    )
    if pair:
        left, right = sorted(pair)
        why = "chosen coordinates"
    elif int(result["repeat_pairs"]):
        link = next(
            r for r in rows("links.csv", ROOT / "hidden/networks") if r["edit"] == key
        )
        left, right = int(link["left"]), int(link["right"])
        why = "repeated link with small changes at both sites"
    elif marked["selected"] == "1":
        left, right = int(marked["left"]), int(marked["right"])
        why = "strongest repeated shift selected on the checking draws"
    else:
        left, right = int(result["left"]), int(result["right"])
        why = "pilot choice"
    records = {
        r["version"]: columns(r)
        for r in rows("draws.csv.gz", ROOT / "variants")
        if r["window"] == w and r["version"] in ("WT", t)
    }
    grid = list(records["WT"])
    if left == right or any(j not in grid for j in (left, right)):
        raise ValueError("Choose two distinct assay positions in this window")
    if any(abs(i - int(v)) <= 5 for i in (left, right) for v in re.findall(r"\d+", t)):
        raise ValueError(
            "One or both sites are inside the five-base edit buffer. The main comparison omits them."
        )
    phases = []
    for name, start, end in (("Pilot", 0, 64), ("Check", 64, 192)):
        phases.append(
            (
                name,
                histogram(records["WT"], left, right, start, end),
                histogram(records[t], left, right, start, end),
            )
        )
    if int(result["extra_draws"]):
        extra = {
            r["version"]: extra_columns(r, grid)
            for r in rows("extra.csv.gz", ROOT / "hidden")
            if r["window"] == w and r["version"] in ("WT", t)
        }
        n = int(result["extra_draws"])
        phases.append(
            (
                "Extra",
                histogram(extra["WT"], left, right, 0, n),
                histogram(extra[t], left, right, 0, n),
            )
        )
    real, n = measured(w, grid, grid.index(left), grid.index(right))
    return result, why, left, right, phases, real, n


def detail(key, pair=None):
    r, why, left, right, phases, real, n = counts(key, pair)
    print(
        f"{key}    SIMULATION    {r['retained']} of {r['sites']} sites beyond the 5-base buffer"
    )
    print("Changes below are in percentage points, edited minus original.")
    print(
        f"Across the 128 checking draws, the window average moved {100 * float(r['check_mean']):+.2f}."
    )
    print(
        f"The largest individual change was {100 * float(r['peak_delta']):+.1f} at position {r['peak_position']}."
    )
    print(f"\nPair {left} and {right}    {why}")
    print("0 = accessible    1 = protected    Agreement counts 00 and 11.")
    print(f"{'Draws':<18}     00    01    10    11       Both same   Agree  Change")
    for phase, wt, alt in phases:
        delta = (alt[0] + alt[3] - wt[0] - wt[3]) / sum(wt)
        for label, v in (("original", wt), ("edited", alt)):
            tag = f"{phase} {label}"
            fraction = f"{v[0] + v[3]}/{sum(v)}"
            print(
                f"{tag:<18} "
                + "".join(f"{c:6d}" for c in v)
                + f"   {fraction:>11}  {(v[0] + v[3]) / sum(v):6.1%}"
                + (f"  {100 * delta:+6.1f}" if label == "edited" else "")
            )
    _, wt, alt = phases[1]
    a, b, c, d = [(u - v) / sum(wt) for u, v in zip(alt, wt, strict=True)]
    print(
        f"\nChecking draws    Site {left} {100 * (c + d):+.1f}    Site {right} {100 * (b + d):+.1f}"
    )
    print(
        f"Every retained site within 5 points in that sample? {'Yes' if r['check_quiet'] == '1' else 'No'}"
    )
    print(f"\nMEASURED ORIGINAL    {sum(real)} of {n} molecules have both calls.")
    print(
        f"  {real[0] + real[3]} agree among those with both calls. {n - sum(real)} of {n} lack at least one."
    )
    print("The edited DNA has predictions only. This is a comparison of frequencies.")
