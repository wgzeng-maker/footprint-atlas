"""What survives if the most changed sites may still use partners across the grid?"""

import argparse
from math import comb
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations

from .sites import TRIALS, pick, trial, triples, as_text
from .flags import data, emit, require, unpack, coordinates, OUT


def tied(score, edges):
    """Count all admissible top threes that contain an edge or touch one."""
    q = sorted(score.values(), reverse=True)[2]
    fixed = {p for p, x in score.items() if x > q}
    candidates = {p for p, x in score.items() if x == q}
    k = 3 - len(fixed)
    all_sets = comb(len(candidates), k)
    endpoints = {p for e in edges for p in e}
    touch = (
        all_sets
        if fixed & endpoints
        else all_sets - comb(len(candidates - endpoints), k)
    )
    if k == 3:
        inside = triples(
            candidates,
            [(a, b) for a, b in edges if a in candidates and b in candidates],
        )
    elif any(a in fixed and b in fixed for a, b in edges):
        inside = all_sets
    else:
        excluded = {x for i, j in edges for x, y in ((i, j), (j, i)) if y in fixed}
        quiet = candidates - excluded
        misses = comb(len(quiet), k)
        if k == 2:
            misses -= sum(a in quiet and b in quiet for a, b in edges)
        inside = all_sets - misses
    require(0 <= inside <= touch <= all_sets, "Bad tie counts")
    return all_sets, inside, touch


def top_pair(z, tag, pos, start):
    mask = 65535 << start
    ref, alt = z["WT"], z[tag]
    high = -1
    for i, j in combinations(pos, 2):
        delta = ((ref[i] ^ ref[j]) & mask).bit_count() - (
            (alt[i] ^ alt[j]) & mask
        ).bit_count()
        if abs(delta) > high:
            high = abs(delta)
            result = (i, j, delta)
    return result


def touch_amount(n, pairs):
    active = {p for edge in pairs for p in edge}
    return comb(n, 3) - comb(n - len(active), 3)


def compute():
    archive = unpack()
    sign = defaultdict(dict)
    for r in data(OUT / "pairs.csv.gz"):
        key = int(r["left"]), int(r["right"])
        sign[r["edit"]][key] = int(r["b"]), int(r["c"])
    more = {
        r["edit"]: (int(r["left"]), int(r["right"]))
        for r in data(OUT / "followup.csv")
        if r["again"] == "1"
    }
    grouped = defaultdict(list)
    for r in data(OUT / "three_sites.csv.gz"):
        grouped[r["edit"]].append(r)
    for edit, rows in grouped.items():
        w, tag = edit.split("-")
        z = archive[w]
        pos = coordinates(z, tag)
        n = len(pos)
        for name, start in TRIALS:
            scores = trial(z["WT"], z[tag], pos, start)
            best = set(pick(scores))
            left, right, v = top_pair(z, tag, pos, start)
            for line in rows:
                q = int(line["cutoff"])
                pairs = {
                    key: (b, c)
                    for key, (b, c) in sign[edit].items()
                    if min(abs(b), abs(c)) * 100 >= q * 64
                }
                if not pairs:
                    continue
                select = {(i, j) for i, j in pairs if i in best and j in best}
                anchor = {(i, j) for i, j in pairs if i in best or j in best}
                require(
                    len(pairs) == int(line["pairs"])
                    and bool(select) == int(line[name]),
                    "Unexpected selection",
                )
                total, within, connected = tied(scores, pairs)
                hit = (left, right) in pairs
                fixed = more.get(edit) if q == 10 else None
                require(not fixed or fixed in pairs, "Unknown extra")
                yield dict(
                    window=w,
                    edit=edit,
                    cutoff=q,
                    trial=name,
                    sites=n,
                    pairs=len(pairs),
                    triples=int(line["triples"]),
                    touched=touch_amount(n, pairs),
                    shortlist=line[name + "_sites"],
                    inside=len(select),
                    anchor=len(anchor),
                    options=total,
                    tie_inside=within,
                    tie_anchor=connected,
                    left=left,
                    right=right,
                    trial_change=v,
                    best_pair=int(hit),
                    signed=int(hit and ((v >= 0) == (pairs[left, right][0] > 0))),
                    extra=int(bool(fixed)),
                    extra_inside=int(fixed in select),
                    extra_anchor=int(fixed in anchor),
                    extra_pair=int((left, right) == fixed),
                )


def rollup(panel, q, t, rows):
    result = dict(
        group=panel,
        cutoff=q,
        trial=t,
        edits=len(rows),
        sites_pairs=sum(comb(r["sites"], 2) for r in rows),
        anchor_pairs=sum(3 * r["sites"] - 6 for r in rows),
    )
    for key, random in [("inside", "triples"), ("anchor", "touched")]:
        result[key] = sum(int(r[key] > 0) for r in rows)
        result[key + "_random"] = as_text(
            sum(F(r[random], comb(r["sites"], 3)) for r in rows)
        )
        result[key + "_always"] = sum(r["tie_" + key] == r["options"] for r in rows)
        result[key + "_tied"] = as_text(
            sum(F(r["tie_" + key], r["options"]) for r in rows)
        )
        result[key + "_possible"] = sum(r["tie_" + key] > 0 for r in rows)
        result[key + "_edges"] = sum(r[key] for r in rows)
    for key in (
        "pairs",
        "best_pair",
        "signed",
        "extra",
        "extra_inside",
        "extra_anchor",
        "extra_pair",
    ):
        result[key] = sum(r[key] for r in rows)
    return result


def run(write=False):
    records = list(compute())
    summary = []
    for panel in "RW":
        for q in [10, 15, 20]:
            for trial_name, _ in TRIALS:
                g = [
                    r
                    for r in records
                    if r["window"][0] == panel
                    and r["cutoff"] == q
                    and r["trial"] == trial_name
                ]
                summary.append(rollup(panel, q, trial_name, g))
                if q == 10:
                    print(summary[-1])
    emit("anchors.csv", summary, write, OUT)
    emit("anchor_edits.csv.gz", records, write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
