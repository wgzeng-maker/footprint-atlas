"""Freeze a link on the first substitution before inspecting any other version."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from .flags import OUT, MASK, coordinates, unpack, data, emit, require
from .direct import contrast, above


def pick(panel, tag):
    pos = coordinates(panel, tag)
    wt, y = panel["WT"], panel[tag]
    pair = None
    for i, j in combinations(pos, 2):
        change = ((wt[i] ^ wt[j]) & MASK).bit_count() - (
            (y[i] ^ y[j]) & MASK
        ).bit_count()
        if pair is None or abs(change) > abs(pair[2]):
            pair = i, j, change
    return pair


def check(panel, tag, pair):
    i, j, delta = pair
    b, c = contrast(panel["WT"], panel[tag], i, j)
    return b, c, int(above(b, c) and (b > 0) == (delta >= 0))


def rows(raw, tests, firsts):
    candidates = {(w, t): pick(raw[w], t) for w in firsts for t in firsts[w]}
    for trial in tests:
        w = trial["window"]
        _, source = trial["source"].split("-")
        _, other = trial["target"].split("-")
        p = int(source[1:-1])
        pos = set(coordinates(raw[w], other))
        require(p == int(other[1:-1]), "Different target")
        pair = candidates[w, source]
        require(set(pair[:2]) <= pos, "Lost target position")
        b, c, u = check(raw[w], source, pair)
        d, e, v = check(raw[w], other, pair)
        controls = []
        for tag in firsts[w]:
            if tag == source:
                continue
            alt = candidates[w, tag]
            if set(alt[:2]) <= pos:
                controls.append((abs(p - int(tag[1:-1])), check(raw[w], other, alt)[2]))
        least = min((q for q, r in controls), default=None)
        near = [z for off, z in controls if off == least]
        yield dict(
            window=w,
            source=trial["source"],
            target=trial["target"],
            left=pair[0],
            right=pair[1],
            pilot=pair[2],
            source_b=b,
            source_c=c,
            source_hit=u,
            target_b=d,
            target_c=e,
            target_hit=v,
            eligible=len(controls),
            hits=sum(z for q, z in controls),
            distance=least if near else "",
            neighbors=len(near),
            neighbor_hits=sum(near),
        )


def summarize(rows):
    names = sorted({r["window"] for r in rows})
    influence = {
        w: sum(r["target_hit"] for r in rows if r["window"] == w) for w in names
    }
    largest = max(names, key=influence.get)
    for which in ["all", "without_" + largest] + names:
        subset = [
            r
            for r in rows
            if (
                which == "all"
                or which == r["window"]
                or (which.startswith("without_") and r["window"] != largest)
            )
        ]
        paired = [r for r in subset if r["eligible"]]
        yield dict(
            group=which,
            n=len(subset),
            source_hits=sum(r["source_hit"] for r in subset),
            target_hits=sum(r["target_hit"] for r in subset),
            both_hits=sum(r["target_hit"] * r["source_hit"] for r in subset),
            paired=len(paired),
            paired_hits=sum(r["target_hit"] for r in paired),
            expected_elsewhere=f"{float(sum(F(r['hits'], r['eligible']) for r in paired)):.6f}",
            expected_nearest=f"{float(sum(F(r['neighbor_hits'], r['neighbors']) for r in paired)):.6f}",
        )


def run(write=False):
    raw = unpack()
    tests = [r for r in data(OUT / "substitutions.csv.gz") if r["first"] == "1"]
    firsts = defaultdict(list)
    for r in data(OUT / "positions.csv"):
        if r["window"].startswith("R"):
            firsts[r["window"]].append(r["first"].split("-")[1])
    held = list(rows(raw, tests, firsts))
    emit("one_pair.csv", held, write, OUT)
    emit("one_pair_summary.csv", summarize(held), write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
