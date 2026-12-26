"""Reconstruct each published alternative, recompute every pair and check both anchors."""

import argparse
from collections import Counter
from itertools import combinations
from math import comb
from . import six
from .terminal import read, key, confirm, tables, replace, ints
from .study import matrix, coordinates, inputs, q, table


def require(ok):
    if not ok:
        raise ValueError("Witness or inventory mismatch")


def four_via_triples(rows, p):
    """Independently nominate by three rows, then check the forced fourth."""
    distinct = sorted(set(rows))
    lookup = set(distinct)
    for a, b, c in combinations(distinct, 3):
        d = a ^ b ^ c
        if d > c and d in lookup:
            # Check the actual size and contents of every varying partition.
            patterns = list(zip(*(q.unpack(t, p) for t in (a, b, c, d)), strict=True))
            full = set()
            pinned = set()
            for x in patterns:
                if x.count(x[0]) == 4:
                    continue
                require(x.count(x[0]) == 2)
                partner = x.index(x[0], 1)
                (pinned if -1 in x else full).add(partner)
            if len(full) == 3 and full - pinned:
                yield a, b, c, d


def check():
    four, sixes, prior = map(read, ("matrices", "six", "paired"))
    chosen = {key(t): t for t in prior}
    require(
        Counter(x["source"] for x in four)
        == dict(original=110, measured=110, edited=742)
    )
    require(len(chosen) == len(prior) == 742)
    require(sum(int(x["selected"]) for x in prior) == 719)
    require(len({key(x) for x in four}) == len(four))
    require(sum(int(x["sets"]) for x in prior) == 0)
    require(
        all(
            (a["source"], key(a)) == (b["source"], key(b))
            for a, b in zip(four, sixes, strict=True)
        )
    )
    draws, observed = inputs()
    totals = Counter()
    pilots = []
    selected_negatives = {"W00-WT", "W22-observed", "R02-G1404T", "R02-WT", "W22-WT"}
    for a, b in zip(four, sixes, strict=True):
        tag = a["tag"]
        name = a["window"]
        k = key(a)
        t = chosen.get(k)
        require(int(b["selected"]) == int(t["selected"] if t else 0))
        if not (int(a["sets"]) or int(b["sets"]) or k in selected_negatives):
            continue
        sites = coordinates(draws[name])
        rows = matrix(draws, observed, name, tag, sites)
        p = len(sites)
        require(p == int(a["sites"]) and len(rows) == int(a["rows"]))
        require(set(four_via_triples(rows, p)) == {m.rows for m in q.moves(rows, p)})
        if int(a["sets"]):
            confirm(a)
            totals["four"] += 1
            totals["pairs"] += comb(p, 2)
        if not int(b["sets"]):
            continue
        pairs = tables(rows, p)
        switches = list(six.moves(rows, p))
        require(len(switches) == int(b["sets"]))
        require(sum(m.balanced for m in switches) == int(b["balanced"]))
        hit = False
        cases = 0
        for move in switches:
            after = replace(rows, move)
            require(tables(after, p) == pairs)
            require(
                all(
                    x >> p == y >> p
                    for x, y in zip(move.rows, move.alternative(), strict=True)
                )
            )
            totals["pairs"] += comb(p, 2)
            totals["six"] += 1
            triples = set(move.triples())
            if ints(b["flip"]) == tuple(sites[i] for i in q.positions(move.change)):
                three = tuple(sites.index(i) for i in ints(b["positions"]))
                if three in triples:
                    hit |= q.histogram(rows, p, three) == ints(
                        b["actual"]
                    ) and q.histogram(after, p, three) == ints(b["alternative"])
            if not t or not int(t["selected"]):
                continue
            i, j = (sites.index(int(t[c])) for c in ("first", "second"))
            third = sorted(
                next(z for z in triple if z not in (i, j))
                for triple in triples
                if {i, j} <= set(triple)
            )
            if not third:
                continue
            cases += 1
            wt = matrix(draws, observed, name, "WT", sites)
            e = 2 * int(t["event_x"]) + int(t["event_y"])
            for z in third:

                def cells(sample):
                    hist = q.histogram(sample, p, (i, j, z))
                    return hist[2 * e], hist[2 * e + 1]

                w, x, y = map(cells, (wt, rows, after))
                require(sum(x) == sum(y) and x != y)
                pilots.append(
                    dict(
                        edit=k,
                        first=sites[i],
                        second=sites[j],
                        x=t["event_x"],
                        y=t["event_y"],
                        third=sites[z],
                        original_n=sum(w),
                        original_pos=w[1],
                        edited_n=sum(x),
                        edited_pos=x[1],
                        alternative_pos=y[1],
                        balanced=int(move.balanced),
                    )
                )
        require(hit and cases == int(b["anchored"] or 0))
    return totals, pilots


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    totals, pilots = check()
    table("anchors", pilots, args.write)
    print(
        "Full comparison verified",
        totals["pairs"],
        "pair tables across",
        totals["four"],
        "four-row and",
        totals["six"],
        "six-row witnesses.",
    )


if __name__ == "__main__":
    main()
