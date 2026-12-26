"""Exhaustive paired dependence comparison on the saved additional draws."""

import argparse
from itertools import product
from math import comb
import numpy as np

from activation.extract import require
from activation.tables import table
from footprint_atlas import data, shapes, within_scan, link_evidence as links
from .paired import encode, histogram
from .reporters import RESULTS

FAMILY = 397028
LEAD = (882, 956)


def archive():
    ws = sorted(data.files("archive"), key=lambda w: w.name)
    ext = within_scan.supplements(ws)
    for w in ws:
        for name, position in sorted(w.edits.items()):
            if len(position) != 1 or name not in ext.get(w.name, {}):
                continue
            a = ext[w.name]
            depth = len(a[name])
            require(
                depth % 32 == 0
                and depth <= len(a["WT"])
                and np.array_equal(w.positions["WT"], w.positions[name]),
                "Follow-up structure",
            )
            yield w, name, position[0], a["WT"][:depth], a[name]


def make_grid(w, edit):
    pos = w.positions["WT"]
    ix = np.flatnonzero((abs(pos.astype(int) - edit) > 5) & ~np.isin(pos, w.uncertain))
    return ix, pos[ix]


def blocks(array, idx):
    x = array[:, idx].astype(np.int64)
    n = len(x) // 2
    out = []
    i, j = np.triu_indices(x.shape[1], 1)
    for y in np.split(x, 2):
        count = y.sum(0)
        overlap = (y.T @ y)[i, j]
        left, right = count[i] - overlap, count[j] - overlap
        out.append(
            np.column_stack([n - overlap - left - right, right, left, overlap]).tolist()
        )
    return list(zip(*out, strict=True))


def combine(tables):
    return tuple(i + j for i, j in zip(*tables, strict=True))


def association(row):
    a, b, c, d = map(int, row)
    # Difference in conditional probabilities. The two group denominators can vanish.
    diff = d / (c + d) - b / (a + b) if min(c + d, a + b) else None
    ratio = a * d / (b * c) if b * c else None
    return diff, ratio


def record(k, left, right, test, original):
    counts = dict(
        **k,
        reference=encode(left[0] + left[1]),
        alternative=encode(right[0] + right[1]),
        original=encode(original),
    )
    for tag, rows in (("ref", left), ("alt", right)):
        values = combine(rows)
        diff, ratio = association(values)
        counts[tag + "_conditional"] = diff
        counts[tag + "_odds"] = ratio
    sizes = [sum(z) for z in left + right]
    require(len(set(sizes)) == 1, "Crossed groups are inconsistent")
    return dict(
        **counts,
        direction=test.sign,
        tail=format(float(test.tail()), ".12g"),
        endpoint=format(float(test.budget()), ".12g"),
        adjusted=format(min(1, float(test.tail() * (2 * FAMILY))), ".12g"),
        passes=int(test.passes(FAMILY)),
    )


def area(w):
    grid = list(map(int, shapes.prepare(w).sites))
    first, second = [grid.index(i) for i in LEAD]
    return {
        (a, b)
        for a, b in product(grid[first - 2 : first + 3], grid[second - 2 : second + 3])
        if a < b
    }


def run():
    summary = []
    links_out = []
    near = []
    omitted = []
    for w, tag, edit, x, y in archive():
        key = w.key(tag)
        ix, sites = make_grid(w, edit)
        sites = list(map(int, sites))
        left = blocks(x, ix)
        right = blocks(y, ix)
        i, j = np.triu_indices(len(sites), 1)
        count = possible = hits = 0
        best = None
        local = area(w) if w.name == "R01" else set()
        for pos, (a, b) in enumerate(zip(left, right, strict=True)):
            result = links.crossed(a, b)
            count += 1
            possible += result.possible(FAMILY)
            passes = result.passes(FAMILY)
            hits += passes
            u, v = int(i[pos]), int(j[pos])
            z = (sites[u], sites[v])
            if best is None or result.better(best):
                best = result
                candidate = pos
            if passes or z in local:
                detail = dict(edit=key, left=z[0], right=z[1])
                read = histogram(w.measured["WT"], [ix[u], ix[v]], True)
                row = record(detail, a, b, result, read)
                if passes:
                    links_out.append(row)
                if z in local:
                    near.append(row)
                if z == LEAD and w.name == "R01":
                    for start in range(0, len(x), 16):
                        take = np.arange(len(x)) // 16 != start // 16
                        values = [histogram(g[take], [ix[u], ix[v]]) for g in (x, y)]
                        aa, bb = (association(item)[0] for item in values)
                        require(
                            aa is not None and bb is not None,
                            "Undefined lead comparison",
                        )
                        omitted.append(
                            dict(
                                edit=key,
                                omit=start // 16,
                                before=aa,
                                after=bb,
                                change=bb - aa,
                            )
                        )
        require(
            count == comb(len(sites), 2) and hits <= possible, "Candidate inventory"
        )
        u, v = int(i[candidate]), int(j[candidate])
        read = histogram(w.measured["WT"], [ix[u], ix[v]], True)
        summary.append(
            dict(
                **record(
                    dict(edit=key, left=sites[u], right=sites[v]),
                    left[candidate],
                    right[candidate],
                    best,
                    read,
                ),
                depth=len(x),
                positions=len(sites),
                pairs=count,
                possible=possible,
                significant=hits,
            )
        )
        if len(summary) % 10 == 0:
            print(
                len(summary),
                "edits,",
                sum(r["pairs"] for r in summary),
                "pairs",
                flush=True,
            )
    require(
        len(summary) == 101 and sum(r["pairs"] for r in summary) == FAMILY,
        "Pair family differs",
    )
    require(len({r["edit"] for r in omitted}) == 18, "Missing lead contexts")
    out = dict(all_pairs=summary, nearby=near, omit=omitted)
    if links_out:
        out["detected"] = links_out
    else:
        require(not (RESULTS / "detected.csv").is_file(), "Stale positive links")
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    opts = p.parse_args()
    out = run()
    for k, v in out.items():
        table(k, v, opts.write, RESULTS)
    print(
        sum(r["possible"] for r in out["all_pairs"]),
        "possible,",
        len(out.get("detected", [])),
        "passed",
    )
    for r in sorted(out["all_pairs"], key=lambda r: float(r["tail"]))[:8]:
        print(
            r["edit"],
            r["left"],
            r["right"],
            r["direction"],
            r["adjusted"],
            r["significant"],
        )


if __name__ == "__main__":
    main()
