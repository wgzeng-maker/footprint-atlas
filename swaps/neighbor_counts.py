"""Rebuild the aggregate four-probe and external-context checks on four libraries."""

import argparse
from itertools import product
from pathlib import Path
import numpy as np

from exposure.source import REFERENCE
from patches.tables import data, emit, require

from . import audit, baseline, pairs, raw

HITS = ((1, 4, 9), (1, 5, 7))
VISITS = tuple(product(("main",), ("0", "480"), ("1", "2")))
WIDE = pairs.OUT / "four_probes.csv.gz"
OUTSIDE = pairs.OUT / "other_edges.csv.gz"


def selected():
    return {k: row for k, row in audit.catalog().items() if k in VISITS}


def interior():
    result = {}
    for row in data(pairs.OUT / "layout.csv"):
        slot = int(row["sites"])
        a, b = pairs.edge(slot)
        pos = (a, int(row["lost1"]), int(row["lost2"]), b)
        require(
            pos == tuple(sorted(set(pos))) and result.setdefault(slot, pos) == pos,
            "Internal grid",
        )
    require(len(result) == 9, "Incomplete block list")
    return result


def compressed(x, w, depth):
    # Encode the two outer and two inner 0/1/unknown calls. The general
    # mixture comparison also keeps the number of observed other edges.
    require(
        x.shape[1] == 4 and x.max() < 3 and w.min() > 0 and len(x) == len(w),
        "Unexpected projection",
    )
    index = x @ np.array([27, 9, 3, 1])
    if depth is not None:
        index += 81 * (15 * (depth < 2).sum(1) + (depth == 1).sum(1))
    n = np.bincount(index, weights=w, minlength=81).astype(np.int64)
    require(n.sum() == w.sum(), "Call projection changed totals")
    if depth is None:
        return pairs.words(n)
    return "|".join(f"{i}.{n[i]}" for i in np.flatnonzero(n))


def project(key, hist):
    inside = interior()
    series, level, rep = key
    out = []
    contexts = []
    for view, b, n in product(baseline.VIEWS, pairs.BACKGROUNDS, range(9)):
        grid, x, w = hist[view, b, n]
        meta = dict(
            series=series, level=level, rep=rep, view=view, background=b, sites=n
        )

        def take(ps):
            at = np.searchsorted(grid, ps)
            require(np.array_equal(grid[at], ps), "Missing fixed probe")
            return x[:, at]

        for t in range(n + 1, 10):
            pos = inside[t]
            calls = take(pos)
            rec = dict(**meta, target=t, positions=pairs.words(pos), total=int(w.sum()))
            out.append(dict(**rec, cells=compressed(calls, w, None)))
            for bg, k, target in HITS:
                if (bg, target) != (b, t) or n not in (k - 1, k):
                    continue
                keep = tuple(
                    p for j in pairs.STEPS if j not in (k, t) for p in pairs.edge(j)
                )
                require(len(keep) == 14, "Expected fourteen outside marks")
                contexts.append(
                    dict(
                        **rec,
                        slot=k,
                        outside=pairs.words(keep),
                        cells=compressed(calls, w, take(keep)),
                    )
                )
    require(len(out) == 180 and len(contexts) == 8, "Incomplete projections")
    return out, contexts


def finish(records, context, write):
    require(len(records) == 720 and len(context) == 32, "Incomplete groups")
    fields = ("level", "rep", "view", "background", "sites", "target")

    def order(z):
        return tuple(z[k] for k in fields)

    for f, r in [(WIDE, records), (OUTSIDE, context)]:
        emit(f.name, sorted(r, key=order), write, pairs.OUT)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference", type=Path)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--directory", type=Path)
    src.add_argument("--download", action="store_true")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    if not a.download and not a.reference:
        p.error("Offline replay requires --reference")
    ref = a.reference.read_bytes() if a.reference else raw.recount.download(REFERENCE)
    records = []
    ctx = []
    for key, row in selected().items():
        calls = raw.recount_library(row, ref, a.directory)
        z, d = project(key, calls)
        records.extend(z)
        ctx.extend(d)
        print(row["run"], len(z), len(d), flush=True)
    finish(records, ctx, a.write)


if __name__ == "__main__":
    main()
