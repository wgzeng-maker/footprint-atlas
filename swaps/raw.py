"""Optional raw-data replay. Retain ternary patterns, without read identifiers."""

from collections import defaultdict
import numpy as np

from activation.extract import require
from exposure import panel, panel_reads, reads, recount


def layout(ref):
    refs = reads.templates(ref)
    seq = {d: refs[k] for k, d in panel.names().items()}
    grid = {
        d: tuple(map(int, g))
        for d, g in zip(panel.DESIGNS, panel_reads.prepare(ref)[2], strict=True)
    }
    records = []
    for k in range(1, 10):
        left = 274 + 37 * (k - 1)
        right = left + 21
        pairs = []
        for b in (1, 2):
            x, y = seq[b, k - 1], seq[b, k]
            changed = [i for i, (u, v) in enumerate(zip(x, y, strict=True)) if u != v]
            require(
                left < min(changed) <= max(changed) < right,
                "Changes extend beyond edges",
            )
            pairs.append((x[left - 1 : right + 1], y[left - 1 : right + 1]))
            before, after = set(grid[b, k - 1]), set(grid[b, k])
            lost = sorted(before - after)
            require(
                {left, right} <= after <= before
                and len(lost) == 2
                and all(left < i < right for i in lost),
                "Different probe layout",
            )
            records.append(
                dict(
                    background=b,
                    sites=k,
                    left=left,
                    right=right,
                    changed=len(changed),
                    first=min(changed),
                    last=max(changed),
                    before=len(before),
                    after=len(after),
                    lost1=lost[0],
                    lost2=lost[1],
                    gained=len(after - before),
                )
            )
        require(pairs[0] == pairs[1], "Different replaced blocks")
    return records


def compress(x):
    # np.unique over fixed-width rows. No missing character is conflated with a call.
    width = x.shape[1]
    rows = np.ascontiguousarray(x).view(f"V{width}").reshape(-1)
    values, w = np.unique(rows, return_counts=True)
    return values.view(np.uint8).reshape(-1, width), w


def recount_library(row, ref, directory=None, *, raw=None):
    layout(ref)
    blocks = defaultdict(list)
    grids = {}

    def observe(i, method, block, grid, neutral):
        b, k = panel.DESIGNS[i]
        if not b:
            return
        key = method, b, k
        _, keep = reads.conversion(block[:, neutral])
        calls = block[keep][:, grid]
        cells = np.where(calls == reads.C, 0, np.where(calls == reads.T, 1, 2)).astype(
            np.uint8
        )
        blocks[key].append(cells)
        grids[key] = grid

    if raw is None:
        raw = tuple(recount.pair(row, directory))
    stored = panel_reads.analyze(row, *raw, ref, observe=observe)
    hist = {}
    for r in stored:
        key = r["method"], r["background"], r["sites"]
        if not key[1]:
            continue
        x, w = compress(np.concatenate(blocks[key]))
        require(w.sum() == r["converted"] and w.min() > 0, "Archive count")
        hist[key] = grids[key], x, w
    require(len(hist) == 40, "Incomplete experiment")
    return hist
