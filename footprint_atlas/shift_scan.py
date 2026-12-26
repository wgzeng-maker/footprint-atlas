"""Freeze two different readouts per predicted edit, with common counts."""

import numpy as np
from .core import check
from .design import grid
from . import pair_repeat


def choose(indices, blocks, positions, checks, sites, measured):
    """Retain only the conditional choice and the strongest diagonal change.

    Selections use the first 64 predictions in each version. The second
    and third blocks are attached only after their positions are fixed.
    """
    i, j = indices
    h, g = blocks[0]
    da = (g - h) * np.array([1, -1, -1, 1])
    score = np.maximum(0, da.min(1)) + np.minimum(0, da.max(1))
    largest = int(np.argmax(abs(score)))
    conditional = next(r for r in checks if r["metric"] == "within")
    observed = measured is not None and len(measured) > 0

    def capture(k):
        left, right = int(positions[i[k]]), int(positions[j[k]])
        original = None
        if observed:
            # Multiply codes 0,1,2 = unknown, accessible, protected.
            a, b = np.searchsorted(sites, [left, right])
            z = np.bincount(
                3 * (measured[:, a] + 1) + (measured[:, b] + 1), minlength=9
            )
            original = z[[4, 5, 7, 8, 3, 6, 1, 2, 0]].tolist()
        return dict(
            left=left,
            right=right,
            blocks=[[x[k].tolist(), y[k].tolist()] for x, y in blocks[:3]],
            original=original,
        )

    one = None
    if conditional["left"] is not None:
        k = np.flatnonzero(
            (positions[i] == conditional["left"])
            & (positions[j] == conditional["right"])
        )
        check(
            len(k) == 1, "Conditional pair is absent from the shared measurement grid"
        )
        one = capture(k[0])
    return dict(
        candidates=int(np.count_nonzero(score)),
        within=one,
        exception=capture(largest) if score[largest] else None,
    )


def archive(w, tag, cfg):
    """Small standalone replay that shares the installed run path."""
    g = grid(w, tag, cfg)
    p = g.retained
    x, y = g.rows(w, tag, slice(192))
    check(not g.blocked and len(p) >= 2, "Expected usable mouse grid")
    indices, blocks = pair_repeat.tables(x, y)
    checks, _ = pair_repeat.inspect_blocks(indices, blocks, p, cfg.pair_points)
    return dict(
        edit=w.key(tag),
        window=w.name,
        changes=w.edits[tag],
        grid="shared_only" if g.changed else "matched",
        source="predicted",
        pairs=dict(
            status="scored",
            pairs=len(indices[0]),
            repeat=checks,
            shifts=choose(
                indices, blocks, p, checks, w.positions["WT"], w.measured.get("WT")
            ),
        ),
    )
