"""Build a common grid for single edits and summarize projections without clipping."""

from dataclasses import dataclass

import numpy as np
from . import directions as d, reversal
from .core import check


@dataclass
class Grid:
    name: str
    tags: tuple
    guard: int
    sites: np.ndarray
    removed: int
    versions: np.ndarray
    original: np.ndarray | None


def prepare(
    w, guard=5, intersect=False, *, minimum=2, depth=d.DEPTH, keep_sparse=False
):
    """One version per single substitution. WT first, followed by sorted tag."""
    check(
        isinstance(guard, int) and guard >= 0,
        "The exclusion radius must be nonnegative",
    )
    tags = ("WT", *sorted(k for k, v in w.edits.items() if len(v) == 1))
    check(
        minimum in (1, 2) and len(tags) > minimum,
        f"{w.name} needs at least {minimum} single edits",
    )
    check(isinstance(depth, int) and depth >= d.DEPTH, "Expected at least 192 rows")
    pos = w.positions["WT"]
    common = pos
    for tag in tags[1:]:
        check(
            intersect or np.array_equal(pos, w.positions[tag]),
            f"{w.name} has changed assay grids. Use --shared to compare their intersection",
        )
        common = np.intersect1d(common, w.positions[tag], assume_unique=True)
    delta = np.array([w.edits[t][0] for t in tags[1:]])
    far = np.all(abs(common[:, None].astype(np.int64) - delta) > guard, axis=1)
    sites = common[far & ~np.isin(common, w.uncertain)]
    check(
        keep_sparse or len(sites) > minimum,
        f"{w.name} needs at least {minimum + 1} common verified sites beyond the exclusion radius",
    )
    arrays = []
    for t in tags:
        pred = w.predictions[t]
        check(
            len(pred) >= depth,
            f"{w.key(t)} needs at least {depth} ordered prediction rows",
        )
        x = pred[:depth, np.searchsorted(w.positions[t], sites)]
        check(
            np.all((x == 0) | (x == 1)),
            f"{w.key(t)} has incomplete predictions at retained sites",
        )
        arrays.append(x)
    original = w.measured.get("WT")
    if original is not None and len(original) > 0:
        check(
            original.ndim == 2
            and original.shape[1] == len(pos)
            and np.isin(original, [-1, 0, 1]).all(),
            f"{w.name} has invalid WT observations",
        )
        original = original[:, np.searchsorted(pos, sites)]
    else:
        original = None
    return Grid(
        w.name, tags, guard, sites, len(pos) - len(common), np.stack(arrays), original
    )


def signal_fraction(a, b):
    return float(a / b) if b > 0 else None


def summarize(m, single=False):
    """Accept the raw sums or equally averaged raw components for a panel."""
    s = m["signal"]
    ratio = signal_fraction(m["area"], m["square"])
    lo, hi = d.residual_bounds(ratio, single_window=single)
    return {
        **{k: signal_fraction(m[k], s) for k in ("mean", "one", "two", "three", "own")},
        "ratio": ratio,
        "low": lo,
        "high": hi,
    }


def contradiction(grid):
    """Pilot-selected strict signs. A failed selection stays in the denominator."""
    x = grid.versions
    chosen = reversal.select(x[:, : d.PILOT])
    base = dict(window=grid.name, versions=len(grid.tags), retained=len(grid.sites))
    empty = dict(
        left=None,
        right=None,
        both_wt=None,
        pilot=None,
        min_change=None,
        row_p=1.0,
        block_p=1.0,
        all_four=0,
        both_halves=0,
    )
    if chosen is None:
        return {**base, **empty}, []
    rows = reversal.evaluate(chosen, x[:, d.PILOT : d.DEPTH])
    left, right = chosen.left, chosen.right
    measured = grid.original
    if measured is not None:
        eligible = measured >= 0
        count = int((eligible[:, left] & eligible[:, right]).sum())
    else:
        count = None
    change = min(q["directed"] for q in rows)
    stats = {
        **base,
        "left": int(grid.sites[left]),
        "right": int(grid.sites[right]),
        "both_wt": count,
        "pilot": chosen.strength,
        "min_change": change,
        "row_p": max(q["row_p"] for q in rows),
        "block_p": max(q["block_p"] for q in rows),
        "all_four": int(change > 0),
        "both_halves": int(all(min(q["first64"], q["last64"]) > 0 for q in rows)),
    }
    claims = []
    for q in rows:
        claims.append(
            dict(
                window=grid.name,
                **{
                    k: grid.tags[v]
                    if k in ("before", "after")
                    else (int(grid.sites[v]) if k == "column" else v)
                    for k, v in q.items()
                },
            )
        )
    return stats, claims
