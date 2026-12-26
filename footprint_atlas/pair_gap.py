"""Find original joint predictions that unknown marks alone cannot reconcile."""

from math import comb
import numpy as np

from . import cooccurrence as co
from .core import check

# Bit membership in the four complete outcomes 00, 01, 10 and 11.
# Input rows use the same order as cooccurrence.limits, followed by 0?,1?,?0,?1,??.
CELLS = np.array([1, 2, 4, 8, 3, 12, 5, 10, 15])
MARGINS = np.array([3, 12, 5, 10])
PATTERNS = tuple(
    (int(s[0]) if s[0] != "x" else 2, int(s[1]) if s[1] != "x" else 2)
    for s in co.COMPLETE + co.PARTIAL
)
FORCED = ((np.arange(16)[:, None] & CELLS) == CELLS).astype(np.int64)


def names(mask):
    return "|".join(code for j, code in enumerate(co.COMPLETE) if mask & (1 << j))


def tables(x, ij):
    """Return nine counts per pair. Complete, partially called and missing."""
    check(
        x.ndim == 2 and len(x) > 0 and np.isin(x, [-1, 0, 1]).all(),
        "Expected 0, 1 or missing calls",
    )
    onehot = np.hstack([x == v for v in (0, 1, -1)]).astype(float)
    counts = np.rint(onehot.T @ onehot).astype(np.int64)
    i, j = ij
    n = x.shape[1]
    cells = np.stack([counts[i + a * n, j + b * n] for a, b in PATTERNS], axis=0)
    check((cells.sum(0) == len(x)).all(), "Pair table totals")
    return cells


def discrepancy(obs, pred):
    """Integer numerators, common denominator. Row zero is the never event."""
    n = int(obs[:, 0].sum())
    m = int(pred[:, 0].sum())
    check(
        n > 0
        and m > 0
        and (obs.sum(0) == n).all()
        and (pred.sum(0) == m).all()
        and (pred[4:] == 0).all(),
        "Unequal counts or incomplete predictions",
    )
    return FORCED @ (m * obs - n * pred), n * m


def exact(n, a, m, b):
    """P[at least a events among n observations | a+b in n+m rows]."""
    check(0 <= a <= n and 0 <= b <= m and min(m, n) > 0, "Invalid event table")
    return sum(
        comb(a + b, x) * comb(n + m - a - b, n - x) for x in range(a, min(n, a + b) + 1)
    ) / comb(n + m, n)


def gap(measured, simulated):
    """Minimum TV, marginal lower limit and all event-wise conditional tests."""
    obs = np.asarray(measured, dtype=np.int64).reshape(9, 1)
    pred = np.asarray(simulated, dtype=np.int64).reshape(9, 1)
    check(obs.min() >= 0 and pred.min() >= 0, "Negative event count")
    diff, denom = discrepancy(obs, pred)
    n, m = int(obs.sum()), int(pred.sum())
    event = int(np.argmax(diff[:, 0]))
    tests = [1.0] + [
        exact(n, int(a), m, int(b))
        for a, b in zip((FORCED @ obs)[1:15, 0], (FORCED @ pred)[1:15, 0], strict=True)
    ]
    best = int(np.argmin(tests))
    return dict(
        distance=float(diff[event, 0] / denom),
        separate=float(max(0, diff[MARGINS, 0].max()) / denom),
        event=names(event),
        obs_min=int(FORCED[event] @ obs[:, 0]),
        pred_in=int(FORCED[event] @ pred[:, 0]),
        tested=names(best),
        min_p=tests[best],
    )


def choose(difference, mask, kind):
    """Return pair column and outcome set chosen using only pilot counts."""
    check(kind in ("gain", "all", "site"), "Unknown discrepancy")
    if not np.any(mask):
        return None
    indices = np.flatnonzero(mask)
    full = difference[:, indices].max(0)
    site = np.maximum(0, difference[MARGINS][:, indices].max(0))
    goal = {"gain": full - site, "all": full, "site": site}[kind]
    best = goal.max()
    if best <= 0:
        return None
    candidates = indices[goal == best]
    if kind == "gain":
        idx = candidates[np.argmax(difference[:, candidates].max(0))]
    else:
        idx = candidates[0]
    masks = np.sort(MARGINS) if kind == "site" else np.arange(1, 15)
    event = int(masks[np.argmax(difference[masks, idx])])
    return int(idx), event
