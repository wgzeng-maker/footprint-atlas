"""A change in group composition would predict the wrong direction.

These comparisons are about predicted event frequencies. Reusing seeds
across versions gives paired Monte Carlo draws, never molecular histories.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from . import pair_gap, reversal, cooccurrence
from .core import check
from .directions import PILOT, BLOCK


@dataclass(frozen=True)
class Lock:
    group: int
    target: int
    x: int
    y: int
    pilot_p: float
    choices: int


@lru_cache(maxsize=48000)
def association(n, x, y, both):
    if x == 0 or x == n:
        return 1.0
    return pair_gap.exact(x, both, n - x, y - both)


def select(a, b, min_group=5):
    """Find the most supported oriented contradiction, using pilot rows only."""
    check(
        a.shape == b.shape and a.ndim == 2 and len(a) == PILOT,
        "Need two 64-draw pilot matrices",
    )
    check(0 < min_group <= PILOT // 2, "Invalid minimum group size")
    check(
        np.isin(a, [0, 1]).all() and np.isin(b, [0, 1]).all(),
        "Need complete prediction rows",
    )
    n = len(a)
    delta = b.astype(int) - a.astype(int)
    wins = (delta > 0).sum(0)
    losses = (delta < 0).sum(0)
    dx = np.abs(wins - losses)
    score = np.array(
        [reversal.tail(max(u, v), min(u, v)) for u, v in zip(wins, losses, strict=True)]
    )
    x = (wins > losses).astype(int)
    y = 1 - x
    # A position is oriented up if used as X and down if used as Y.
    orig = (a == x).astype(float)
    left = orig.sum(0).astype(np.int64)
    right = n - left
    both = (orig.T @ (1 - orig)).astype(np.int64)
    active = (left >= min_group) & (left + dx <= n - min_group) & (dx > 0)
    allow = active[:, None] & (dx[None, :] > 0)
    np.fill_diagonal(allow, False)
    # In the chosen orientation, the compatible fixed response is
    # r0 = (y0 + x0*drop/dx) / n, r1 = r0-drop/dx, in count units.
    ok = (both * n > left[:, None] * right[None, :]) & allow
    ok &= (n - right[None, :]) * dx[:, None] >= left[:, None] * dx[None, :]
    ok &= right[None, :] * dx[:, None] >= (n - left[:, None]) * dx[None, :]
    i, j = np.where(ok)
    if not len(i):
        return None
    # Drop strictly inferior candidates by their bounds before computing
    # the exact association tail. Stable iteration resolves ties by i,j.
    best = 2.0
    chosen = None
    for h, k in zip(i, j, strict=True):
        p = float(max(score[h], score[k]))
        if p >= best:
            continue
        value = max(p, association(n, int(left[h]), int(right[k]), int(both[h, k])))
        if value < best:
            chosen = Lock(int(h), int(k), int(x[h]), int(y[k]), value, len(i))
            best = value
    return chosen


def encode(arr, pick):
    x = arr[:, [pick.group, pick.target]]
    return np.where(x < 0, -1, (x == [pick.x, pick.y]).astype(int))


def counts(a):
    return tuple(map(int, np.bincount(a[:, 0] * 2 + a[:, 1], minlength=4)))


def terms(w, t):
    """Both exact margins-only feasibility and the observed reweighting."""
    n = sum(w)
    check(n == sum(t) and min(*w, *t) >= 0 and n > 0, "Invalid table sizes")
    a, b = w[2] + w[3], t[2] + t[3]
    u, v = w[1] + w[3], t[1] + t[3]
    diff = b - a
    if diff:
        lo = u * diff - a * (v - u)
        hi = lo + n * (v - u)
        feasible = all(min(0, n * diff) <= q <= max(0, n * diff) for q in (lo, hi))
        fixed0, fixed1 = lo / (n * diff), hi / (n * diff)
    else:
        feasible = u == v
        fixed0 = fixed1 = u / n if feasible else None
    orig0 = w[1] / (n - a) if a < n else None
    orig1 = w[3] / a if a else None
    new0 = t[1] / (n - b) if b < n else None
    new1 = t[3] / b if b else None
    comp = diff / n * (orig1 - orig0) if 0 < a < n else None
    remain = (v - u) / n - comp if comp is not None else None
    if remain is not None:
        actual = (1 - b / n) * ((new0 or 0) - orig0) + (b / n) * ((new1 or 0) - orig1)
        check(abs(remain - actual) < 1e-12, "Composition identity")
    return dict(
        dx=diff / n,
        dy=(v - u) / n,
        feasible=int(feasible),
        fixed0=fixed0,
        fixed1=fixed1,
        before0=orig0,
        before1=orig1,
        after0=new0,
        after1=new1,
        composition=comp,
        within=remain,
        signs=int(diff > 0 and v < u and n * w[3] > a * u),
    )


def association_blocks(a):
    """Compare every pair of rows between disjoint paired seed blocks."""
    check(
        len(a) > 0 and len(a) % (2 * BLOCK) == 0, "Need disjoint complete block pairs"
    )
    x, y = a.reshape(-1, 2, BLOCK, 2).transpose(3, 0, 1, 2)
    both = (x * y).mean(2)
    first, second = x.mean(2), y.mean(2)
    return both.sum(1) - first[:, 0] * second[:, 1] - first[:, 1] * second[:, 0]


def evaluate(a, b, pick):
    check(
        a.shape == b.shape and a.ndim == 2 and len(a) > 0 and len(a) % (2 * BLOCK) == 0,
        "Invalid evaluation dimensions",
    )
    u, v = encode(a, pick), encode(b, pick)
    check(
        np.isin(a[:, [pick.group, pick.target]], [0, 1]).all()
        and np.isin(b[:, [pick.group, pick.target]], [0, 1]).all(),
        "Missing check calls",
    )
    w, t = counts(u), counts(v)
    z = (v - u) * np.array([1, -1])
    gains = (z > 0).sum(0)
    losses = (z < 0).sum(0)
    row = [reversal.tail(i, j) for i, j in zip(gains, losses, strict=True)]
    row.append(association(len(u), w[2] + w[3], w[1] + w[3], w[3]))
    block = [reversal.block_p(q) for q in z.reshape(-1, BLOCK, 2).mean(1).T]
    block.append(reversal.block_p(association_blocks(u)))
    return dict(
        n=len(u),
        **{
            f"{name}{k}": v
            for name, vals in (("w", w), ("t", t))
            for k, v in zip(cooccurrence.COMPLETE, vals, strict=True)
        },
        x_up=int(gains[0]),
        x_down=int(losses[0]),
        y_up=int(losses[1]),
        y_down=int(gains[1]),
        **terms(w, t),
        p_x=row[0],
        p_y=row[1],
        p_with=row[2],
        row_p=max(row),
        block_p=max(block),
    )


def measured(original, pick):
    """Original-DNA support in the pilot orientation. Unknown calls stay unknown."""
    if original is None or not len(original):
        return {}
    pair = encode(original, pick)
    cells = pair_gap.tables(pair, (np.array([0]), np.array([1])))[:, 0]
    p = cooccurrence.payload(cells)
    return dict(
        measured=len(pair),
        complete=int(cells[:4].sum()),
        measured_q=p["q"],
        low=p["low"],
        high=p["high"],
        guaranteed=int(p["guaranteed"]),
    )
