"""Reconstruct co-marking at fixed margins and bound links on partial reads.

The reporter encoding is 0 marked, 1 unmarked, 2 unknown. Counts in a
table run in exactly that order along each axis. No indeterminate call is
assigned to a class for the point estimates.
"""

import numpy as np

from .core import check

# Logical counts stay well below loss of integer precision in double sums.
LIMIT = 1 << 48


def pair_tables(calls, weights=None):
    """All pairs on the same weighted reads, in np.triu_indices order."""
    a = np.asarray(calls)
    check(
        a.ndim == 2
        and a.shape[1] >= 2
        and len(a) > 0
        and a.dtype.kind in "iub"
        and a.min() >= 0
        and a.max() < 3,
        "Expected nonempty rows with at least two columns coded 0/1/2",
    )
    w = np.ones(len(a), np.int64) if weights is None else np.asarray(weights)
    check(
        w.shape == (len(a),)
        and w.dtype.kind in "iu"
        and w.min() > 0
        and sum(map(int, w)) <= LIMIT,
        "Need one positive integer multiplicity per row",
    )
    n, p = a.shape
    # Products are exact at this integer depth in float64 and use BLAS.
    z = (a[:, :, None] == np.arange(3)).reshape(n, 3 * p).astype(float)
    h = (z.T @ (z * w[:, None])).reshape(p, 3, p, 3).transpose(0, 2, 1, 3)
    result = h[np.triu_indices(p, 1)].astype(np.int64)
    check((result.sum(axis=(-2, -1)) == w.sum()).all(), "Inconsistent row counts")
    return result


def _table(table):
    a = np.asarray(table)
    check(
        a.ndim >= 2
        and a.shape[-2:] == (3, 3)
        and a.size
        and a.dtype.kind in "iu"
        and a.min() >= 0
        and a.max() <= LIMIT,
        "Expected tables of nonnegative counts with two ternary axes",
    )
    a = a.astype(np.int64, copy=False)
    check(a.sum(axis=(-1, -2)).max() <= LIMIT, "Table too large")
    return a


def readable(table):
    """Return complete depth, two marked fractions and joint marked fraction."""
    a = _table(table)
    n = a[..., :2, :2].sum(axis=(-2, -1))
    check((n > 0).all(), "A link has no jointly readable rows")
    return n, a[..., 0, :2].sum(-1) / n, a[..., :2, 0].sum(-1) / n, a[..., 0, 0] / n


def _products(a, correction):
    """Smallest diagonal and off-diagonal products and their largest values."""
    diag = (a[..., 0, 0] + correction) * (a[..., 1, 1] + correction)
    off = (a[..., 1, 0] + correction) * (a[..., 0, 1] + correction)

    def maximum(i, j):
        left = a[..., 0, i] + a[..., 0, 2] + a[..., 2, i]
        right = a[..., 1, j] + a[..., 1, 2] + a[..., 2, j]
        free = a[..., 2, 2]
        total = left + right + free
        k = np.clip(total // 2, left, left + free)
        return (k + correction) * (total - k + correction)

    return diag, off, maximum(0, 1), maximum(1, 0)


def odds_interval(table):
    """Sharp bounds on the half-count log odds ratio over all completions.

    Applies to each link separately. Minima for different links might be
    inconsistent with a single simultaneous completion of all rows.
    """
    diag, off, high, low = _products(_table(table), 0.5)
    return np.log(diag / low), np.log(high / off)


def excess_interval(table):
    """Sharp joint-minus-product bounds, with *both* margins allowed to vary."""
    a = _table(table)
    n = a.sum(axis=(-1, -2))
    # Keep integer products and their sign exact. The square fits int64.
    check(n.min() > 0 and n.max() <= 3_000_000_000, "Invalid depth for exact products")
    diag, off, high, low = _products(a, 0)
    return (diag - low) / (n * n), (high - off) / (n * n)


def link_strength(table):
    """Empirical log odds of co-marking on readable rows with +1/2 per cell."""
    a = _table(table)
    check((a[..., :2, :2].sum(axis=(-1, -2)) > 0).all(), "No readable rows")
    return np.log(
        ((a[..., 0, 0] + 0.5) * (a[..., 1, 1] + 0.5))
        / ((a[..., 1, 0] + 0.5) * (a[..., 0, 1] + 0.5))
    )


def overlap(x, y, strength):
    """Joint marked fraction with two known marked fractions and log odds.

    Solve for the discordant cell on the side with the smaller margin.
    Switch the second binary event for negative log odds. This form uses
    exp(-abs(strength)), so large odds and zero cells stay well behaved.
    """
    x, y, t = np.broadcast_arrays(*(np.asarray(v, float) for v in (x, y, strength)))
    check(
        x.size
        and np.isfinite(t).all()
        and ((0 <= x) & (x <= 1) & (0 <= y) & (y <= 1)).all(),
        "Expected two probabilities and finite log odds",
    )
    v = np.where(t < 0, 1 - y, y)
    small, large = np.minimum(x, v), np.maximum(x, v)
    inv = np.exp(-np.abs(t))
    diff = large - small
    b = diff + inv * (1 - diff)
    c = small * (1 - large) * inv
    denom = b + np.sqrt(b * b + 4 * (1 - inv) * c)
    gap = np.divide(2 * c, denom, out=np.zeros_like(c), where=denom > 0)
    matched = small - gap
    z = np.where(t < 0, x - matched, matched)
    # Preserve the product exactly for the independence baseline.
    return np.where(
        t == 0, x * y, np.clip(z, np.maximum(0, x + y - 1), np.minimum(x, y))
    )
