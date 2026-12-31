"""Minimax error for two binary sites measured on up to four DNA versions.

A common pair of ranks must reproduce every observed overlap at its two
marginal rates. See letters/PROOF.md. All inputs to _scaled share one unit.
"""

from fractions import Fraction
from math import lcm
from numbers import Integral
from typing import NamedTuple

from .thresholds import validated


class Fit(NamedTuple):
    pair: Fraction
    shared: Fraction

    @property
    def extra(self):
        return self.shared - self.pair


def _scaled(left, right, lower, upper, maximum, minimum, sort):
    """Compute four times each error in integer units (scalar or columnwise)."""

    def gain(x, y, s, t):
        return maximum(s - x, 0) + maximum(t - y, 0)

    pair = 0 * left[0]
    for x, y, h in zip(left, right, upper, strict=True):
        for s, t, z in zip(left, right, lower, strict=True):
            pair = maximum(pair, 2 * (z - h - gain(x, y, s, t)))
    if len(left) < 4:
        return pair, pair

    _, a, b, _ = sort(left)
    _, c, d, _ = sort(right)
    rect = 0 * left[0]
    for s, t, sign in ((a, d, 1), (b, c, 1), (a, c, -1), (b, d, -1)):
        best = None
        for j, (x, y) in enumerate(zip(left, right, strict=True)):
            if sign == 1:
                q = lower[j] - gain(s, t, x, y)
                best = q if j == 0 else maximum(q, best)
            else:
                q = upper[j] + gain(x, y, s, t)
                best = q if j == 0 else minimum(q, best)
        rect = rect + sign * best
    return pair, maximum(pair, rect)


def intervals(points):
    """Use (left,right,lower,upper) rows of exact probabilities."""
    if len(points) not in (2, 3, 4):
        raise ValueError("Need two through four versions")
    grid = []
    for row in points:
        if len(row) != 4 or any(type(v) not in (int, Fraction) for v in row):
            raise ValueError("Expected four rational probabilities")
        a, b, lwr, upr = map(Fraction, row)
        if not (
            0 <= a <= 1 and 0 <= b <= 1 and max(0, a + b - 1) <= lwr <= upr <= min(a, b)
        ):
            raise ValueError("Impossible rates")
        grid.append((a, b, lwr, upr))
    n = lcm(*(q.denominator for r in grid for q in r))
    columns = tuple(zip(*([int(q * n) for q in r] for r in grid), strict=True))
    p, s = _scaled(*columns, max, min, sorted)
    return Fit(Fraction(p, 4 * n), Fraction(s, 4 * n))


def fit(tables):
    """Use all records. A missing call or empty version leaves the fit unresolved."""
    if len(tables) not in (2, 3, 4):
        raise ValueError("Need two through four versions")
    observations = []
    for h in tables:
        if len(h) not in (4, 9) or any(
            not isinstance(v, Integral) or isinstance(v, bool) or v < 0 for v in h
        ):
            raise ValueError("Invalid cell counts")
        if not sum(map(int, h)) or any(h[4:]):
            continue
        _, b, c, d, *_ = validated(h)
        n = sum(map(int, h))
        observations.append(
            (Fraction(c + d, n), Fraction(b + d, n), Fraction(d, n), Fraction(d, n))
        )
    return intervals(observations) if len(observations) == len(tables) else None


def columns(counts):
    """Equal-depth complete tables, indexed by version, pair, 00/01/10/11.

    Return two integer vectors. Divide each by four times the common depth.
    """
    import numpy as np

    x = np.asarray(counts)
    if (
        x.ndim != 3
        or len(x) not in (2, 3, 4)
        or x.shape[1] < 1
        or x.shape[2] != 4
        or x.dtype.kind not in "iu"
    ):
        raise ValueError("Expected integer pair tables")
    if x.min() < 0 or x.max() > 2**48:
        raise ValueError("Count outside the supported range")
    x = x.astype(np.int64, copy=False)
    n = x.sum(axis=2)
    if not n[0, 0] or (n != n[0, 0]).any():
        raise ValueError("Expected a common positive depth")
    q = x[:, :, 3]
    return _scaled(
        x[:, :, 2] + q,
        x[:, :, 1] + q,
        q,
        q,
        np.maximum,
        np.minimum,
        lambda v: np.sort(v, axis=0),
    )
