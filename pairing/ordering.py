"""Numerical brackets by ranking independent sums of log likelihood ratios."""

import heapq
from math import ceil, exp
import numpy as np

from footprint_atlas.core import check
from .laws import Budget, PREC, ceildiv


def convolve(a, b):
    """Numerically convolve the two mass vectors for each hypothesis."""
    n = a.shape[1] + b.shape[1] - 1
    if a.shape[1] * b.shape[1] < 150000:
        return np.array([np.convolve(r, s) for r, s in zip(a, b, strict=True)])
    length = 1 << (n - 1).bit_length()
    result = np.fft.irfft(
        np.fft.rfft(a, n=length) * np.fft.rfft(b, n=length), n=length
    )[:, :n]
    check(np.abs(np.minimum(0, result)).sum() < 1e-9, "Unstable convolution")
    return np.maximum(0, result)


def combine(laws, step):
    rows = []
    start = 0
    for i, m in enumerate(laws):
        ix = np.rint(m.relative / step).astype(int)
        start += int(ix.min())
        ix -= ix.min()
        mass = np.array([np.bincount(ix, weights=v) for v in (m.null, m.alt)])
        heapq.heappush(rows, (mass.shape[1], i, mass))
    k = len(laws)
    while len(rows) > 1:
        left = heapq.heappop(rows)[2]
        right = heapq.heappop(rows)[2]
        out = convolve(left, right)
        check(np.allclose(out.sum(1), 1, rtol=0, atol=1e-9), "Probability mass lost")
        heapq.heappush(rows, (out.shape[1], k, out))
        k += 1
    z = rows[0][2]
    return start, z / z.sum(axis=1, keepdims=True)


def best_ranked(p, q, alpha):
    """Power of the threshold rule randomized on the last included bin."""
    left = alpha - np.r_[0.0, np.cumsum(p[::-1])[:-1]]
    chance = np.minimum(1, np.maximum(0, left) / np.maximum(p[::-1], 1e-300))
    check(abs(float(chance @ p[::-1]) - alpha) < 1e-8, "Failed to spend level")
    return float(chance @ q[::-1])


def summarize(items, resolution=300000):
    """Integer bounds and a separate numerical likelihood-ratio calculation."""
    components = [x for x in items if x.changes]
    block = Budget.combine(x.budget for x in components)
    h, c = block.upper()
    if components:
        span = sum(float(np.ptp(x.relative)) for x in components)
        step = max(1e-7, span / resolution)
        start, (p, q) = combine(components, step)
        positions = start + np.arange(len(p))
        allowance = ceil(len(components) / 2)
        low = float(p[positions > allowance].sum())
        high = float(p[positions >= -allowance].sum())
        opposite_low = float(q[positions < -allowance].sum())
        opposite_high = float(q[positions <= allowance].sum())
        below = best_ranked(p, q, 0.05)
        above = (
            min(1.0, below * exp(len(components) * step))
            if len(components) * step < 10
            else 1.0
        )
        check(below <= min(h, c) / PREC + 1e-7, "Numerical power exceeds proven bound")
    else:
        low = high = 1.0
        opposite_low = opposite_high = 1.0
        below = above = 0.05
        step = 0.0
    return dict(
        groups=len(items),
        unique=sum(x.count == 1 for x in items),
        varying=len(components),
        log_lr=sum((x.observed for x in components), 0.0),
        information=sum((x.information for x in components), 0.0),
        reverse_kl=sum((x.inverse for x in components), 0.0),
        affinity_floor=block.affinity,
        moment_ceiling=block.moment,
        certified=min(h, c),
        decimal_upper=ceildiv(min(h, c) * 1000000, PREC) / 1000000,
        bin_width=step,
        numeric_low=below,
        numeric_high=min(above, min(h, c) / PREC),
        tail_low=low,
        tail_high=high,
        reverse_low=opposite_low,
        reverse_high=opposite_high,
    )
