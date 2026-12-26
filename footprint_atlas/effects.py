"""Changes of odds on binary sites, keeping common random numbers within seed blocks.

This module compares already sampled molecules. A, B, C are batches of model
predictions without biological time or correspondence to measured individuals.
"""

from dataclasses import dataclass
from itertools import combinations
import numpy as np
from .core import check

BLOCK = 16
BATCH = 4 * BLOCK
DEPTH = 3 * BATCH
DENOMINATOR = 24 * BLOCK**4
FIRST, SECOND = np.asarray(list(combinations(range(4), 2))).T
# Reversing the six ordered two-subsets gives the complementary two-subset.
COMPLEMENT = slice(None, None, -1)


@dataclass(frozen=True)
class Section:
    d: np.ndarray
    h: np.ndarray
    ref: np.ndarray
    alt: np.ndarray

    @property
    def shift(self):
        return self.alt - self.ref


def tables(x, ij, blocks=4):
    """Counts for each 16-draw block at each pair. 00,01,10,11."""
    check(
        blocks in (4, 6, 8)
        and x.ndim == 2
        and len(x) == blocks * BLOCK
        and x.shape[1] > 0
        and np.isin(x, (0, 1)).all(),
        f"A section must have {blocks * BLOCK} complete binary rows per sequence",
    )
    z = x.astype(float).reshape(blocks, BLOCK, -1)
    marg = z.sum(1)
    joint = (z.transpose(0, 2, 1) @ z)[:, ij[0], ij[1]]
    first = marg[:, ij[0]]
    second = marg[:, ij[1]]
    return np.array(
        [BLOCK - first - second + joint, second - joint, first - joint, joint],
        dtype=np.int64,
    )


def together(c, i=FIRST, j=SECOND):
    """Two draws from distinct seed blocks. Sum over their two possible orders."""
    a, b, e, d = c
    return a[i] * d[j] + a[j] * d[i], b[i] * e[j] + b[j] * e[i]


def direct(c):
    """Half a count per cell, only for the pilot forecast."""
    a, b, c, d = c.sum(1) + 0.5
    return a * d / (a * d + b * c)


def contrast(w, a):
    """Fully symmetrize across the 24 assignments to four seed blocks.

    Each column is a separate site pair. Original and alternative data may be
    dependent in the same seed block. Products never use a seed block twice.
    """
    tw, uw = together(w)
    ta, ua = together(a)
    d = (ta * uw[COMPLEMENT] - ua * tw[COMPLEMENT]).sum(0)
    h = ((ta + ua) * (tw + uw)[COMPLEMENT]).sum(0)
    check((abs(d) <= h).all() and (h <= DENOMINATOR).all(), "Invalid seed products")
    return Section(d, h, direct(w), direct(a))


def section(x, y, ij):
    check(x.shape == y.shape, "Mismatched seed blocks")
    return contrast(tables(x, ij), tables(y, ij))


@dataclass(frozen=True)
class Evidence:
    squared: np.ndarray
    linear: np.ndarray
    weight: np.ndarray

    def gain(self, f):
        return f * (self.linear - f * self.weight)


def separate(b, c):
    """Return contributions to squared loss with two disjoint validation batches.

    A zero shift forecast has estimated unnormalized loss D_B D_C.
    Subtract gain(f) to obtain the estimate for another fixed forecast.
    Negative estimates of small squared losses can occur in a finite sample.
    """
    # Integer products per pair are exact and less than 2 * DENOMINATOR**2.
    scale = DENOMINATOR**2
    return Evidence(
        b.d * c.d / scale, (b.d * c.h + c.d * b.h) / scale, b.h * c.h / scale
    )


def split(x, y, ij):
    check(
        x.shape == y.shape and x.ndim == 2 and len(x) >= DEPTH,
        "Need 192 ordered draws from each sequence on the same grid",
    )
    parts = [
        section(x[j : j + BATCH], y[j : j + BATCH], ij) for j in range(0, DEPTH, BATCH)
    ]
    return parts[0], separate(parts[1], parts[2])


GROUPS = tuple(combinations(range(8), 4))
BLOCK_PAIRS = tuple(combinations(range(8), 2))
ORDERS = np.array(
    [
        [BLOCK_PAIRS.index((g[i], g[j])) for i, j in zip(FIRST, SECOND, strict=True)]
        for g in GROUPS
    ]
)


def divisions(w, a):
    """Products on all 35 unordered divisions of eight independent seed blocks.

    w and a contain counts shaped (4 cells, 8 blocks, n pairs). Use chunks
    on large grids. Row zero is the historical first-four vs last-four split.
    """
    check(
        w.shape == a.shape and w.ndim == 3 and w.shape[:2] == (4, 8),
        "Eight blocks of four cell counts required",
    )
    i, j = np.asarray(BLOCK_PAIRS).T
    tw, uw = together(w, i, j)
    ta, ua = together(a, i, j)
    vw = tw + uw
    va = ta + ua
    d, h = np.zeros((2, len(GROUPS), w.shape[2]), dtype=np.int64)
    for q, r in zip(ORDERS.T, ORDERS.T[::-1], strict=True):
        d += ta[q] * uw[r] - ua[q] * tw[r]
        h += va[q] * vw[r]
    check((abs(d) <= h).all() and (h <= DENOMINATOR).all(), "Division sums")
    m = len(GROUPS) // 2
    u, v = slice(m), slice(None, m - 1, -1)
    return Evidence(d[u] * d[v], d[u] * h[v] + h[u] * d[v], h[u] * h[v])


def averaged(w, a):
    """Average the numerators and denominators over cuts, before division."""
    slices = divisions(w, a)
    return Evidence(
        *(
            value.sum(0) / (len(value) * DENOMINATOR**2)
            for value in (slices.squared, slices.linear, slices.weight)
        )
    )
