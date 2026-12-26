"""Compare how three calls occur together in two sets of model draws."""

from fractions import Fraction
from itertools import combinations
from math import factorial, prod
import numpy as np
from . import triples as tr

WIDTH = 64
BLOCK = 16
PERMS = tuple(
    (i, j, *sorted(set(range(4)) - {i, j})) for i, j in combinations(range(4), 2)
)


def block_cells(bits, idx):
    """Three batches of four blocks, eight words, then the varying triple."""
    if bits.shape[-1] != 3:
        raise ValueError("Expected exactly 192 calls per position")
    i, j, k = idx
    block = np.empty((3, 4, 8, len(i)), dtype=np.int32)
    for digit, (x, y, z) in enumerate(tr.WORDS):
        mask = bits[x, i] & bits[y, j] & bits[z, k]
        # Each 64-bit word contains four generator seeds. The positions
        # use the same order across all words in that 64-draw batch.
        v = np.bitwise_count(mask.view(np.uint16)).reshape(len(i), 3, 4)
        block[:, :, digit, :] = v.transpose(1, 2, 0)
    return block


def allocations(blocks):
    """For one batch, choose one molecule per block and one of each word."""
    p = blocks.shape[-1]
    if blocks.shape != (4, 8, p):
        raise ValueError("Expected four rows of block counts for eight words")
    out = np.zeros((2, p), dtype=np.int64)
    for r, (a, b, c, d) in enumerate((tr.EVEN, tr.ODD)):
        for i, j, k, m in PERMS:
            first = blocks[i, a] * blocks[j, b] + blocks[i, b] * blocks[j, a]
            last = blocks[k, c] * blocks[m, d] + blocks[k, d] * blocks[m, c]
            out[r] += first * last
    return out


def contrast(wt, edited):
    """Half-count-smoothed ratio of three-way odds, and a ranking statistic.

    Counts are eight by N. Each side has at most 64 rows, so both products
    below are computed exactly as integers representable in a float.
    """
    a = wt.astype(float) * 2 + 1
    b = edited.astype(float) * 2 + 1
    eq = np.prod(a[list(tr.EVEN)], axis=0) * np.prod(b[list(tr.ODD)], axis=0)
    rev = np.prod(b[list(tr.EVEN)], axis=0) * np.prod(a[list(tr.ODD)], axis=0)
    size = 2 * np.sum(1 / a + 1 / b, axis=0)
    delta = np.log(eq / rev)
    return delta / np.sqrt(size), (eq - rev) / (eq + rev), delta


def counts_of_four(raw):
    return np.stack(
        [np.prod(raw[list(w)], axis=0, dtype=np.int64) for w in (tr.EVEN, tr.ODD)]
    )


def outcome(wt, edit):
    """Count cross-half odd-in-edit and odd-in-original allocations.

    wt, edit each contain two disjoint halves, (even, odd) by sites.
    """
    a, b = wt
    c, d = edit
    yes = a[0] * d[1] + b[0] * c[1]
    no = a[1] * d[0] + b[1] * c[0]
    return yes, no


def support(v):
    """Integer shifts at fixed pair margins and multiplicity of each table."""
    if (
        len(v) != 8
        or any(not isinstance(x, (int, np.integer)) or x < 0 for x in v)
        or sum(v) != 64
    ):
        raise ValueError("Need eight integer counts for one 64-draw batch")
    a = [int(x) for x in v]
    out = {}
    for d in range(-min(a[k] for k in tr.ODD), min(a[k] for k in tr.EVEN) + 1):
        vals = [c + d if k in tr.ODD else c - d for k, c in enumerate(a)]
        out[d] = factorial(64) // prod(factorial(c) for c in vals)
    return out


def conditional_tail(wt, edit, direction):
    """Exact tail in pilot direction, fixing both sets of pairs and total 111."""
    if direction not in (-1, 1):
        raise ValueError("Need a nonzero pilot direction")
    a, b = support(wt), support(edit)
    weights = {d: b[d] * a[-d] for d in b if -d in a}
    z = sum(weights.values())
    extreme = (max if direction > 0 else min)(weights)
    num = sum(m for k, m in weights.items() if direction * k >= 0)
    return Fraction(num, z), Fraction(weights[extreme], z), len(weights)


def shelves(counts):
    """Group by the two outer sites and ask about the middle one."""
    if len(counts) != 8 or min(counts) < 0:
        raise ValueError("Need all eight binary counts")
    down = min(counts[k] for k in tr.ODD)
    up = min(counts[k] for k in tr.EVEN)
    out = []
    for i in (0, 1, 4, 5):
        n = int(counts[i] + counts[i + 2])
        y = int(counts[i + 2])
        lo, hi = (y - down, y + up) if i + 2 in tr.ODD else (y - up, y + down)
        out.append(dict(n=n, marked=y, low=int(lo), high=int(hi)))
    return out


def observed(calls):
    """All 27 recorded patterns and sharp original bounds with arbitrary gaps."""
    if calls.ndim != 2 or calls.shape[1] != 3 or not np.isin(calls, [-1, 0, 1]).all():
        raise ValueError(
            "Expected three columns of protected, accessible or missing calls"
        )
    x, y, z = calls.T
    code = np.where(calls < 0, 2, calls).astype(int) @ np.array([9, 3, 1])
    groups = []
    for a, b in ((0, 0), (0, 1), (1, 0), (1, 1)):
        fixed = (x == a) & (z == b)
        possible = ((x == a) | (x < 0)) & ((z == b) | (z < 0))
        optional = possible & ~fixed
        known = int(fixed.sum())
        upper_n = int(possible.sum())
        pos = int((fixed & (y == 1)).sum())
        neg = int((fixed & (y == 0)).sum())
        optional_neg = int((optional & (y != 1)).sum())
        optional_pos = int((optional & (y != 0)).sum())
        lo = hi = None
        if upper_n:
            lo = pos / (known + optional_neg) if known + optional_neg else 1.0
            hi = 1 - neg / (known + optional_pos) if known + optional_pos else 0.0
        groups.append(
            dict(
                n=pos + neg, marked=pos, minimum=known, maximum=upper_n, low=lo, high=hi
            )
        )
    return dict(
        n=len(x),
        complete=int(np.all(calls >= 0, axis=1).sum()),
        table=np.bincount(code, minlength=27).tolist(),
        groups=groups,
    )


def compare(wt, edit):
    """Three batches of eight counts. Match opposing halves for the exact test."""
    a = np.array(wt)
    b = np.array(edit)
    if (
        a.shape != (3, 8)
        or b.shape != (3, 8)
        or any(
            x.dtype.kind not in "iu" or np.any(x < 0) or not np.all(x.sum(axis=1) == 64)
            for x in (a, b)
        )
    ):
        raise ValueError("Need three batches of 64 per sequence")
    rank, raw, delta = contrast(a.T, b.T)
    direction = int(np.sign(rank[0]))
    keep = bool(direction and np.all(direction * rank[1:] > 0))
    if direction:
        tests = [conditional_tail(a[i], b[j], direction) for i, j in ((1, 2), (2, 1))]
        bound = float(max(t[0] for t in tests))
        attainable = float(max(t[1] for t in tests))
        sizes = [t[2] for t in tests]
        tails = [float(t[0]) for t in tests]
    else:
        bound = attainable = None
        tails = []
        sizes = []
    return dict(
        original=a.tolist(),
        edited=b.tolist(),
        rank=rank.tolist(),
        raw=raw.tolist(),
        delta=delta.tolist(),
        direction=direction,
        repeat=keep,
        bound=bound,
        minimum=attainable,
        support=sizes,
        tails=tails,
        groups_before=shelves(a[1:].sum(axis=0).tolist()),
        groups_after=shelves(b[1:].sum(axis=0).tolist()),
    )
