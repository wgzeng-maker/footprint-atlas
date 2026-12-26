"""Select signed probability violations using only original and single-edit pilots."""

from dataclasses import dataclass
from itertools import combinations, islice
from math import comb

import numpy as np

from .combination_math import additive
from .core import check
from .patch_search import SPANS, Windows

FAMILIES = ("site", "pair", "short", "long", "triangle")
BATCH = 64


@dataclass(frozen=True)
class Hit:
    family: str
    searched: int
    eligible: int
    tied: int
    columns: tuple = ()
    span: tuple = ()  # inclusive endpoints, then threshold
    pilot: tuple = ()  # three count rows, WT and the two single changes

    @property
    def violation(self):
        return additive(*self.pilot) if self.pilot else ((), (), 0)


def segments(start, stop, changes, radius):
    """Inclusive components farther than radius from *every* single change."""
    out = []
    lo = start
    for p in sorted(set(changes)):
        if p - radius > lo:
            out.append((lo, min(p - radius, stop) - 1))
        lo = max(lo, p + radius + 1)
        if lo >= stop:
            return tuple(out)
    if lo < stop:
        out.append((lo, stop - 1))
    return tuple(out)


def pair_tables(x):
    """Table order 00,01,10,11. The final index enumerates all i<j."""
    v, n, w = x.shape
    check(
        n == BATCH and np.isin(x, [0, 1]).all(),
        "Expected 64 complete pilot rows per version",
    )
    yes = x.sum(axis=1, dtype=np.int16)
    a, b = np.triu_indices(w, 1)
    y = x.astype(np.int16)
    both = (y.transpose(0, 2, 1) @ y)[:, a, b]
    left, right = yes[:, a], yes[:, b]
    return (
        np.stack([n - yes, yes], axis=1),
        np.stack([n - left - right + both, right - both, left - both, both], axis=1),
        (a, b),
    )


def triples(w, step=500000):
    """Indices of the three pairs for each i<j<k, in lexicographic order."""
    stream = combinations(range(w), 3)
    for _ in range(0, comb(w, 3), step):
        ijk = np.fromiter(islice(stream, step), dtype=np.dtype((np.int32, 3)))
        i, j, k = ijk.T
        offset = i * (2 * w - i - 1) // 2 - i - 1
        yield offset + j, offset + k, j * (2 * w - j - 1) // 2 + k - j - 1


def triangle(q, chunks):
    """Only consider triples with nonnegative entries in all three pair tables."""
    good = q.min(axis=0) >= 0
    d = q[1] + q[2]
    best, eligible, tied, where = -1, 0, 0, None
    for u, v, w in chunks:
        ok = good[u] & good[v] & good[w]
        count = int(ok.sum())
        eligible += count
        if not count:
            continue
        a, b, c = d[u], d[v], d[w]
        total = (a + b + c) // 2
        # Complement masses are 64-total, total-a, total-b, total-c.
        # Their pairwise sums are nonnegative, so at most one can be negative.
        largest = np.maximum(np.maximum(a, b), c)
        neg = np.maximum(total - BATCH, largest - total)
        level = np.where(ok, np.maximum(neg, 0), -1)
        k = int(level.argmax())
        top = int(level[k])
        if top < best:
            continue
        if top > best:
            best, tied, where = top, 0, (int(u[k]), int(v[k]))
        tied += int(np.count_nonzero(level == top))
    return eligible, tied, where, best


def codes(x, cols, family, span=()):
    """Last axis indexes positions. All leading axes are preserved."""
    if family == "site":
        return x[..., cols[0]]
    if family == "pair":
        return 2 * x[..., cols[0]] + x[..., cols[1]]
    if family == "triangle":
        i, j, k = cols
        return 2 * (x[..., i] != x[..., j]).astype(np.int8) + (x[..., i] != x[..., k])
    return (x[..., cols[0] : cols[-1] + 1].sum(axis=-1) >= span[2]).astype(np.int8)


def counts(x, cols, family, span=()):
    r = codes(x, cols, family, span)
    size = 4 if family in ("pair", "triangle") else 2
    return tuple(
        tuple(map(int, np.bincount(row.astype(int), minlength=size))) for row in r
    )


def signed(t, ids):
    i, j = ids
    return t[i] + t[j] - t[0]


class Space:
    """Reusable geometry and counts for a window. Accepts no held or double rows."""

    def __init__(self, x, sites, parts, short=SPANS["short"], long=SPANS["long"]):
        check(
            x.ndim == 3 and x.shape[2] == len(sites) and x.shape[0] >= 3,
            "Expected WT and at least two single versions",
        )
        check(not short.flank and not long.flank, "A span must have one threshold")
        self.x = x
        self.w = len(sites)
        self.site, self.pair, self.indices = pair_tables(x)
        self.chunks = tuple(triples(self.w)) if comb(self.w, 3) <= 2_000_000 else None
        self.spans = {}
        for name, spec in (("short", short), ("long", long)):
            if not self.w:
                continue
            scan = Windows(sites, spec, parts)
            protected = np.stack([scan.tally(v) for v in x]).astype(np.int16)
            self.spans[name] = scan, np.stack((BATCH - protected, protected), axis=1)

    def best(self, family, t, ids, q=None):
        n = t.shape[2]
        if not n:
            return Hit(family, 0, 0, 0)
        if q is None:
            q = signed(t, ids)
        scores = -np.minimum(q, 0).sum(axis=0)
        k = int(scores.argmax())
        ties = int((scores == scores[k]).sum())
        span = ()
        if family == "pair":
            cols = tuple(int(v[k]) for v in self.indices)
        elif family == "site":
            cols = (k,)
        else:
            windows = self.spans[family][0]
            cols = tuple(range(*windows.bounds[k].tolist()))
            start = int(windows.starts[k])
            span = (start, start + windows.size - 1, int(windows.k[k, 0]))
        pilot = tuple(tuple(t[i, :, k].tolist()) for i in (0, *ids))
        return Hit(family, n, n, ties, cols, span, pilot)

    def relative(self, ids, q):
        n = comb(self.w, 3)
        if n == 0:
            return Hit("triangle", 0, 0, 0)
        chunks = self.chunks if self.chunks is not None else triples(self.w)
        eligible, tied, where, score = triangle(q, chunks)
        if where is None:
            return Hit("triangle", n, 0, 0)
        u, v = where
        a, b = self.indices
        cols = int(a[u]), int(b[u]), int(b[v])
        pilot = counts(self.x[[0, *ids]], cols, "triangle")
        hit = Hit("triangle", n, eligible, tied, cols, (), pilot)
        check(
            hit.violation[2] == score,
            "Triple calculation disagrees with direct recount",
        )
        return hit

    def choose(self, i, j):
        ids = i, j
        check(0 < i < j < len(self.x), "Expected two distinct single edits in order")
        q = signed(self.pair, ids)
        yield self.best("site", self.site, ids)
        yield self.best("pair", self.pair, ids, q)
        for name in ("short", "long"):
            yield (
                self.best(name, self.spans[name][1], ids)
                if self.w
                else Hit(name, 0, 0, 0)
            )
        yield self.relative(ids, q)
