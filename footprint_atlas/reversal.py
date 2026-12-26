"""A sign contradiction for reweighting any two fixed distributions."""

from dataclasses import dataclass
from functools import lru_cache
from math import comb, prod

import numpy as np
from .core import check
from .directions import BLOCK, DEPTH, PILOT


def tail(up, down):
    """P[X >= up] at p = 1/2, X conditional on up+down discordances."""
    up, down = int(up), int(down)
    check(min(up, down) >= 0, "Invalid sign count")
    n = up + down
    return sum(comb(n, j) for j in range(up, n + 1)) / (1 << n)


@lru_cache(maxsize=8)
def evidence(n):
    tab = np.zeros((n + 1, n + 1))
    for u in range(1, n + 1):
        for d in range(min(u, n + 1 - u)):
            tab[u, d] = -np.log2(tail(u, d))
    return tab - tab.T


def scores(x):
    """Signed pilot evidence for all contrasts, one column per site."""
    check(
        x.ndim == 3 and len(x) >= 3 and x.shape[1] == PILOT,
        "Pilot must be 64 rows per version",
    )
    check(np.all((x == 0) | (x == 1)), "Missing or invalid pilot call")
    a, b = np.triu_indices(len(x), 1)
    by_site = x.transpose(2, 0, 1).astype(np.int16)
    both = (by_site @ by_site.swapaxes(1, 2))[:, a, b].T
    count = x.sum(axis=1, dtype=np.int32)
    return a, b, evidence(PILOT)[count[b] - both, count[a] - both]


@dataclass(frozen=True)
class Reversal:
    left: int
    right: int
    together: tuple
    apart: tuple
    strength: float

    def claims(self):
        for sign, change in [(1, self.together), (-1, self.apart)]:
            a, b = change
            yield a, b, self.left, 1
            yield a, b, self.right, sign


def select(x):
    """Pick the maximin site pair, then the best two contrasts for that pair.

    All ties resolve in array order. Orient each contrast to increasing
    protection at the first position. The two comparisons may share versions.
    """
    a, b, s = scores(x)
    best = 0.0
    choice = None
    for i in range(s.shape[1] - 1):
        left, right = s[:, i, None], s[:, i + 1 :]
        strength = np.minimum(np.abs(left), np.abs(right))
        same = np.sign(left) == np.sign(right)
        up = np.where(same, strength, 0)
        down = np.where(same, 0, strength)
        weak = np.minimum(up.max(0), down.max(0))
        j = int(np.argmax(weak))
        if weak[j] > best:

            def order(z):
                k = int(np.argmax(z[:, j]))
                return (int(a[k]), int(b[k])) if s[k, i] > 0 else (int(b[k]), int(a[k]))

            best = float(weak[j])
            choice = Reversal(i, i + 1 + j, order(up), order(down), best)
    return choice


def block_p(value):
    """Valid for the bounded mean null with independent seed blocks."""
    z = np.asarray(value, float)
    check(z.ndim == 1 and z.size > 0 and (abs(z) <= 1).all(), "Invalid block score")
    return 1 / max(1.0, prod(1 + z))


def evaluate(chosen, x):
    """Evaluate the four locked signs, without picking a fallback."""
    check(
        x.ndim == 3 and x.shape[1] == DEPTH - PILOT,
        "Need the reserved 128 evaluation rows",
    )
    check(np.all((x == 0) | (x == 1)), "Missing or invalid evaluation call")
    rows = []
    for a, b, j, sign in chosen.claims():
        z = sign * (x[b, :, j].astype(int) - x[a, :, j].astype(int))
        up = int((z == 1).sum())
        down = int((z == -1).sum())
        blocks = z.reshape(-1, BLOCK).mean(1)
        rows.append(
            dict(
                before=a,
                after=b,
                column=j,
                sign=sign,
                first=int(x[a, :, j].sum()),
                second=int(x[b, :, j].sum()),
                up=up,
                down=down,
                directed=float(z.mean()),
                first64=float(z[:64].mean()),
                last64=float(z[64:].mean()),
                blocks_positive=int((blocks > 0).sum()),
                row_p=tail(up, down),
                block_p=block_p(blocks),
            )
        )
    return rows
