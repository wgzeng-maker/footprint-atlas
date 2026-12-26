"""Can two DNA versions share one latent ranking at each of two positions?

For complete tables the signed exception is zero unless the four cells
change with alternating signs. Its magnitude is the least fraction of
mass that cannot be matched using only one direction of movement per site.
For partial tables, endpoints cover all completions of the nine counts.
No row correspondence between biological samples is assumed or inferred.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from math import lcm
from numbers import Integral


def validated(cells):
    if len(cells) not in (4, 9) or any(
        not isinstance(t, Integral) or isinstance(t, bool) or t < 0 for t in cells
    ):
        raise ValueError("Supply four or nine nonnegative integer cell counts")
    h = tuple(map(int, cells)) + (0,) * (9 - len(cells))
    if not sum(h):
        raise ValueError("Both versions need at least one row")
    return h


def possible(h):
    a, b, c, d, e, f, g, k, i = h
    return a + e + g + i, b + e + k + i, c + f + g + i, d + f + k + i


def _forced(x, y):
    """Lower bound on entry into the 00 and 11 diagonal, in units of 1/(nm)."""
    n, m = sum(x), sum(y)
    xp, yp = possible(x), possible(y)
    return max(
        0,
        min(
            y[0] * n - xp[0] * m,
            y[3] * n - xp[3] * m,
            x[1] * m - yp[1] * n,
            x[2] * m - yp[2] * n,
        ),
    )


def _balance(a, b, k, step):
    """Distribute k identical increments to maximize the smaller of two sums."""
    i = min(k, max(0, (b + k * step - a) // (2 * step)))
    j = min(k, i + 1)
    return max(
        min(a + i * step, b + (k - i) * step), min(a + j * step, b + (k - j) * step)
    )


def _best(x, y):
    """Maximal departure toward 00 and 11. Use each partial observation once."""
    n, m = sum(x), sum(y)
    u, v = possible(x), possible(y)
    gains = [(v[t] - y[8]) * n - x[t] * m for t in (0, 3)]
    losses = [(u[t] - x[8]) * m - y[t] * n for t in (1, 2)]
    return max(0, min(_balance(*gains, y[8], n), _balance(*losses, x[8], m)))


@dataclass(frozen=True)
class Limits:
    lower: F
    upper: F

    @property
    def forced(self):
        return max(F(0), self.lower) + min(F(0), self.upper)

    @property
    def status(self):
        if self.lower > 0:
            return "together"
        if self.upper < 0:
            return "split"
        if self.lower == self.upper:
            return "compatible"
        return "unresolved"


def bounds(original, alternative):
    """Sharp signed endpoints. Assay order 00 01 10 11 [0x 1x x0 x1 xx]."""
    x, y = validated(original), validated(alternative)
    scale = sum(x) * sum(y)
    lo, hi = _forced(x, y), _forced(y, x)
    return Limits(F(lo - _best(y, x), scale), F(_best(x, y) - hi, scale))


def break_rate(original, alternative):
    """Smallest common fraction of suspect rows allowing zero, flooring by table."""
    x, y = validated(original), validated(alternative)
    n, m = sum(x), sum(y)
    need = max(_forced(x, y), _forced(y, x))
    if not need:
        return F(0)
    step = lcm(n, m)
    lo, hi = 0, step
    while hi > lo + 1:
        v = (hi + lo) // 2
        if (v * n // step) * m + (v * m // step) * n >= need:
            hi = v
        else:
            lo = v
    return F(hi, step)


def tails(original, alternative):
    """Conservative exact one-sided p-values for the two alternating sign patterns.

    Assumes independent sampling in the two tables and across rows. Missing
    calls can be arbitrary. Comparing directions or multiple pairs requires
    a separate correction. Do not apply this to shared model seeds.
    """
    from .dominance import upper_tail

    x, y = validated(original), validated(alternative)
    n, m = sum(x), sum(y)
    u, v = possible(x), possible(y)

    def directional(positive):
        return max(
            (
                upper_tail(u[t], n, y[t], m)
                if (t in (0, 3)) == positive
                else upper_tail(v[t], m, x[t], n)
            )
            for t in range(4)
        )

    return directional(True), directional(False)
