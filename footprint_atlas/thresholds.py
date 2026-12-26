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


COLUMNS = ("shift_status", "shift_min", "shift_max")


def export(original, alternative):
    """Keep an empty sample distinct from a sampled zero or incomplete row."""
    if not sum(original) or not sum(alternative):
        return ("empty", None, None)
    z = bounds(original, alternative)
    return (z.status, float(z.lower), float(z.upper))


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


def display(original, alternative):
    if not sum(original) or not sum(alternative):
        print("One-way site shifts   unresolved. A sample is empty.")
        return
    v = bounds(original, alternative)
    print("Could each site move in just one direction in a hypothetical matching?")
    if v.forced:
        side = "00 and 11" if v.forced > 0 else "01 and 10"
        print(f"No. Both {side} increased while the other two patterns decreased.")
        print(
            f"At least {abs(v.forced):.3%} of the mass must be exceptions on these rows."
        )
        print(
            f"An error allowance of {break_rate(original, alternative):.4%} per table can erase this."
        )
    elif v.status == "compatible":
        print("Yes for every completion. Other explanations remain possible.")
    else:
        print(
            f"Unresolved. Gaps allow no exceptions or as much as {max(-v.lower, v.upper):.3%}."
        )
    print(
        "This compares distributions. It does not track individual molecules or account for sampling error."
    )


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


@dataclass(frozen=True)
class Matching:
    reverse_left: bool
    reverse_right: bool
    scale: int
    counts: tuple
    exceptions: int


def matching(original, alternative):
    """One optimal matching of complete histograms, never a biological history.

    Relabel each site so its total can only go up, then match equal
    patterns. Route the surplus in each mixed cell to 11, and cover each
    mixed deficit from 00. Use any remaining 00 surplus for 11. Any
    leftover mass must violate the ordering at one site.
    """
    x, y = validated(original), validated(alternative)
    if sum(x[4:]) + sum(y[4:]):
        raise ValueError("Choose complete histograms before requesting a matching")
    n, m = sum(x), sum(y)
    scale = lcm(n, m)
    a, b = [v * (scale // n) for v in x[:4]], [v * (scale // m) for v in y[:4]]
    left = sum(a[2:]) > sum(b[2:])
    right = a[1] + a[3] > b[1] + b[3]
    mask = 2 * int(left) + int(right)
    flows = [[0] * 4 for _ in range(4)]

    def assign(i, j):
        t, u = i ^ mask, j ^ mask
        amt = min(a[t], b[u])
        flows[t][u] += amt
        a[t] -= amt
        b[u] -= amt
        return amt

    for t in range(4):
        assign(t, t)
    for i, j in ((0, 1), (0, 2), (1, 3), (2, 3), (0, 3)):
        assign(i, j)
    failure = sum(assign(i, j) for i, j in ((3, 1), (3, 2), (1, 0), (2, 0)))
    if any(a) or any(b) or F(failure, scale) != abs(bounds(x, y).forced):
        raise ArithmeticError("Matching did not attain the required mass")
    return Matching(left, right, scale, tuple(map(tuple, flows)), failure)
