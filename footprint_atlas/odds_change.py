"""Exact one-sided conditional tails maximized over every completion of two tables.

Cell order matches the pair ledgers, 00,01,10,11,0x,1x,x0,x1,xx. The
model treats reads as independent within each sample. Comparisons may
share reads. The returned fractions are exact, including at zero cells.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import lcm
from .cooccurrence import limits
from .link_evidence import pair_weights


def balance(a, b, free):
    x = min(a + free, max(a, (a + b + free) // 2))
    return x, a + b + free - x


def reduce_smaller(a, b, budget):
    """Minimize the product at the same permitted count reduction."""
    if a > b:
        x, y = reduce_smaller(b, a, budget)
        return y, x
    return max(0, a - budget), min(b, a + b - budget)


def extremes(table, budget=0):
    """Extremes with arbitrary blanks and at most budget erroneous rows."""
    limits(table)
    a, b, c, d, ax, dx, xa, xd, free = map(int, table)
    if type(budget) is not int or not 0 <= budget <= sum(map(int, table)):
        raise ValueError("Invalid number of possibly misclassified rows")
    diag = min(budget, a + d)
    off = min(budget, b + c)
    a0, d0 = reduce_smaller(a, d, diag)
    b0, c0 = reduce_smaller(b, c, off)
    aa, dd = balance(a + ax + xa, d + dx + xd, free + off)
    bb, cc = balance(b + ax + xd, c + dx + xa, free + diag)
    return (a0, bb, cc, d0), (aa, b0, c0, dd)


def tails(x, y):
    """Inclusive lower and upper tails for an odds ratio decrease and increase."""
    n = low = high = 0
    for k, v in pair_weights(x, y):
        n += v
        if k <= 0:
            low += v
        if k >= 0:
            high += v
    return Fraction(low, n), Fraction(high, n)


@dataclass(frozen=True)
class Result:
    decrease: Fraction
    increase: Fraction

    @property
    def sign(self):
        return int(self.decrease > self.increase) - int(self.decrease < self.increase)

    def adjusted(self, family):
        if not isinstance(family, int) or isinstance(family, bool) or family < 1:
            raise ValueError("Family must count at least one comparison")
        return min(Fraction(1), 2 * family * min(self.decrease, self.increase))

    def passes(self, family):
        return self.adjusted(family) <= Fraction(1, 20)


def observed(before, after):
    """Jointly callable observations alone. Unknown outcomes can select this subset."""
    limits(before)
    limits(after)
    return Result(*tails(tuple(map(int, before[:4])), tuple(map(int, after[:4]))))


def worst(before, after, budgets=(0, 0)):
    """Largest tail in each direction. Each bound has its own witness."""
    u, v = budgets
    x0, x1 = extremes(before, u)
    y0, y1 = extremes(after, v)
    if x0 == x1 and y0 == y1:
        return Result(*tails(x0, y0))
    # Evidence for a decrease is weakest for small original and large
    # alternative odds. The same comparison with versions exchanged gives
    # the other direction. See swaps/PROOF.md for monotonicity and support.
    return Result(tails(x0, y1)[0], tails(x1, y0)[1])


def conjunction(results):
    """Test the same direction in every sample, without independence between samples."""
    group = tuple(results)
    if not group:
        raise ValueError("Empty comparison")
    return Result(max(q.decrease for q in group), max(q.increase for q in group))


@dataclass(frozen=True)
class Witness:
    rate: Fraction
    budgets: tuple
    before: tuple
    after: tuple
    p: Fraction


def witness(before, after, sign, rate):
    """Fractional row budget per table. Floor each count independently."""
    if not isinstance(rate, Fraction) or rate < 0 or rate > 1 or sign not in (-1, 1):
        raise ValueError(
            "Use an exact error fraction from 0 to 1 and direction -1 or +1"
        )
    n, m = (
        int(sum(map(int, v))) * rate.numerator // rate.denominator
        for v in (before, after)
    )
    j = int(sign > 0)
    x = extremes(before, n)[j]
    y = extremes(after, m)[1 - j]
    return Witness(rate, (n, m), x, y, tails(x, y)[j])


def tipping(before, after, sign, family):
    """Smallest shared fraction at which the chosen direction fails its cutoff."""
    if type(family) is not int or family < 1:
        raise ValueError("Family must count at least one comparison")

    def fails(result):
        return 40 * family * result.p > 1

    initial = witness(before, after, sign, Fraction(0))
    if fails(initial):
        return initial
    # Every possible budget change is a multiple of 1 / lcm(n, m).
    scale = lcm(*(sum(map(int, z)) for z in (before, after)))
    lo, hi = 0, scale
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if fails(witness(before, after, sign, Fraction(mid, scale))):
            hi = mid
        else:
            lo = mid
    return witness(before, after, sign, Fraction(hi, scale))
