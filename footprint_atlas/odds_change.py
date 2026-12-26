"""Exact one-sided conditional tails maximized over every completion of two tables.

Cell order matches the pair ledgers, 00,01,10,11,0x,1x,x0,x1,xx. The
model treats reads as independent within each sample. Comparisons may
share reads. The returned fractions are exact, including at zero cells.
"""

from dataclasses import dataclass
from fractions import Fraction
from .cooccurrence import limits
from .link_evidence import pair_weights


def balance(a, b, free):
    x = min(a + free, max(a, (a + b + free) // 2))
    return x, a + b + free - x


def extremes(table):
    """Witness completions at the two extremes of the odds ratio."""
    limits(table)
    a, b, c, d, ax, dx, xa, xd, free = map(int, table)
    aa, dd = balance(a + ax + xa, d + dx + xd, free)
    bb, cc = balance(b + ax + xd, c + dx + xa, free)
    return (a, bb, cc, d), (aa, b, c, dd)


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


def worst(before, after):
    """Largest tail in each direction. Each bound has its own witness."""
    x0, x1 = extremes(before)
    y0, y1 = extremes(after)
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
