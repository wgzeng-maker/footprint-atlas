"""Exact two-sample calibration error for a shared bounded annotation.

The target is an aggregate rate in each group. Values of a score in [0,1]
may be interpreted as probabilities. A solution says nothing about which
individual rows received a particular label.
"""

from dataclasses import dataclass
from fractions import Fraction

from .dominance import cut, sparse


@dataclass(frozen=True)
class Fit:
    """Optimal maximum absolute error and a separating weighted difference.

    The first target is at least as large as the second. The weight on the
    first rate is w. The signed weight on the second is -(1-w).
    """

    error: Fraction
    weight: Fraction
    support: Fraction


def optimal_score(first, second, monotone):
    """For each signed weighting, cache the extreme attainable pair of counts."""
    keys = first.keys() | second.keys()
    cache = {}

    def solve(dq, dp):
        # Maximize dq * first_count - dp * second_count. Both nonnegative.
        key = dq, dp
        if key not in cache:
            w = {x: dq * first.get(x, 0) - dp * second.get(x, 0) for x in keys}
            if monotone:
                f, _ = cut(w)
                point = f.count(first), f.count(second)
            else:
                point = tuple(
                    sum(v for x, v in h.items() if w[x] > 0) for h in (first, second)
                )
            cache[key] = point
        return cache[key]

    return solve


class Frontier:
    """Upper envelope of first rates at fixed sum of first and second rates.

    Each target visits a subset of the supporting lines of this finite polygon.
    Only integer capacities are passed to maximum closure. The unrestricted
    case is a fractional knapsack on likelihood ratios.
    """

    def __init__(self, first, second, *, monotone=True):
        a, b = sparse(first), sparse(second)
        self.n, self.m = sum(a.values()), sum(b.values())
        self.solve = optimal_score(a, b, monotone)

    def fit(self, high, low):
        """Find the nearest attainable pair to (high,low) in maximum norm."""
        high, low = Fraction(high), Fraction(low)
        if not 0 <= low <= high <= 1:
            raise ValueError("Place the higher target first and use fractions in [0,1]")
        if high == low:
            return Fit(Fraction(), Fraction(), Fraction())
        n, m = self.n, self.m
        target = (high + low) * n * m
        i, j = 0, 0
        k, top = n, m
        while True:
            dp, dq = k - i, top - j
            if dp < 0 or dq < 0 or dp + dq == 0:
                raise ArithmeticError("Invalid envelope segment")
            x, y = self.solve(dq, dp)
            base = dq * i - dp * j
            if dq * x - dp * y == base:
                # The segment is a supporting line. Randomizing its two
                # endpoints reaches the required sum of the two rates.
                denom = dq * n + dp * m
                weight = Fraction(dq * n, denom)
                support = Fraction(base, denom)
                raw = weight * high - (1 - weight) * low - support
                share = (target - i * m - j * n) / (dp * m + dq * n)
                if (
                    not 0 <= share <= 1
                    or high - (i + share * dp) / n != raw
                    or (j + share * dq) / m - low != raw
                ):
                    raise ArithmeticError("Primal and dual values disagree")
                # A nonpositive raw error means mixing the frontier point
                # with an equal-rate score reaches the targets exactly.
                return Fit(max(Fraction(), raw), weight, support)
            if dq * x - dp * y < base or not (i <= x <= k and j <= y <= top):
                raise ArithmeticError("Cut failed to refine the envelope")
            if x * m + y * n < target:
                i, j = x, y
            else:
                k, top = x, y


def optimistic(first, second, *, monotone=True):
    """Give the version with the higher target every possible advantage.

    Histograms are the triples returned by dominance.counts. For increasing
    scores the result is attainable. For arbitrary scores a missing row gets
    its own version-specific label, giving a conservative lower error bound.
    """
    if monotone:
        return Frontier(first[1], second[0])
    a, b = (dict(h[2]) for h in (first, second))
    k = max(a.keys() | b.keys(), default=-1) + 1
    for d, h, extra in ((a, first, k), (b, second, k + 1)):
        d[extra] = sum(h[0].values()) - sum(d.values())
    return Frontier(a, b, monotone=False)
