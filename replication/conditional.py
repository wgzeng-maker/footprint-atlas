"""Small exact tests for changes in the association of two binary calls.

The first table is B6, the second CAST. Tables have cells oo, oP, Po, PP.
All inference is conditional on co-observation. No asymptotic approximations.
"""

from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import comb, gcd
from typing import Iterable

Cells = tuple[int, int, int, int]


def margins(c: Cells) -> tuple[int, int, int]:
    if len(c) != 4 or any(type(n) is not int or n < 0 for n in c):
        raise ValueError("Expected four nonnegative integer counts")
    return sum(c), c[2] + c[3], c[1] + c[3]


def weights(n, left, right, pp):
    # Having chosen the left-positive set, choose where right positives fall.
    return comb(left, pp) * comb(n - left, right - pp)


@lru_cache(32768)
def shared_law(first: tuple, second: tuple, total_pp: int):
    """Conditional PMF up to normalization. The common odds ratio cancels."""
    n0, x0, y0 = first
    n1, x1, y1 = second
    lo = max(0, x1 + y1 - n1, total_pp - min(x0, y0))
    hi = min(x1, y1, total_pp - max(0, x0 + y0 - n0))
    if lo > hi:
        raise ValueError("Incompatible single-site counts and pooled double positives")
    row = tuple(
        weights(n0, x0, y0, total_pp - v) * weights(n1, x1, y1, v)
        for v in range(lo, hi + 1)
    )
    factor = gcd(*row)
    return lo, tuple(x // factor for x in row)


@dataclass(frozen=True)
class Test:
    """Index 0 is the smallest feasible CAST double-protected count."""

    low: int
    coefficient: tuple[int, ...]
    index: int

    def __post_init__(self):
        if not 0 <= self.index < len(self.coefficient) or not all(
            type(n) is int and n > 0 for n in self.coefficient
        ):
            raise ValueError("Counts must give a contiguous, positive probability law")

    @property
    def variable(self):
        return len(self.coefficient) > 1

    @property
    def scale(self):
        return sum(self.coefficient)

    @property
    def excess(self):
        return Fraction(
            sum((self.index - j) * x for j, x in enumerate(self.coefficient)),
            self.scale,
        )

    @property
    def direction(self):
        diff = self.excess
        return (diff > 0) - (diff < 0)

    @property
    def expected(self):
        return self.low + self.index - self.excess

    def tail(self, direction, best=False):
        if direction == 1:
            p = self.coefficient[-1] if best else sum(self.coefficient[self.index :])
        elif direction == -1:
            p = self.coefficient[0] if best else sum(self.coefficient[: self.index + 1])
        else:
            raise ValueError("Specify the positive or negative direction")
        return Fraction(p, self.scale)

    def oriented(self, direction):
        """Shift minimum to zero and orient increases toward a fixed prediction."""
        if direction == 1:
            return self.coefficient, self.index
        if direction == -1:
            return self.coefficient[::-1], len(self.coefficient) - self.index - 1
        raise ValueError("A neutral table cannot choose a direction")


def condition(b6: Cells, cast: Cells) -> Test:
    lo, law = shared_law(margins(b6), margins(cast), b6[3] + cast[3])
    return Test(lo, law, cast[3] - lo)


def repeated(a: Test, b: Test, best=False):
    """Both libraries must support the same direction. Two possible directions."""
    if not (a.variable and b.variable):
        return Fraction(1)
    p = min(max(a.tail(d, best), b.tail(d, best)) for d in (-1, 1))
    return min(2 * p, Fraction(1))


def convolve(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for j, v in enumerate(b):
        for i, u in enumerate(a):
            out[i + j] += v * u
    return tuple(out)


def combine(chosen: Iterable[tuple[Test, int]]) -> Test:
    """Combine one held-out count per disjoint region. Each offset is fixed."""
    poly, observed = (1,), 0
    for table, sign in chosen:
        next_poly, index = table.oriented(sign)
        if table.variable:
            poly = convolve(poly, next_poly)
        observed += index
    return Test(0, poly, observed)


def critical(table: Test, alpha=Fraction(1, 20)):
    """Smallest count with inclusive tail at most alpha, or one above support."""
    if not 0 < alpha < 1:
        raise ValueError("The threshold must be between zero and one")
    running = 0
    stop = alpha * table.scale
    for k in range(len(table.coefficient) - 1, -1, -1):
        running += table.coefficient[k]
        if running > stop:
            return k + 1
    raise AssertionError("Probability did not sum to one")


def detection(table: Test, factor: int, alpha=Fraction(1, 20)):
    """Conditional probability to cross the threshold under a common odds-ratio shift."""
    if type(factor) is not int or factor <= 0:
        raise ValueError("Use a positive integer ratio")
    cutoff = critical(table, alpha)
    tilt = [x * factor**k for k, x in enumerate(table.coefficient)]
    return Fraction(sum(tilt[cutoff:]), sum(tilt))
