"""Exact crossed checks for a change in two-site dependence at fixed margins."""

from dataclasses import dataclass
from fractions import Fraction
from math import comb
from .resolution import Law


def pair_law(x, y):
    """Consecutive ratios of exact conditional weights. Inputs ordered 00,01,10,11."""
    if (
        len(x) != 4
        or len(y) != 4
        or any(type(t) is not int or t < 0 for z in (x, y) for t in z)
    ):
        raise ValueError("Supply two four-cell tables of nonnegative counts")
    a, b, c, d = x
    e, f, g, h = y
    start = -min(b, c, e, h)
    stop = min(a, d, f, g)
    if start == stop:
        return Law(0, (1,))
    w = (
        comb(a + e, a - start)
        * comb(b + f, b + start)
        * comb(c + g, c + start)
        * comb(d + h, d - start)
    )
    weights = [w]
    for k in range(start, stop):
        w = (
            w
            * ((a - k) * (d - k) * (f - k) * (g - k))
            // ((b + k + 1) * (c + k + 1) * (e + k + 1) * (h + k + 1))
        )
        weights.append(w)
    return Law(start, tuple(weights))


def ratios(law):
    """Denominator, inclusive tails and most extreme attainable tails."""
    weights = law.weights
    total = sum(weights)
    low = sum(weights[: -law.start + 1])
    high = total - low + weights[-law.start]
    return total, low, high, weights[0], weights[-1]


def worst(a, b, col):
    if a[col] * b[0] >= b[col] * a[0]:
        return a[col], a[0]
    return b[col], b[0]


def best_direction(a, b, i):
    # Resolve an exact two-sided tie toward the positive direction.
    x, y = worst(a, b, i)
    z, w = worst(a, b, i + 1)
    return (-1, x, y) if x * w < z * y else (1, z, w)


@dataclass(frozen=True)
class Result:
    sign: int
    numerator: int
    denominator: int
    minimum_numerator: int
    minimum_denominator: int

    def tail(self):
        return Fraction(self.numerator, self.denominator)

    def budget(self):
        return Fraction(self.minimum_numerator, self.minimum_denominator)

    def passes(self, family):
        return 40 * family * self.numerator <= self.denominator

    def possible(self, family):
        return 40 * family * self.minimum_numerator <= self.minimum_denominator

    def better(self, other):
        return self.numerator * other.denominator < other.numerator * self.denominator


def crossed(first, second):
    """Use opposite evaluation halves to avoid matched simulation noise within a test."""
    a, b = (ratios(pair_law(first[j], second[1 - j])) for j in (0, 1))
    sign, x, y = best_direction(a, b, 1)
    _, u, v = best_direction(a, b, 3)
    return Result(sign, x, y, u, v)
