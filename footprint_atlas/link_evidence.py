"""Exact crossed checks for a change in two-site dependence at fixed margins."""

from dataclasses import dataclass
from fractions import Fraction
from math import comb
from .resolution import Law


def pair_weights(x, y):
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
        yield 0, 1
        return
    w = (
        comb(a + e, a - start)
        * comb(b + f, b + start)
        * comb(c + g, c + start)
        * comb(d + h, d - start)
    )
    yield start, w
    for k in range(start, stop):
        w = (
            w
            * ((a - k) * (d - k) * (f - k) * (g - k))
            // ((b + k + 1) * (c + k + 1) * (e + k + 1) * (h + k + 1))
        )
        yield k + 1, w


def pair_law(x, y):
    """Conditional law of shifts from the observed overlap."""
    steps = pair_weights(x, y)
    start, first = next(steps)
    return Law(start, (first, *(w for _, w in steps)))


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


@dataclass(frozen=True)
class Gap:
    """Difference in second-site protection given the first, 1 group minus 0 group."""

    observed: Fraction | None
    lower: Fraction | None
    upper: Fraction | None
    guaranteed: bool
    complete: int
    total: int


def gap(table):
    """Sharp probability differences. Digits in order 00,01,0?,10,11,1?,?0,?1,??.

    For each possible size of the first-site positive group, place as many
    second-site zeros there as possible to minimize its rate, filling unknown
    second sites in favor of a decrease. This simultaneously maximizes the
    second-site positive rate in the other group. Reverse for the maximum.
    """
    if len(table) != 9 or any(type(c) is not int or c < 0 for c in table):
        raise ValueError("Expected nine nonnegative counts in 0,1,? order")
    a, b, u, c, d, v, e, f, w = table
    seen = Fraction(d, c + d) - Fraction(b, a + b) if a + b and c + d else None
    n0, n1 = a + b + u, c + d + v
    missing = e + f + w
    low = high = None
    for take in range(missing + 1):
        rest = missing - take
        x, y = n1 + take, n0 + rest
        if not x or not y:
            continue
        small = Fraction(d + max(0, take - e - w), x) - Fraction(
            b + u + min(rest, f + w), y
        )
        big = Fraction(d + v + min(take, f + w), x) - Fraction(
            b + max(0, rest - e - w), y
        )
        if low is None or small < low:
            low = small
        if high is None or big > high:
            high = big
    return Gap(seen, low, high, min(n0, n1) > 0, a + b + c + d, sum(table))


@dataclass(frozen=True)
class Tipping:
    """Smallest number of incomplete rows opposing the complete-case sign.

    For positive association, an opposing row is 01 or 10. For a negative
    association it is 00 or 11. Reaching zero is sufficient. The witness is
    the completed 00,01,10,11 table, including all originally observed rows.
    """

    sign: int | None
    incomplete: int
    required: int | None
    witness: tuple[int, ...] | None


def tipping(table):
    """Sharp sensitivity of a pair association without imputing the missing reads.

    Work in the positive orientation, flipping column labels for a negative
    association. For k new off-diagonal rows, enumerate the number put in 01.
    At each split the product of the diagonal counts is concave in the
    allocation of the remaining rows to 00, so check just the two endpoints.
    """
    if len(table) != 9 or any(type(c) is not int or c < 0 for c in table):
        raise ValueError("Expected nine nonnegative counts in 0,1,? order")
    a, b, u, c, d, v, e, f, w = table
    total = u + v + e + f + w
    if not (a + b and c + d):
        return Tipping(None, total, None, None)
    if a * d == b * c:
        return Tipping(0, total, None, None)
    direction = 1 if a * d > b * c else -1

    def witness(k):
        for p, q, r, z in adverse_tables(table, k):
            if direction * (p * z - q * r) <= 0:
                return (p, q, r, z)
        return None

    # Every partial row currently on the diagonal can move to an allowed
    # off-diagonal cell. Complete rows already support both group denominators.
    if witness(total) is None:
        return Tipping(direction, total, None, None)
    left, right = -1, total
    while right > left + 1:
        mid = (left + right) // 2
        if witness(mid) is None:
            left = mid
        else:
            right = mid
    return Tipping(direction, total, right, witness(right))


def adverse_tables(table, k):
    """Evaluate both endpoints at each off-diagonal split in positive orientation."""
    a, b, u, c, d, v, e, f, w = table
    total = u + v + e + f + w
    direction = 1
    if a * d < b * c:
        direction = -1
        a, b, c, d, e, f = b, a, d, c, f, e

    # s new 01, t new 10. Fully missing rows can satisfy either deficit.
    for s in range(max(0, k - v - e - w), min(k, u + f + w) + 1):
        t = k - s
        if max(0, s - u - f) + max(0, t - v - e) > w:
            continue
        minimum = max(0, u - s) + max(0, e - t)
        maximum = total - k - max(0, f - s) - max(0, v - t)
        for j in (minimum, maximum):
            p, q, r, z = a + j, b + s, c + t, d + total - k - j
            yield (p, q, r, z) if direction == 1 else (q, p, z, r)


def opposed(table, limit):
    """Worst conditional gap under an upper limit on the number of opposing calls.

    For the positive orientation, moving a diagonal row to any allowed
    discordant state cannot raise the gap. At fixed discordant counts the
    gap is concave in the split of the remaining diagonal counts. For negative
    association, flip the two columns before applying this argument.
    """
    if type(limit) is not int or limit < 0:
        raise ValueError("Use a nonnegative integer limit")
    info = tipping(table)
    if not info.sign:
        return None

    def risk(t):
        a, b, c, d = t
        return Fraction(d, c + d) - Fraction(b, a + b)

    values = map(risk, adverse_tables(table, min(limit, info.incomplete)))
    return min(values) if info.sign > 0 else max(values)
