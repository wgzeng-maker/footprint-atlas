"""Attainable conditional evidence for a change beyond all proper subpatterns."""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import comb, prod


def count(v, positive=False):
    if type(v) is not int or v < int(positive):
        raise ValueError(
            "Expected " + ("a positive" if positive else "a nonnegative") + " integer"
        )
    return v


def donors(order):
    """Number of words of either parity."""
    return 1 << (count(order, True) - 1)


def balanced(n, m, t):
    """Product of binomial coefficients for t removals from each of m balanced bins."""
    q, r = divmod(n, m)
    return comb(q, t) ** (m - r) * comb(q + 1, t) ** r


@lru_cache(maxsize=4096, typed=True)
def denominator(order, n, k):
    """Sharp lower bound on a one-sided conditional p is 1 over this integer.

    A step exchanges the two parities. At either extremum, the relative mass
    t steps inward cannot exceed the product of C(donor,t) over both versions.
    Receiver bins starting empty and balanced donor bins achieve equality at
    every t. This bound uses sample sizes only.
    """
    m = donors(order)
    top = min(count(n), count(k)) // m
    if not top:
        return 1
    if m == 1:
        return comb(n + k, k)
    # Update the binomials together. Each ratio yields an exact integer
    # and needs only small factors even at large, uneven depths.
    a, b = divmod(n, m)
    c, d = divmod(k, m)
    term = total = 1
    for t in range(top):
        term *= (a - t) ** (m - b) * (a + 1 - t) ** b
        term *= (c - t) ** (m - d) * (c + 1 - t) ** d
        term //= (t + 1) ** (2 * m)
        total += term
    return total


def depth_floor(order, sizes):
    """Best possible one-sided tail over any observed words at the given depths."""
    pairs = list(sizes)
    if not pairs:
        raise ValueError("Need at least one stratum")
    return Fraction(1, prod(denominator(order, a, b) for a, b in pairs))


def balanced_depth(order, threshold, strata=1):
    """Least common depth per version per stratum that could reach the cutoff."""
    count(strata, True)
    if not 0 < threshold < 1:
        raise ValueError("Use a cutoff strictly between zero and one")
    lo = 0
    hi = donors(order)

    def ok(n):
        return Fraction(1, denominator(order, n, n) ** strata) <= threshold

    while not ok(hi):
        lo, hi = hi, 2 * hi
    while lo + 1 < hi:
        n = (hi + lo) // 2
        if ok(n):
            hi = n
        else:
            lo = n
    return hi


def signs(width):
    """A unit step increases the count of the fully protected word on version two."""
    return tuple(
        1 if (width - i.bit_count()) % 2 == 0 else -1 for i in range(2 * donors(width))
    )


def witness(order, n, k):
    """Construct a depth-optimal pair of integer histograms."""
    s = signs(order)
    m = donors(order)

    def one(n, side):
        q, r = divmod(count(n), m)
        v = iter([q + 1] * r + [q] * (m - r))
        return tuple(next(v) if z == side else 0 for z in s)

    return one(n, 1), one(k, -1)


@dataclass(frozen=True)
class Law:
    """Unnormalized null weights for consecutive shifts of the all-protected count."""

    start: int
    weights: tuple[int, ...]

    @property
    def minimum(self):
        return Fraction(min(self.weights[0], self.weights[-1]), sum(self.weights))

    def tail(self, direction):
        if direction not in (-1, 1):
            raise ValueError("Choose a positive or negative direction")
        active = (
            self.weights[-self.start :]
            if direction > 0
            else self.weights[: 1 - self.start]
        )
        return Fraction(sum(active), sum(self.weights))

    def endpoint(self, direction):
        if direction not in (-1, 1):
            raise ValueError("Choose a positive or negative direction")
        return Fraction(self.weights[0 if direction < 0 else -1], sum(self.weights))

    @property
    def mean_shift(self):
        return Fraction(
            sum((i + self.start) * w for i, w in enumerate(self.weights)),
            sum(self.weights),
        )


def law(left, right):
    """Conditional exact law for two versions in one stratum, absent missing words."""
    left, right = tuple(left), tuple(right)
    order = len(left).bit_length() - 1
    if len(left) != len(right) or order < 1 or (1 << order) != len(left):
        raise ValueError("Use equally long tables of 2, 4, 8 or more binary words")
    for x in left + right:
        count(x)
    # Min/max transfers are determined by the smallest donor count.
    pairs = [
        (a, b) if z == 1 else (b, a)
        for a, b, z in zip(left, right, signs(order), strict=True)
    ]
    low = -min(b for a, b in pairs)
    high = min(a for a, b in pairs)
    if low == high:
        return Law(0, (1,))
    values = tuple(
        prod(comb(a + b, a - d) for a, b in pairs) for d in range(low, high + 1)
    )
    return Law(low, values)


def combine(laws):
    """Convolve independent strata, conditioning on each stratum's own margins."""
    h = [1]
    start = 0
    used = False
    for z in laws:
        used = True
        start += z.start
        u = [0] * (len(h) + len(z.weights) - 1)
        for i, v in enumerate(h):
            for j, w in enumerate(z.weights):
                u[i + j] += v * w
        h = u
    if not used:
        raise ValueError("Need at least one stratum")
    return Law(start, tuple(h))


@dataclass(frozen=True)
class Resolution:
    order: int
    sizes: tuple[tuple[int, int], ...]
    distribution: Law

    @property
    def floor(self):
        return depth_floor(self.order, self.sizes)

    @property
    def possible(self):
        return len(self.distribution.weights)

    def limitation(self, threshold, direction=None):
        if not 0 < threshold < 1:
            raise ValueError("Use a cutoff strictly between zero and one")
        if all(min(sizes) < donors(self.order) for sizes in self.sizes):
            return "too few for any exchange"
        if self.floor > threshold:
            return "depth below cutoff"
        if self.possible == 1:
            return "fixed by margins"
        d = self.distribution
        minimum = d.minimum if direction is None else d.endpoint(direction)
        if minimum > threshold:
            return "margins below cutoff"
        return "testable"


def analyze(samples):
    """Accept one (reference, alternative) pair of integer word counts per stratum."""
    samples = [(tuple(x), tuple(y)) for x, y in samples]
    if len({len(a) for a, b in samples}) != 1:
        raise ValueError("Need strata with the same number of words")
    d = combine(law(a, b) for a, b in samples)
    size = tuple((sum(a), sum(b)) for a, b in samples)
    result = Resolution(len(samples[0][0]).bit_length() - 1, size, d)
    if d.minimum < result.floor:
        raise ArithmeticError("Conditional tail contradicts the count bound")
    return result


def orient(z, direction):
    """Align the evidence to a pilot direction. Remove common integer factors."""
    from math import gcd

    if direction == 0:
        return Law(0, (1,))
    if direction not in (-1, 1):
        raise ValueError("Use -1, 0 or 1 for the predicted direction")
    common = gcd(*z.weights)
    weights = tuple(x // common for x in z.weights)
    if direction > 0:
        return Law(z.start, weights)
    return Law(-z.start - len(weights) + 1, weights[::-1])


def interval(z, alpha=0.05):
    """Numerically invert inclusive conditional tails for a common log odds tilt.

    Returns log units. The lower (upper) endpoint is unbounded at the lower
    (upper) end of the support. This is a working model for heterogeneous regions.
    """
    from math import exp, fsum, inf, log

    if not 0 < alpha < 1 or not z.start <= 0 < z.start + len(z.weights):
        raise ValueError("Invalid level or support")

    def lower(a):
        if a.start == 0:
            return -inf
        values = [log(x) for x in a.weights]

        def probability(t):
            weights = [x + t * (i + a.start) for i, x in enumerate(values)]
            top = max(weights)
            mass = [exp(x - top) for x in weights]
            return fsum(mass[-a.start :]) / fsum(mass)

        low, high = -1.0, 1.0
        while probability(low) > alpha / 2:
            low *= 2
        while probability(high) < alpha / 2:
            high *= 2
        for _ in range(60):
            mid = (low + high) / 2
            if probability(mid) < alpha / 2:
                low = mid
            else:
                high = mid
        return (low + high) / 2

    return lower(z), -lower(orient(z, -1))
