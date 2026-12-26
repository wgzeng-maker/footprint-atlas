"""Finite conditional experiments for the allocation of pooled binary patterns.

All analytic power ceilings use integer arithmetic on supplied decimal weights.
Numerical probability arrays are separate and used for scores and ROC summaries.
"""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, isqrt, lcm, log, prod
import numpy as np
from footprint_atlas.core import check

PREC = 10**24
CONSTRAINTS = ("total", "site", "burden", "pair")


def exact_weights(row):
    """Positive decimal strings to integers, retaining proportionality exactly."""
    q = [Fraction(x) for x in row]
    check(q and min(q) > 0, "Expected strictly positive weights")
    common = lcm(*(x.denominator for x in q))
    u = tuple(int(x * common) for x in q)
    d = gcd(*u)
    return tuple(v // d for v in u)


def matrix(width, mode):
    """Sufficient statistics of each binary pattern, in ascending binary order."""
    check(mode in CONSTRAINTS and 1 <= width <= 12, "Invalid conditioning rule")
    for x in product((0, 1), repeat=width):
        row = (1,)
        if mode != "total":
            row += x
        if mode == "pair":
            row += tuple(a * b for a, b in combinations(x, 2))
        if mode == "burden":
            row += tuple(int(sum(x) == i) for i in range(width + 1))
        yield row


def allocations(reference, variant, first, second, mode):
    """Enumerate pairs of integers (null multiplicity, likelihood factor).

    Each call has a fixed pooled histogram h. For pattern j allocate m copies
    to the second group, count combinations, and multiply the model weight
    first[j]**(h[j]-m) * second[j]**m. Reject impossible prefixes by capacity.
    """
    n = len(reference)
    width = n.bit_length() - 1
    check(
        1 << width == n == len(variant) == len(first) == len(second),
        "Incompatible pattern grids",
    )
    check(
        all(type(u) is int and u >= 0 for r in (reference, variant) for u in r)
        and all(type(u) is int and u > 0 for r in (first, second) for u in r),
        "Expected integer inputs",
    )
    cols = list(matrix(width, mode))
    groups = []
    for j, (r, t) in enumerate(zip(reference, variant, strict=True)):
        h = r + t
        if not h:
            continue
        factors = tuple(
            (comb(h, i), first[j] ** (h - i) * second[j] ** i) for i in range(h + 1)
        )
        groups.append((h, t, cols[j], factors))
    groups.sort(key=lambda x: x[0])
    k = len(cols[0])
    wanted = tuple(sum(t * row[i] for h, t, row, _ in groups) for i in range(k))
    room = [(0,) * k for _ in range(len(groups) + 1)]
    for a in range(len(groups) - 1, -1, -1):
        h, t, row, _ = groups[a]
        room[a] = tuple(h * x + y for x, y in zip(row, room[a + 1], strict=True))

    def visit(a, need, count, factor):
        if a == len(groups):
            check(not any(need), "Incorrect constraint")
            yield count, factor
            return
        h, _, col, z = groups[a]
        capacity = room[a + 1]
        lo = max(0, need[0] - capacity[0])
        hi = min(h, need[0])
        for i in range(1, k):
            if col[i]:
                lo = max(lo, need[i] - capacity[i])
                hi = min(hi, need[i])
            elif need[i] > capacity[i]:
                return
        for n2 in range(lo, hi + 1):
            ways, weight = z[n2]
            after = (
                (need[0] - n2,)
                if k == 1
                else tuple(need[i] - col[i] * n2 for i in range(k))
            )
            yield from visit(a + 1, after, count * ways, factor * weight)

    return visit(0, wanted, 1, 1)


def ceildiv(a, b):
    return -(-a // b)


def root_up(k):
    a = isqrt(k)
    return a + int(a * a < k)


@dataclass(frozen=True)
class Budget:
    """Affinity rounded down and likelihood-ratio second moment rounded up."""

    affinity: int
    moment: int

    def __post_init__(self):
        check(0 <= self.affinity <= PREC <= self.moment, "Invalid moment bounds")

    @staticmethod
    def combine(items):
        h = m = PREC
        for t in items:
            h = h * t.affinity // PREC
            m = ceildiv(m * t.moment, PREC)
        return Budget(h, m)

    def upper(self, den=20):
        """Both ceilings on conditional power at size 1/den, in units of 1/PREC."""
        check(type(den) is int and den >= 2, "Invalid size")
        h = self.affinity
        if den * h * h <= PREC**2:
            affinity = PREC
        else:
            val = h + root_up((den - 1) * (PREC**2 - h * h))
            affinity = min(PREC, ceildiv(val**2, den * PREC))
        variance = min(
            PREC, ceildiv(PREC + root_up((den - 1) * (self.moment - PREC) * PREC), den)
        )
        return affinity, variance


@dataclass
class Law:
    count: int
    assignments: int
    budget: Budget
    relative: np.ndarray
    null: np.ndarray
    alt: np.ndarray
    observed: float
    information: float
    inverse: float

    @property
    def changes(self):
        return self.budget.moment > PREC


def distribution(reference, variant, first, second, mode):
    """The observed likelihood ratio, conditional laws and integer certificates."""
    s1, s2 = exact_weights(first), exact_weights(second)
    common = tuple(gcd(a, b) for a, b in zip(s1, s2, strict=True))
    s1 = tuple(a // g for a, g in zip(s1, common, strict=True))
    s2 = tuple(a // g for a, g in zip(s2, common, strict=True))
    r0 = prod(
        a**n * b**m for a, b, n, m in zip(s1, s2, reference, variant, strict=True)
    )
    experiment = weighted_law(allocations(reference, variant, s1, s2, mode), r0)
    if mode == "total":
        check(
            experiment.assignments == comb(sum(reference) + sum(variant), sum(variant)),
            "Assignment count",
        )
    return experiment


def weighted_law(events, r0):
    """Integer null multiplicities and forecast factors, including the observation."""
    total = weighted = squared = h = 0
    ratio = []
    weight = []
    for w, r in events:
        check(w > 0 and r > 0 and r0 > 0, "Positive integer masses required")
        total += w
        weighted += w * r
        squared += w * r * r
        h += w * isqrt(r * PREC**2)
        weight.append(w)
        ratio.append(r / r0)
    check(total > 0 and 1 in ratio, "Actual observation must be possible")
    if total * squared == weighted * weighted:
        return Law(
            len(weight),
            total,
            Budget(PREC, PREC),
            np.zeros(1),
            np.ones(1),
            np.ones(1),
            0.0,
            0.0,
            0.0,
        )
    lower = h * PREC // root_up(total * weighted * PREC**2)
    upper = ceildiv(PREC * total * squared, weighted * weighted)
    obs = log((total * r0) / weighted)
    v = np.log(np.asarray(ratio))
    p = np.array(weight, float) / total
    q = p * np.exp(v + obs)
    check(
        abs(sum(p) - 1) < 1e-9 and abs(sum(q) - 1) < 1e-9 and np.isfinite(v).all(),
        "Normalized likelihoods",
    )
    p /= p.sum()
    q /= q.sum()
    info = float(q @ (v + obs))
    reverse = float(-p @ (v + obs))
    check(min(info, reverse) > -1e-11, "Negative information")
    return Law(len(weight), total, Budget(lower, upper), v, p, q, obs, info, reverse)
