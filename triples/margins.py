"""Exact small-table comparisons beyond site pairs, with optional library sharing."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import factorial, prod
from operator import add, sub

from footprint_atlas.core import check
from pairing import laws
from footprint_atlas import triples as parity


def patterns(counts):
    width = len(counts).bit_length() - 1
    check(
        1 << width == len(counts) and width in (3, 4), "Expected eight or sixteen cells"
    )
    return width


def project(hist, omit):
    """Sum over one position. Positions go from 0 (left) through 3 (right)."""
    check(patterns(hist) == 4 and omit in range(4), "Choose one position of four")
    out = [0] * 8
    mask = 1 << (3 - omit)
    for word, value in enumerate(hist):
        out[((word // (2 * mask)) * mask) + (word % mask)] += value
    return tuple(out)


def odds(hist):
    check(
        patterns(hist) == 3 and min(hist) > 0, "Positive weights on a triple required"
    )
    return Fraction(
        prod(hist[i] for i in parity.ODD), prod(hist[i] for i in parity.EVEN)
    )


def choose(models):
    """Maximum absolute change in log three-way odds using exact rational order."""
    a, b = models

    def key(j):
        ratio = odds(project(b, j)) / odds(project(a, j))
        return max(ratio, 1 / ratio)

    return max(range(4), key=key)


def lower(hist, order):
    """Number of observations positive on each subset of size up to order."""
    return {
        mask: sum(k for i, k in enumerate(hist) if i & mask == mask)
        for mask in range(len(hist))
        if mask.bit_count() <= order
    }


def compatible(hist, order):
    """Enumerate exactly the nonnegative integer tables at all fixed lower margins.

    Orient each site by its rarer category for efficiency. Choose counts at
    patterns with more than 'order' ones. All other entries follow by descending
    subset inversion. Every omitted branch exceeds at least one fixed count.
    """
    width = patterns(hist)
    check(
        order in (2, 3) and order < width,
        "Fix pairs of three or four, or triples of four",
    )
    check(all(type(v) is int and v >= 0 for v in hist), "Expected nonnegative counts")
    cells = range(len(hist))
    invert = sum(k for k, x in lower(hist, 1).items() if k and x * 2 > sum(hist))
    bounds = lower([hist[i ^ invert] for i in cells], order)
    high = sorted(
        (i for i in cells if i not in bounds), key=int.bit_count, reverse=True
    )
    low = sorted(bounds, key=int.bit_count, reverse=True)
    uses = {i: [k for k in bounds if k & i == k and k != i] for i in cells}
    known = {i: [j for j in low if j & i == i and i != j] for i in low}
    out = [0] * len(hist)

    def visit(j):
        if j == len(high):
            for i in low:
                val = bounds[i] - sum(out[k] for k in known[i])
                if val < 0:
                    return
                out[i] = val
            yield tuple(out[i ^ invert] for i in cells)
            return
        i = high[j]
        for v in range(1 + min(bounds[k] for k in uses[i])):
            out[i] = v
            for k in uses[i]:
                bounds[k] -= v
            yield from visit(j + 1)
            for k in uses[i]:
                bounds[k] += v

    yield from visit(0)


def count(row):
    return factorial(sum(row)) // prod(factorial(n) for n in row)


@lru_cache(maxsize=4096)
def possibilities(hist, order):
    res = {v: count(v) for v in compatible(hist, order)}
    check(hist in res, "Observed histogram absent")
    return res


def combine(a, b, fn=add):
    return tuple(fn(x, y) for x, y in zip(a, b, strict=True))


def totals(samples, order):
    """Pool tables of the same version while retaining all library pair margins."""
    result = Counter({(0,) * len(samples[0]): 1})
    ways = Counter(result)
    for hist in samples:
        following = Counter()
        more = Counter()
        for a, n in result.items():
            for b, m in possibilities(hist, order).items():
                t = combine(a, b)
                following[t] += n * m
                more[t] += ways[a]
        result = following
        ways = more
    return result, ways


def scale(weights, hist):
    return prod(x**n for x, n in zip(weights, hist, strict=True))


@dataclass(frozen=True)
class Trial:
    configurations: int
    law: laws.Law
    factors: tuple
    actual: int


def absolute(hist, weights, order=2):
    """No shared nuisance. The high-order terms of one version have a fixed prediction."""
    rows = possibilities(hist, order)
    actual = scale(weights, hist)
    factors = tuple((n, scale(weights, h)) for h, n in rows.items())
    return Trial(len(rows), laws.weighted_law(factors, actual), factors, actual)


def difference(groups, weights, order=2):
    """Per-table margins, one pooled pattern histogram across all supplied libraries.

    Nuisance higher-order terms common to both versions and to all libraries
    vanish. A forecast tilt is constant over all tables with the same version
    totals. Combine their null masses before evaluating the likelihood ratios.
    """
    check(
        groups and all(len(g) == 2 for g in groups) and len(weights) == 2,
        "Need two versions",
    )
    first, second = zip(*groups, strict=True)
    lhs, u = totals(first, order)
    rhs, v = totals(second, order)
    a, b = [tuple(map(sum, zip(*rows, strict=True))) for rows in (first, second)]
    pool = combine(a, b)

    def factor(x, y):
        return scale(weights[0], x) * scale(weights[1], y)

    actual = factor(a, b)
    factors = []
    count = 0
    for x, n in lhs.items():
        y = combine(pool, x, sub)
        if y in rhs:
            count += u[x] * v[y]
            factors.append((n * rhs[y], factor(x, y)))
    return Trial(count, laws.weighted_law(factors, actual), tuple(factors), actual)
