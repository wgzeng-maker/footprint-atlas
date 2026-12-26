"""Possible and random pairings of missing calls with fixed site totals.

The nine counts have the pair-ledger order 00 01 10 11 0x 1x x0 x1 xx.
The two budgets say exactly how many missing calls are set to 1 in the
respective columns. They describe a sensitivity analysis, not observed labels.
"""

from collections import Counter
from fractions import Fraction
from math import comb
from numbers import Integral
from .cooccurrence import limits


def rounded(known_ones, known, missing):
    """Match the positive fraction of known calls, rounding exact halves up."""
    if (
        not all(
            isinstance(x, Integral) and not isinstance(x, bool)
            for x in (known_ones, known, missing)
        )
        or known <= 0
        or not 0 <= known_ones <= known
        or missing < 0
    ):
        raise ValueError("Need measured sites with valid counts")
    return (2 * int(missing) * int(known_ones) + int(known)) // (2 * int(known))


def budgets(h):
    limits(h)
    a, b, c, d, e, f, g, j, u = map(int, h)
    return rounded(c + d + f, a + b + c + d + e + f, g + j + u), rounded(
        b + d + j, a + b + c + d + g + j, e + f + u
    )


def joint(h, left, right):
    """Sharp interval for the completed 11 count, separately for this pair."""
    limits(h)
    _, _, _, d, e, f, g, j, u = map(int, h)
    if not all(
        isinstance(x, Integral) and not isinstance(x, bool) and 0 <= x <= n
        for x, n in ((left, g + j + u), (right, e + f + u))
    ):
        raise ValueError("Missing positives outside possible totals")
    p, q = int(left), int(right)
    lo = d + max(0, max(0, p - g) + max(0, q - e) - u)
    hi = d + min(p, j) + min(q, f) + min(u, max(0, p - j), max(0, q - f))
    return lo, hi


def law(h, left, right):
    """Exact mass of the 11 count for independent uniform fixed-size assignments."""
    lo, hi = joint(h, left, right)
    _, _, _, d, e, f, g, j, u = map(int, h)
    p, q = int(left), int(right)
    total = comb(g + j + u, p) * comb(e + f + u, q)
    result = Counter()
    for n in range(max(0, p - j - g), min(p, u) + 1):
        # n left positives among xx. Of the e+f+u unknown right calls,
        # exactly f+n now have left positive. Right assignments are uniform.
        masses = [
            (d + i, comb(u, n) * comb(j, i) * comb(g, p - i - n))
            for i in range(max(0, p - n - g), min(j, p - n) + 1)
        ]
        for t in range(max(0, q - e - u + n), min(q, f + n) + 1):
            other = comb(f + n, t) * comb(e + u - n, q - t)
            for k, w in masses:
                result[k + t] += w * other
    if min(result) != lo or max(result) != hi or sum(result.values()) != total:
        raise ValueError("Fixed-margin mass check failed")
    return {k: Fraction(v, total) for k, v in sorted(result.items())}


def fractions(h):
    """Joint and both conditional ranges under one specified column-count rule.

    The observed proportion is applied to unknown cells in each column, with
    half-up rounding. This is a sensitivity analysis, never a point estimate.
    """
    p, q = budgets(h)
    lo, hi = joint(h, p, q)
    n = sum(map(int, h))
    left = int(h[2] + h[3] + h[5]) + p
    right = int(h[1] + h[3] + h[7]) + q
    return tuple(
        (Fraction(lo, size), Fraction(hi, size)) if size else None
        for size in (n, left, right)
    )
