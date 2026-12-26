"""Does the original-to-alternative odds contrast differ from baseline?

Table order is original baseline, alternative baseline, original comparison,
alternative comparison. Within each, 00,01,10,11 come first, then 0x,1x,x0,x1,xx.
Use fixed read membership in the four mutually exclusive groups. Conditioning
on margins and lower-order interactions leaves a one-dimensional distribution.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import comb, lcm, prod

from .odds_change import Result, extremes
from .cooccurrence import limits

# Numerator of (comparison alt / comparison wt) / (base alt / base wt).
POSITIVE = (True, False, False, True)


def weights(tables):
    """Conditional weights at no interaction, indexed by displacement from data."""
    if len(tables) != 4 or any(
        len(t) != 4 or any(type(v) is not int or v < 0 for v in t) for t in tables
    ):
        raise ValueError("Four complete tables of nonnegative integers required")
    q, r = [], []
    for (a, b, c, d), plus in zip(tables, POSITIVE, strict=True):
        q.extend((b, c) if plus else (a, d))
        r.extend((a, d) if plus else (b, c))
    first, last = -min(r), min(q)
    if first == last:
        yield 0, 1
        return
    # Pair the two cells within each row. The kth term conditions on the
    # two margins of each table and on every three-way margin of the cube.
    u = prod(comb(a + b, a - first) for a, b in zip(q, r, strict=True))
    yield first, u
    for k in range(first, last):
        u = u * prod(a - k for a in q) // prod(b + k + 1 for b in r)
        yield k + 1, u


def tails(terms, fold=1):
    """Test at 1 or exclude ratios >= fold and <= 1/fold, inclusively.

    For a decrease test use weights tilted by fold**k. For the increase
    test tilt by fold**(-k). Scale each set to integers before summation.
    """
    if type(fold) is not int or fold < 1:
        raise ValueError("Use a positive integer odds ratio factor")
    if not terms:
        raise ValueError("No possible tables")
    first, last = terms[0][0], terms[-1][0]
    if fold == 1:
        den = sum(w for k, w in terms)
        return Result(
            Fraction(sum(w for k, w in terms if k <= 0), den),
            Fraction(sum(w for k, w in terms if k >= 0), den),
        )

    def mass(x, n):
        return (
            x << ((fold.bit_length() - 1) * n) if not fold & (fold - 1) else x * fold**n
        )

    left = right = down = up = 0
    for k, w in terms:
        lo = mass(w, k - first)
        hi = mass(w, last - k)
        down += lo
        up += hi
        if k <= 0:
            left += lo
        if k >= 0:
            right += hi
    return Result(Fraction(left, down), Fraction(right, up))


def observed(tables):
    """Descriptive check on rows readable at both positions, within each table."""
    for table in tables:
        limits(table)
    return tails(tuple(weights([tuple(map(int, t[:4])) for t in tables])))


def completions(tables, budgets=(0, 0, 0, 0)):
    if len(tables) != 4 or len(budgets) != 4:
        raise ValueError("Supply four tables and four record budgets")
    choices = [extremes(t, b) for t, b in zip(tables, budgets, strict=True)]
    return tuple(
        tuple(pair[int(plus) ^ s] for pair, plus in zip(choices, POSITIVE, strict=True))
        for s in (0, 1)
    )


def bounds(tables, budgets=(0, 0, 0, 0), factors=(1,)):
    """Largest p per tail over all allowed corrections and all missing calls."""
    a, b = completions(tables, budgets)
    lo = tuple(weights(a))
    hi = lo if a == b else tuple(weights(b))
    for fold in factors:
        lower = tails(lo, fold)
        upper = lower if hi is lo else tails(hi, fold)
        yield fold, Result(lower.decrease, upper.increase)


def worst(tables, budgets=(0, 0, 0, 0)):
    return next(bounds(tables, budgets))[1]


@dataclass(frozen=True)
class Witness:
    rate: Fraction
    budgets: tuple
    tables: tuple
    p: Fraction


def witness(tables, sign, rate):
    if not isinstance(rate, Fraction) or not 0 <= rate <= 1 or sign not in (-1, 1):
        raise ValueError("Use an exact error fraction and a change direction")
    budgets = tuple(int(sum(map(int, t)) * rate) for t in tables)
    chosen = completions(tables, budgets)[int(sign > 0)]
    result = tails(tuple(weights(chosen)))
    return Witness(
        rate, budgets, chosen, result.increase if sign > 0 else result.decrease
    )


def tipping(tables, sign, family):
    if type(family) is not int or family < 1:
        raise ValueError("Family must count at least one comparison")

    def fails(w):
        return 40 * family * w.p > 1

    start = witness(tables, sign, Fraction(0))
    if fails(start):
        return start
    scale = lcm(*(sum(map(int, t)) for t in tables))
    lo, hi = 0, scale
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if fails(witness(tables, sign, Fraction(mid, scale))):
            hi = mid
        else:
            lo = mid
    return witness(tables, sign, Fraction(hi, scale))
