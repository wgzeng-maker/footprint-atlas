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


def grid(terms, factors):
    """Stream weights in consecutive k order, keeping only four sums per factor.

    Tilt the lower tail by f**k, rescaled to start at power zero. For the
    upper tail use Horner's rule so the *last* term has power zero, giving
    weights proportional to f**(-k) without retaining all the large integers.
    """
    fs = tuple(factors)
    if not fs or any(type(f) is not int or f < 1 for f in fs):
        raise ValueError("Use positive integer odds ratio factors")
    values = [[0, 0, 0, 0] for _ in fs]
    prev = None
    for n, (k, w) in enumerate(terms):
        if prev is not None and k != prev + 1:
            raise ValueError("Nonconsecutive conditional support")
        prev = k
        for f, t in zip(fs, values, strict=True):
            if f == 1:
                t[1] += w
                if k <= 0:
                    t[0] += w
                if k >= 0:
                    t[2] += w
                t[3] = t[1]
            else:
                lo = (
                    (w << ((f.bit_length() - 1) * n)) if not (f & (f - 1)) else w * f**n
                )
                t[1] += lo
                if k <= 0:
                    t[0] += lo
                t[3] = t[3] * f + w
                if k >= 0:
                    t[2] = t[2] * f + w
    if prev is None:
        raise ValueError("No possible tables")
    return {
        f: Result(Fraction(a, b), Fraction(c, d))
        for f, (a, b, c, d) in zip(fs, values, strict=True)
    }


def tails(terms, fold=1):
    return grid(terms, (fold,))[fold]


def conservative(lower, upper, factors):
    fs = tuple(factors)
    lo = grid(lower, fs)
    hi = lo if upper is None else grid(upper, fs)
    for f in fs:
        yield f, Result(lo[f].decrease, hi[f].increase)


def observed(tables):
    """Descriptive check on rows readable at both positions, within each table."""
    for table in tables:
        limits(table)
    return tails(weights([tuple(map(int, t[:4])) for t in tables]))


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
    yield from conservative(weights(a), None if a == b else weights(b), factors)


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
    result = tails(weights(chosen))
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


def single_condition(tables, budgets, factors):
    """Compute the same exclusion grid for the ordinary two-table comparison."""
    from .link_evidence import pair_weights

    x, y = tables
    a, b = budgets
    x0, x1 = extremes(x, a)
    y0, y1 = extremes(y, b)
    same = x0 == x1 and y0 == y1
    yield from conservative(
        pair_weights(x0, y1), None if same else pair_weights(x1, y0), factors
    )
