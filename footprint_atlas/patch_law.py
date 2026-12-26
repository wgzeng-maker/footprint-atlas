"""Finite conditional tests of a threshold count on the same molecules.

For a common distribution tilted by a per-site log odds shift, the pooled
words and version-specific column totals remove the nuisance parameters.
We count *labeled* assignments to the favored version, including their exact
binomial multiplicities. There is no fitted model or independent-site null.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, gcd, prod

from .patch_bounds import positive
from .dominance import integer


@dataclass(frozen=True)
class Shift:
    """Integer masses on consecutive offsets from the observed count.

    Interior zero coefficients are allowed, including in stochastic envelopes.
    """

    low: int
    weights: tuple[int, ...]

    def __post_init__(self):
        if (
            type(self.low) is not int
            or not self.weights
            or not isinstance(self.weights, tuple)
            or not self.weights[0]
            or not self.weights[-1]
            or any(type(w) is not int or w < 0 for w in self.weights)
        ):
            raise ValueError("Expected a support origin and nonnegative integer masses")

    @property
    def scale(self):
        return sum(self.weights)

    @property
    def high(self):
        return self.low + len(self.weights) - 1

    @property
    def p(self):
        return Fraction(sum(self.weights[max(0, -self.low) :]), self.scale)

    @property
    def best(self):
        return Fraction(self.weights[-1], self.scale)

    @property
    def excess(self):
        return Fraction(
            -sum(i * w for i, w in enumerate(self.weights, self.low)), self.scale
        )

    def add(self, other):
        values = [0] * (len(self.weights) + len(other.weights) - 1)
        for i, x in enumerate(self.weights):
            for j, y in enumerate(other.weights):
                values[i + j] += x * y
        return Shift(self.low + other.low, tuple(values))


FIXED = Shift(0, (1,))


def normalized(weights, observed):
    if not (0 <= observed < len(weights) and weights[observed]):
        raise ValueError("Observed count is absent from conditional support")
    first = next(i for i, x in enumerate(weights) if x)
    last = max(i for i, x in enumerate(weights) if x)
    scale = gcd(*weights)
    return Shift(first - observed, tuple(w // scale for w in weights[first : last + 1]))


def hypergeom(other, favored):
    """Inputs are (negative, positive) in the two versions of one stratum."""
    n, m = sum(other), sum(favored)
    b = favored[1]
    pooled = other[1] + b
    lo, hi = max(0, pooled - n), min(pooled, m)
    h = [comb(m, v) * comb(n, pooled - v) for v in range(lo, hi + 1)]
    return normalized(h, b - lo)


def anchor_table(words, threshold, bit):
    table = [0] * 4
    for w, count in words.items():
        table[2 * bool(w & bit) + int(w.bit_count() >= threshold)] += count
    return tuple(table)


def anchor_shift(first, second):
    if len(first) != 4 or len(second) != 4:
        raise ValueError("Need one two by two table per version")
    for n in (*first, *second):
        integer(n)
    return hypergeom(first[:2], second[:2]).add(hypergeom(first[2:], second[2:]))


def directions(keys):
    """Redundant linear rows speed pruning without changing feasible tables.

    The two orderings of each contrast are implicit. The set contains
    the constant, every column and its complement and differences of columns.
    """
    ones = (1,) * len(keys)
    checks = {ones}
    sites = []
    for i in range(max(keys).bit_length()):
        row = tuple((word >> i) & 1 for word in keys)
        if not any(row) or all(row):
            continue
        comp = tuple(1 - x for x in row)
        if row not in checks:
            sites.append(row)
            checks.update((row, comp))
    for a, b in combinations(sites, 2):
        for c in (b, tuple(1 - x for x in b)):
            d = tuple(u - v for u, v in zip(a, c, strict=True))
            if any(d):
                checks.add(d)
    return sorted(checks)


def order_columns(counts, rows):
    """Eliminate a small support first. Leave large multiplicities until late."""
    remains = set(range(len(counts)))
    supports = {tuple(i for i, v in enumerate(r) if v) for r in rows}
    out = []
    while remains:
        _, ix = min(
            (prod(counts[i] + 1 for i in support), support) for support in supports
        )
        for j in sorted(ix, key=lambda j: (counts[j], j)):
            out.append(j)
            remains.remove(j)
        supports = {tuple(i for i in u if i in remains) for u in supports}
        supports.discard(())
    return out


def packed_budget(keys, counts, chosen):
    """Pack independent nonnegative bounds using a guard bit in every slot."""
    rows = directions(keys)
    order = order_columns(counts, rows)
    bits = sum(counts).bit_length() + 1
    need = mask = 0
    give_a, give_b = [0] * len(keys), [0] * len(keys)
    for i, row in enumerate(rows):
        # For each linear row d include both d and -d. Given a row total,
        # sum(A on d=1) + sum(B on d=-1) is a fixed nonnegative integer.
        for j, sign in enumerate((1, -1)):
            bit = bits * (2 * i + j)
            mask |= 1 << (bit + bits - 1)
            slack = 0
            for k, v in enumerate(row):
                if v == sign:
                    give_a[k] |= 1 << bit
                    slack += counts[k] - chosen[k]
                elif v == -sign:
                    give_b[k] |= 1 << bit
                    slack += chosen[k]
            need |= slack << bit
    return order, need, mask, give_a, give_b


def allocations(first, second, k, *, state_budget=None):
    """Coefficient polynomial for the favored positive count at fixed site totals."""
    positive(k)
    for mapping in (first, second):
        for key, num in mapping.items():
            integer(key)
            integer(num)
    pooled = Counter(first) + Counter(second)
    keys = sorted(pooled)
    if not keys:
        return FIXED
    counts = [pooled[w] for w in keys]
    alt = [second.get(w, 0) for w in keys]
    high = [w.bit_count() >= k for w in keys]
    observed = sum(v * flag for v, flag in zip(alt, high, strict=True))
    if not any(high) or all(high) or not sum(alt) or sum(alt) == sum(counts):
        return FIXED
    if state_budget is not None:
        positive(state_budget)
        if len(keys) > 400 or sum(counts) > 4096 or max(keys).bit_length() > 96:
            raise ValueError(
                "This exact test is for small spans. Reduce the set of positions or omit --exact"
            )
    order, need, mask, aa, bb = packed_budget(keys, counts, alt)
    # Each coefficient is at most 2^N. Multiply by a threshold indeterminate
    # by shifting a whole slot, without carrying into adjacent coefficients.
    slot = sum(counts) + 1
    moves = []
    for j in order:
        h = counts[j]
        moves.append(
            [
                (aa[j] * (h - x) + bb[j] * x, comb(h, x), slot * x if high[j] else 0)
                for x in range(h + 1)
            ]
        )

    cache_size = min(
        120000,
        max(1, (128 * 1024**2) // (256 + (mask.bit_length() + slot * slot) // 8)),
    )
    visited = 0

    @lru_cache(maxsize=cache_size)
    def visit(index, left):
        nonlocal visited
        visited += 1
        if state_budget is not None and visited > state_budget:
            raise ValueError(
                "Exact test exceeded its state budget. Raise --max-states or omit --exact"
            )
        if index == len(moves):
            return int(left == 0)
        total = 0
        for consume, ways, shift in moves[index]:
            residue = left - consume
            if residue & mask:
                continue
            total += (visit(index + 1, residue) * ways) << shift
        return total

    try:
        coeff = visit(0, need)
    finally:
        visit.cache_clear()
    words = []
    while coeff:
        words.append(coeff & ((1 << slot) - 1))
        coeff >>= slot
    return normalized(words, observed)


def envelope(family, upper, precision=10**16):
    """Round cumulative mass outwards in stochastic order.

    The upper distribution rounds the *minimum CDF* down. Its upper tail
    bounds every member from above. The lower distribution does the reverse.
    """
    laws = tuple(family)
    if not laws or type(upper) is not bool:
        raise ValueError("Expected distributions and a choice of endpoint")
    positive(precision)
    low = min(q.low for q in laws)
    high = max(q.high for q in laws)
    cdf = [precision if upper else 0] * (high - low + 1)
    for q in laws:
        cumulative = 0
        denominator = q.scale
        for j in range(low, high + 1):
            if q.low <= j <= q.high:
                cumulative += q.weights[j - q.low]
            numerator = cumulative * precision
            if upper:
                cdf[j - low] = min(cdf[j - low], numerator // denominator)
            else:
                cdf[j - low] = max(cdf[j - low], -(-numerator // denominator))
    weights = [v - u for u, v in zip([0] + cdf[:-1], cdf, strict=True)]
    i = next(i for i, x in enumerate(weights) if x)
    j = max(i for i, x in enumerate(weights) if x)
    common = gcd(*weights)
    return Shift(low + i, tuple(x // common for x in weights[i : j + 1]))


def overall(families, precision=10**16):
    """Enclose the inclusive tail over independent choices in disjoint groups."""
    lo = hi = FIXED
    for family in families:
        choices = tuple(family)
        lo = envelope((lo.add(envelope(choices, False, precision)),), False, precision)
        hi = envelope((hi.add(envelope(choices, True, precision)),), True, precision)
    return lo.p, hi.p


def dominates(q, r):
    """True if q has at least as much upper-tail mass as r at every cut."""
    if q.low < r.low or q.high < r.high:
        return False
    a = b = 0
    u, v = q.scale, r.scale
    for j in range(r.low, q.high + 1):
        if j >= q.low:
            a += q.weights[j - q.low]
        if j <= r.high:
            b += r.weights[j - r.low]
        if a * v > b * u:
            return False
    return True


def frontier(options, upper):
    """Discard choices that cannot improve this endpoint, even after convolution."""
    result = []
    for q in options:
        if any(dominates(r, q) if upper else dominates(q, r) for r in result):
            continue
        result = [
            r for r in result if not (dominates(q, r) if upper else dominates(r, q))
        ]
        result.append(q)
    if not result:
        raise ValueError("No admissible completion in a stratum")
    return result


def exact_endpoint(families, upper):
    """Attained panel endpoint. Enumerate only combinations of crossing CDFs.

    Work is exponential in the number of incomparable choices. Use overall()
    when a conservative enclosure is sufficient for a larger study.
    """
    from itertools import product
    from functools import reduce

    fixed = FIXED
    uncertain = []
    for options in families:
        retained = frontier(options, upper)
        if len(retained) == 1:
            fixed = fixed.add(retained[0])
        else:
            uncertain.append(retained)
    if not uncertain:
        return fixed.p, 1
    # Given a particular residual shift, the other groups enter only by
    # their upper tail at its negative. This avoids repeated long convolutions.
    tail = [0] * (1 + len(fixed.weights))
    for j in range(len(fixed.weights) - 1, -1, -1):
        tail[j] = tail[j + 1] + fixed.weights[j]
    size = fixed.scale
    best = Fraction(0 if upper else 1)
    for combination in product(*uncertain):
        q = reduce(Shift.add, combination)
        value = sum(
            w * tail[max(0, min(len(tail) - 1, -j - fixed.low))]
            for j, w in enumerate(q.weights, q.low)
        )
        p = Fraction(value, size * q.scale)
        best = max(best, p) if upper else min(best, p)
    return best, prod(map(len, uncertain))
