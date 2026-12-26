"""Finite bounds for reading a group of sites on the same molecule.

Each block requires at least k successes. A success can be protection in a
center block or accessibility in a flank. Blocks must use disjoint columns.
The separate-position analysis intentionally discards row identities, even
for missing calls. It is distinct from completing the recorded rows.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import comb, fsum, prod

from .dominance import integer


def positive(v):
    if not integer(v):
        raise ValueError("Expected a positive integer")
    return v


def upper(counts, n, k):
    """Most possible rows with >= k successes at fixed finite column totals."""
    c = sorted(map(integer, counts), reverse=True)
    if positive(k) > len(c) or c[0] > positive(n):
        raise ValueError("Invalid threshold or site total")
    best, tail = n, sum(c)
    for j in range(k):
        best = min(best, tail // (k - j))
        tail -= c[j]
    return best


def limits(counts, n, k):
    """Sharp inclusive integer endpoints. Every intermediate count is possible."""
    c = tuple(counts)
    high = upper(c, n, k)
    return n - upper((n - x for x in c), n, len(c) + 1 - k), high


def witness(counts, n, k, t):
    """Construct *one possible* binary matrix, never recovered molecule identities."""
    c = tuple(counts)
    lo, hi = limits(c, n, k)
    if not lo <= integer(t) <= hi:
        raise ValueError(f"At fixed totals the count must be between {lo} and {hi}")
    rows = [bytearray(len(c)) for _ in range(n)]
    for offset, size, totals in (
        (0, t, (min(x, t) for x in c)),
        (t, n - t, (max(0, x - t) for x in c)),
    ):
        start = 0
        for j, amount in enumerate(totals):
            for i in range(start, start + amount):
                rows[offset + i % size][j] = 1
            start += amount
    return tuple(bytes(row) for row in rows)


def independent(counts, n, k):
    """Expected positive fraction after shuffling each column independently."""
    c = tuple(counts)
    upper(c, n, k)  # validate, including the all-zero case
    # Keep the shorter side and avoid subtracting a tail close to one.
    forward = k <= len(c) // 2
    width = k if forward else len(c) - k + 1
    prob = [1.0] + [0.0] * (width - 1)
    hit = []
    for j, x in enumerate(c):
        if forward:
            hit.append(prob[-1] * (x / n))
            x = n - x
        p = x / n
        q = (n - x) / n
        for i in range(min(j + 1, width - 1), 0, -1):
            prob[i] = prob[i] * p + prob[i - 1] * q
        prob[0] *= p
    return min(1.0, fsum(hit if forward else prob))


def compact_witness(counts, n, k, t):
    """Same cyclic witness as witness(), grouped without expanding n rows."""
    from collections import Counter, defaultdict

    c = tuple(counts)
    lo, hi = limits(c, n, k)
    if not lo <= integer(t) <= hi:
        raise ValueError("Requested count is outside the feasible range")
    hist = Counter()
    for size, group in (
        (t, (min(x, t) for x in c)),
        (n - t, (max(0, x - t) for x in c)),
    ):
        if not size:
            continue
        edges = defaultdict(list)
        template = ["0"] * len(c)
        start = 0
        for j, amount in enumerate(group):
            if amount == size:
                template[j] = "1"
            elif amount:
                end = (start + amount) % size
                if end < start:
                    template[j] = "1"
                edges[start].append(j)
                edges[end].append(j)
            start = (start + amount) % size
        last = 0
        for point in sorted(edges):
            if point > last:
                hist["".join(template)] += point - last
            for j in edges[point]:
                template[j] = "1" if template[j] == "0" else "0"
            last = point
        hist["".join(template)] += size - last
    return dict(sorted(hist.items()))


@dataclass(frozen=True)
class Tally:
    """Definite and possible successes out of a fixed positive total."""

    n: int
    lo: int
    hi: int

    def __post_init__(self):
        if not integer(self.lo) <= integer(self.hi) <= positive(self.n):
            raise ValueError("Invalid event counts")

    @property
    def rates(self):
        return Fraction(self.lo, self.n), Fraction(self.hi, self.n)

    def opposite(self):
        return Tally(self.n, self.n - self.hi, self.n - self.lo)


@dataclass(frozen=True)
class Block:
    """One success threshold and a tally for each column, without row linkage."""

    k: int
    sites: tuple[Tally, ...]

    def __post_init__(self):
        if (
            not isinstance(self.sites, tuple)
            or positive(self.k) > len(self.sites)
            or any(not isinstance(s, Tally) for s in self.sites)
            or len({s.n for s in self.sites}) != 1
        ):
            raise ValueError("Expected a threshold and equal-sized columns")

    @property
    def n(self):
        return self.sites[0].n

    def totals(self, high):
        return tuple(s.hi if high else s.lo for s in self.sites)

    def bounds(self):
        lo = self.totals(False)
        return Tally(
            self.n,
            self.n - upper((self.n - x for x in lo), self.n, len(lo) + 1 - self.k),
            upper(self.totals(True), self.n, self.k),
        )


def intersection(blocks):
    """Sharp bounds on simultaneous threshold successes for disjoint groups."""
    events = [b.bounds() for b in blocks]
    if len({e.n for e in events}) != 1:
        raise ValueError("Expected one or more blocks on the same sample")
    n = events[0].n
    return Tally(
        n, max(0, n - sum(n - e.lo for e in events)), min(e.hi for e in events)
    )


def shuffled(blocks):
    """Expected joint fraction under independent permutations and extreme fills."""
    groups = tuple(blocks)
    intersection(groups)
    return tuple(
        prod(independent(b.totals(end), b.n, b.k) for b in groups)
        for end in (False, True)
    )


def arrangement(blocks, high):
    """Build an endpoint, with columns reporting success in their own block."""
    groups = tuple(blocks)
    n = intersection(groups).n
    rows = [bytearray() for _ in range(n)]
    start = 0
    for b in groups:
        event = b.bounds()
        t = event.hi if high else event.lo
        matrix = witness(b.totals(high), n, b.k, t)
        # For the lower endpoint cover as many different rows as possible
        # with failures by concatenating their failing intervals on a circle.
        for i, part in enumerate(matrix):
            j = i if high else (start + i - t) % n
            rows[j].extend(part)
        start += n - t
    return tuple(bytes(row) for row in rows)


def effect(samples, sign):
    """Strata each contain (reference, alternative). Equal stratum weights."""
    groups = tuple(samples)
    if not groups or type(sign) is not int or sign not in (-1, 0, 1):
        raise ValueError("Need data and a signed direction")
    a = b = Fraction()
    for before, after in groups:
        low, high = (before, after) if sign > 0 else (after, before)
        a += high.rates[0] - low.rates[1]
        b += high.rates[1] - low.rates[0]
    return tuple(x * abs(sign) / len(groups) for x in (a, b))


def exact_tail(groups):
    """One-sided stratified permutation tail for the total in the favored arm.

    Each tuple holds the comparison positives, comparison size, favored
    positives and favored size. Condition on all stratum-specific margins.
    """
    groups = tuple(groups)
    if not groups:
        raise ValueError("At least one stratum is required")
    poly = [1]
    denom = 1
    observed = 0
    for a, n, b, m in groups:
        if integer(a) > positive(n) or integer(b) > positive(m):
            raise ValueError("Invalid binary table")
        s = a + b
        left, right = max(0, s - n), min(s, m)
        observed += b - left
        if left == right:
            continue
        h = [comb(m, j) * comb(n, s - j) for j in range(left, right + 1)]
        denom *= comb(n + m, s)
        new = [0] * (len(poly) + len(h) - 1)
        for i, x in enumerate(poly):
            for j, y in enumerate(h):
                new[i + j] += x * y
        poly = new
    return Fraction(sum(poly[observed:]), denom)


def tails(samples, sign):
    """Sharp best and worst p under arbitrary completions of unresolved labels."""
    groups = tuple(samples)
    effect(groups, sign)
    if not sign:
        return Fraction(1), Fraction(1)
    oriented = [row if sign > 0 else row[::-1] for row in groups]
    return (
        exact_tail((a.lo, a.n, b.hi, b.n) for a, b in oriented),
        exact_tail((a.hi, a.n, b.lo, b.n) for a, b in oriented),
    )
