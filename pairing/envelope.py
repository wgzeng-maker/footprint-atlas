"""Integer lower and upper limits on the most powerful conditional test.

For each group, (multiplicity, factor) gives unnormalized masses w and w*r
under the two hypotheses. A common denominator cancels. The threshold of each
bin is an exact rational multiple of the factor at the observed outcome.
"""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from heapq import heappop, heappush
from math import comb, floor, log, log1p, prod

# One integer unit is 10**-22. Outward rounding at every operation.
UNIT = 10**22
DIGITS = 24


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def up(a, b):
    return -(-a // b)


def multiply(a, b, upper):
    """Product of two probability polynomials. Bound every coefficient.

    Pack nonnegative coefficients in base 256**DIGITS. Check the worst
    possible carry before using integer multiplication for convolution.
    """
    bound = min(len(a), len(b)) * max(a) * max(b)
    require(bound < 1 << (8 * DIGITS), "Coefficient could carry to another bin")

    def encode(x):
        return int.from_bytes(
            b"".join(v.to_bytes(DIGITS, "little") for v in x), "little"
        )

    raw = (encode(a) * encode(b)).to_bytes((len(a) + len(b) - 1) * DIGITS, "little")
    shift = UNIT - 1 if upper else 0
    return [
        (int.from_bytes(raw[i : i + DIGITS], "little") + shift) // UNIT
        for i in range(0, len(raw), DIGITS)
    ]


@dataclass(frozen=True)
class Grid:
    first: int
    ordinary_null: list  # rounded up for an attainable size
    ordinary_alt: list  # rounded down for attainable power
    spread_null: list  # rounded down to allow extra size
    spread_alt: list  # rounded up to bound the power
    base: int

    @property
    def size(self):
        return len(self.ordinary_null)

    def check(self):
        for line, upper in zip(
            (self.ordinary_null, self.ordinary_alt, self.spread_null, self.spread_alt),
            (True, False, False, True),
            strict=True,
        ):
            require(len(line) == self.size and min(line) >= 0, "Invalid mass vector")
            delta = (sum(line) - UNIT) * (1 if upper else -1)
            require(0 <= delta < UNIT // 10**12, "Excessive rounding")
        return self

    def combine(self, other):
        require(self.base == other.base, "Incompatible grids")
        return Grid(
            self.first + other.first,
            multiply(self.ordinary_null, other.ordinary_null, True),
            multiply(self.ordinary_alt, other.ordinary_alt, False),
            multiply(self.spread_null, other.spread_null, False),
            multiply(self.spread_alt, other.spread_alt, True),
            self.base,
        ).check()


def grid(events, observed, base=100):
    """Enclose a single group and compute exact normalizers in one pass."""
    require(type(base) is int and base > 0 and observed > 0, "Invalid bin scale")
    b = Fraction(base + 1, base)
    unit = log1p(1 / base)

    @lru_cache(None)
    def boundary(j):
        ref = observed * (b**j)
        return up(ref.numerator, ref.denominator)

    null = defaultdict(int)
    alt = defaultdict(int)
    count = 0
    same = True
    for n, r in events:
        require(
            type(r) is int and type(n) is int and r > 0 and n > 0,
            "Positive integer weights required",
        )
        # Logs are used only to start a search. The two integer comparisons
        # determine the final answer, even on a bin boundary.
        j = floor((log(r) - log(observed)) / unit)
        while boundary(j) > r:
            j -= 1
        while boundary(j + 1) <= r:
            j += 1
        null[j] += n
        alt[j] += n * r
        count += 1
        same &= r == observed
    a = sum(null.values())
    c = sum(alt.values())
    require(a > 0 and 0 in null, "No observation in the stated bin")
    result = dict(allocations=count, assignments=a, log_lr=log(observed * a / c))
    if same:
        return Grid(0, [UNIT], [UNIT], [UNIT], [UNIT], base), result
    lower = min(null)
    upper = max(null) + 1
    spread0 = defaultdict(Fraction)
    spread1 = defaultdict(Fraction)
    for j, w in null.items():
        y = alt[j]
        value = observed * b**j
        # Shifting exactly this amount from j to j+1 preserves the expected
        # likelihood. The normalizers cancel in the two split equations.
        right0 = base * (y / value - w)
        right1 = (base + 1) * (y - w * value)
        require(0 <= right0 <= w and 0 <= right1 <= y, "Invalid likelihood split")
        spread0[j] += w - right0
        spread0[j + 1] += right0
        spread1[j] += y - right1
        spread1[j + 1] += right1

    def vector(d, z, ceiling):
        out = []
        for j in range(lower, upper + 1):
            v = d[j]
            num = UNIT * v.numerator
            den = z * v.denominator
            out.append(up(num, den) if ceiling else num // den)
        return out

    return Grid(
        lower,
        vector(null, a, True),
        vector(alt, c, False),
        vector(spread0, a, False),
        vector(spread1, c, True),
        base,
    ).check(), result


def joint(grids):
    """Merge short vectors first. Each factor has an independent allocation."""
    require(bool(grids), "Need at least one grid")
    heap = []
    for i, x in enumerate(grids):
        if x.size > 1:
            heappush(heap, (x.size, i, x))
    if not heap:
        return grids[0]
    i = len(grids)
    while len(heap) > 1:
        a = heappop(heap)[2]
        b = heappop(heap)[2]
        product_grid = a.combine(b)
        heappush(heap, (product_grid.size, i, product_grid))
        i += 1
    return heap[0][2]


def ranked(x, y, den):
    """Threshold by decreasing bin number, using a fraction of the final bin."""
    size = Fraction(UNIT, den)
    value = Fraction(0)
    for mass, alternative in zip(reversed(x), reversed(y), strict=True):
        if mass <= size:
            value += alternative
            size -= mass
        else:
            value += alternative * size / mass
            break
    return value / UNIT


def power(z, den=20):
    require(type(den) is int and den > 1, "Invalid size")
    # A threshold rule can always ignore all data and randomize at level 1/den.
    low = max(Fraction(1, den), ranked(z.ordinary_null, z.ordinary_alt, den))
    high = min(Fraction(1), ranked(z.spread_null, z.spread_alt, den))
    require(low <= high, "Inverted limits")
    return int(UNIT * low), up(UNIT * high.numerator, high.denominator)


def conditional_events(first, second, left, right, mode):
    """Independent allocation enumeration via matched partial histograms."""
    from itertools import combinations, product as cartesian

    def signature(pattern):
        bits = tuple(map(int, format(pattern, "04b")))
        cols = [1]
        if mode != "total":
            cols.extend(bits)
        if mode == "pair":
            cols.extend(u * v for u, v in combinations(bits, 2))
        if mode == "burden":
            cols.extend(int(sum(bits) == j) for j in range(1, 5))
        return cols

    require(
        mode in ("total", "site", "burden", "pair")
        and all(len(x) == 16 for x in (first, second, left, right)),
        "Expected four-position forecast",
    )
    pooled = [a + b for a, b in zip(first, second, strict=True)]
    cols = [signature(j) for j in range(16)]
    target = tuple(
        sum(n * q for n, q in zip(second, col, strict=True))
        for col in zip(*cols, strict=True)
    )
    # Balance the two lists so their Cartesian products are small.
    halves = [[], []]
    sizes = [1, 1]
    for j in sorted(range(16), key=pooled.__getitem__, reverse=True):
        if pooled[j]:
            side = int(sizes[1] < sizes[0])
            halves[side].append(j)
            sizes[side] *= pooled[j] + 1

    def partial(indices):
        options = []
        for j in indices:
            h = pooled[j]
            options.append(
                [
                    (
                        comb(h, n),
                        left[j] ** (h - n) * right[j] ** n,
                        [q * n for q in cols[j]],
                    )
                    for n in range(h + 1)
                ]
            )
        for items in cartesian(*options):
            v = (
                tuple(map(sum, zip(*(t[2] for t in items), strict=True)))
                if items
                else (0,) * len(target)
            )
            yield v, prod(t[0] for t in items), prod(t[1] for t in items)

    left_side = defaultdict(list)
    for z, n, f in partial(halves[0]):
        left_side[tuple(t - q for t, q in zip(target, z, strict=True))].append((n, f))
    for z, n, f in partial(halves[1]):
        for m, g in left_side.get(z, ()):
            yield n * m, f * g
