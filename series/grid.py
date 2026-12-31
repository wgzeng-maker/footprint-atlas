"""Sharp shared-rank comparisons. Construct and check finite LPs with rational arithmetic.

Only series.solve needs a numerical optimizer. Every number used for a decision
is recomputed here from the counts and the stored primal and dual vectors.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from math import lcm

from patches.tables import require

ZERO = F(0)
ONE = F(1)


def free(a, b):
    """Every possible joint frequency at known individual frequencies."""
    require(0 <= a <= 1 and 0 <= b <= 1, "Bad site frequencies")
    return max(ZERO, a + b - 1), min(a, b)


@dataclass(frozen=True)
class Point:
    left: F
    right: F
    low: F
    high: F

    def __post_init__(self):
        for name in ("left", "right", "low", "high"):
            v = getattr(self, name)
            require(type(v) in (int, F), "Use integer counts or fractions")
            object.__setattr__(self, name, F(v))
        a, b = free(*self.rates)
        require(a <= self.low <= self.high <= b, "Inconsistent overlap bounds")

    @property
    def rates(self):
        return self.left, self.right


def gain(x, y):
    """Maximum newly included mass when a rank rectangle x becomes y."""
    return max(ZERO, y[0] - x[0]) + max(ZERO, y[1] - x[1])


def pair_error(points):
    """Minimal common relaxation using only two-point constraints."""
    require(bool(points), "Need at least one point")
    return (
        max(
            ZERO,
            max(
                q.low - p.high - gain(p.rates, q.rates) for p in points for q in points
            ),
        )
        / 2
    )


def chain(rates):
    """Can we put both sets of frequencies in monotone order at once?"""
    for sign in (1, -1):
        ordered = sorted((x, sign * y) for x, y in rates)
        if all(p[1] <= q[1] for p, q in zip(ordered, ordered[1:])):
            return True
    return False


def envelope(points, target, error):
    """Bounds when every two versions, taken in isolation, must agree."""
    lo, hi = free(*target)
    for p in points:
        lo = max(lo, p.low - error - gain(target, p.rates))
        hi = min(hi, p.high + error + gain(p.rates, target))
    require(lo <= hi, "Incompatible pair constraints")
    return lo, hi


@dataclass(frozen=True)
class Program:
    # Sparse integer coefficient rows; empty coordinates are zero.
    cost: tuple
    rows: tuple
    rhs: tuple
    equalities: int

    def check(self, primal, dual):
        """Exact feasibility and strong duality, with no tolerance band."""
        require(
            len(primal) == len(self.cost) and len(dual) == len(self.rows),
            "Certificate dimensions",
        )
        require(all(v >= 0 for v in primal), "Negative mass")
        # Scale each vector to integers once for a fast exact replay.
        n = lcm(*(x.denominator for x in primal))
        m = lcm(*(x.denominator for x in dual))
        masses = [x.numerator * (n // x.denominator) for x in primal]
        weights = [x.numerator * (m // x.denominator) for x in dual]
        costs = [m * c for c in self.cost]
        for i, (row, b, w) in enumerate(zip(self.rows, self.rhs, weights, strict=True)):
            activity = sum(masses[j] * v for j, v in row)
            slack = b.numerator * n - activity * b.denominator
            require(
                slack >= 0 and (i >= self.equalities or slack == 0),
                "Infeasible mass allocation",
            )
            require(i < self.equalities or w <= 0, "Bad dual sign")
            require(not w * slack, "Dual bound loose on row")
            if w:
                for j, v in row:
                    costs[j] -= w * v
        require(all(c >= 0 for c in costs), "Infeasible dual bound")
        require(
            not any(c * x for c, x in zip(costs, masses)), "Dual bound loose on cell"
        )
        return F(sum(c * x for c, x in zip(self.cost, masses)), n)


def program(points, target=None, error=None, upper=False):
    """Minimize fit error, or extremize one new overlap at a given error."""
    fit = target is None
    require(
        points and fit == (error is None) and not (fit and upper),
        "Bad optimization mode",
    )
    pairs = [p.rates for p in points]
    if not fit:
        require(
            all(type(v) in (F, int) for v in (*target, error)) and error >= 0,
            "Use rational inputs",
        )
        free(*target)
        pairs.append(target)
    axes = [sorted({ZERO, ONE, *(p[k] for p in pairs)}) for k in (0, 1)]
    cells = [(x, y) for x in axes[0][1:] for y in axes[1][1:]]
    size = len(cells)
    rhs = []
    rows = []

    def add(columns, b, sign=1, with_error=False):
        row = tuple((i, sign) for i in columns)
        if with_error:
            row += ((size, -1),)
        rows.append(row)
        rhs.append(b)

    for k, axis in enumerate(axes):
        # Last column follows from total row mass and the other columns.
        for a, b in zip(axis, axis[1:] if k == 0 else axis[1:-1]):
            add((i for i, c in enumerate(cells) if c[k] == b), b - a)
    e = len(rows)

    def rectangle(t):
        return [i for i, (x, y) in enumerate(cells) if x <= t[0] and y <= t[1]]

    pad = ZERO if fit else error
    for p in points:
        cols = rectangle(p.rates)
        add(cols, p.high + pad, 1, fit)
        add(cols, -p.low + pad, -1, fit)
    cost = [0] * size
    if fit:
        cost.append(1)
    else:
        for i in rectangle(target):
            cost[i] = -1 if upper else 1
    return Program(tuple(cost), tuple(rows), tuple(rhs), e)
