"""Lower bounds and feasible completions for a binary matched difference.

Each row represents binary values with 0/1/? calls and a binary response.
The uncertain pattern and response must be free to vary separately. Only the
recorded bits are constrained. Probe independence within a read is unnecessary.
"""

from dataclasses import dataclass
import numpy as np

BASIS = 10000
PARTS = 4
LIMIT = 1500000


def choices(key, ordered=False):
    """Labels compatible with a mask, with ordered (thermometer) codes optional."""
    if ordered:
        low = key.count("1")
        high = len(key) - key.count("0")
        if key != "1" * low + "?" * (high - low) + "0" * (len(key) - high):
            raise ValueError("Invalid count interval")
        return tuple(range(low, high + 1))
    if key.count("?") > 19:
        raise ValueError("Too many completions. Use the conservative match command.")
    values = [int(key.replace("?", "0"), 2)]
    for i, c in enumerate(reversed(key)):
        if c == "?":
            values.extend([v + (1 << i) for v in values])
    return tuple(values)


@dataclass
class Sample:
    fixed: np.ndarray
    possible: np.ndarray
    ways: np.ndarray
    begin: np.ndarray
    stop: np.ndarray
    response: np.ndarray
    category: np.ndarray
    amount: np.ndarray
    n: int
    patterns: tuple
    ordered: bool

    def minimize(self, cost):
        """Minimize a linear objective independently over every uncertain category."""
        if not len(self.amount):
            return 0
        v = cost[self.category, self.ways]
        return int(np.minimum.reduceat(v, self.begin) @ self.amount)

    def indices(self, cost):
        if not len(self.amount):
            return self.begin
        vals = cost[self.category, self.ways]
        low = np.minimum.reduceat(vals, self.begin)
        ranks = np.arange(len(vals))
        best = vals == np.repeat(low, self.stop - self.begin)
        return np.minimum.reduceat(np.where(best, ranks, len(vals)), self.begin)

    def fill(self, index):
        """Assign a single permitted label to every copy of an observed category."""
        if len(index) != len(self.amount) or np.any(
            (index < self.begin) | (index >= self.stop)
        ):
            raise ValueError("Disallowed category assignment")
        out = self.fixed.copy()
        np.add.at(out, (self.response, self.ways[index]), self.amount)
        if out.sum() != self.n or (out < 0).any():
            raise ValueError("Assignment changed total")
        return out

    def witness(self, index):
        """One legal completion per uncertain category in this solution."""
        for i, x in enumerate(self.patterns):
            j = int(index[i] - self.begin[i])
            y = int(self.response[i])
            value = choices(x, self.ordered)[j]
            yield (
                (x, y),
                (
                    "1" * value + "0" * (len(x) - value)
                    if self.ordered
                    else format(value, f"0{len(x)}b")
                ),
            )


def build(records, codes, ordered):
    fixed = np.zeros((2, len(codes)), np.int64)
    possible = np.zeros_like(fixed)
    options = []
    response = []
    weight = []
    patterns = []
    offsets = [0]
    for (key, y), n in sorted(records.items()):
        targets = choices(key, ordered)
        if len(targets) == 1:
            fixed[y, codes[targets[0]]] += n
        else:
            cols = [codes[x] for x in targets]
            possible[y, cols] += n
            options.extend(cols)
            response.append(y)
            weight.append(n)
            patterns.append(key)
            offsets.append(len(options))
    r = np.array(response, dtype=np.int64)
    offset = np.array(offsets, dtype=np.int64)
    return Sample(
        fixed,
        possible,
        np.asarray(options, dtype=np.int64),
        offset[:-1],
        offset[1:],
        r,
        np.repeat(r, np.diff(offset)),
        np.array(weight, dtype=np.int64),
        sum(records.values()),
        tuple(patterns),
        ordered,
    )


def prepare(rows, *, ordered=False):
    """Use upper outcomes for early reads and lower outcomes for late reads."""
    left, right = {}, {}
    width = None
    size = 0
    universe = set()
    seen = set()
    for x, y, n, m in rows:
        if width is None:
            width = len(x)
        if (
            not width
            or len(x) != width
            or set(x) - set("01?")
            or y not in ("0", "1", "?")
            or (x, y) in seen
            or any(type(t) is not int or t < 0 for t in (n, m))
        ):
            raise ValueError("Invalid partial table")
        seen.add((x, y))
        if not n + m:
            continue
        if len(x) > 4096 or (not ordered and x.count("?") > 19):
            raise ValueError(
                "Too many completions. Use the conservative match command."
            )
        size += (
            (x.count("?") + 1 if ordered else 1 << x.count("?"))
            * int((n > 0) + (m > 0))
            * ((len(x) + 63) // 64)
        )
        if size > LIMIT:
            raise ValueError(
                "Too many completions. Use the conservative match command."
            )
        universe.update(choices(x, ordered))
        for target, key, t in [
            (left, (x, int(y != "0")), n),
            (right, (x, int(y == "1")), m),
        ]:
            if t:
                target[key] = target.get(key, 0) + t
    n, m = sum(left.values()), sum(right.values())
    if not n or not m:
        raise ValueError("Both samples need observations")
    if n * m * max(n, m, 2 * PARTS * BASIS) > 2**61:
        raise ValueError("Sample size exceeds the integer certificate range")
    codes = {x: i for i, x in enumerate(sorted(universe))}
    full = width if ordered else (1 << width) - 1
    return build(left, codes, ordered), build(right, codes, ordered), codes.get(full)


def costs(c, other, skip):
    result = c @ other
    if skip is not None:
        result[:, skip] = 0
    return result


def lower_cost(a, b, coef, skip=None):
    """Integer lower bound times PARTS. Minimize each star before summing."""
    # A known-known pair enters the first term. Unknown-known pairs are
    # included exactly for each center's tentative choice. A pair between two
    # uncertain groups can only contribute its coefficient or zero.
    base_a = costs(coef, b.fixed, skip)
    base_b = costs(coef.T, a.fixed, skip)
    known = int(np.sum(a.fixed * base_a))
    neg = np.minimum(coef, 0)
    open_a = costs(neg, b.possible, skip)
    open_b = costs(neg.T, a.possible, skip)
    left = [a.minimize(PARTS * base_a + h * open_a) for h in range(PARTS + 1)]
    right = [b.minimize(PARTS * base_b + h * open_b) for h in range(PARTS + 1)]
    return PARTS * known + max(
        u + v for u, v in zip(left, reversed(right), strict=True)
    )


def effect_matrix(numerator, denominator):
    return np.array(
        [[-numerator, denominator - numerator], [-denominator - numerator, -numerator]],
        dtype=np.int64,
    )


def ratio_parts(a, b, skip=None):
    plus = a[0] * b[1]
    minus = a[1] * b[0]
    all_pairs = a.sum(0) * b.sum(0)
    if skip is not None:
        plus[skip] = minus[skip] = all_pairs[skip] = 0
    return int(plus.sum() - minus.sum()), int(all_pairs.sum())


def feasible(a, b, skip=None, *, record=None):
    """Produce upper bounds on the minimum by feasible assignments. No optimality assumption."""
    best = None

    def improve(swapped, first):
        nonlocal best
        left, right = (b, a) if swapped else (a, b)
        il = left.begin if first else left.stop - 1
        ir = right.begin if first else right.stop - 1
        L = left.fill(il)
        R = right.fill(ir)

        def score():
            return ratio_parts(R, L, skip) if swapped else ratio_parts(L, R, skip)

        num, den = score()
        for _ in range(64):
            oldn, oldd = num, den
            c = effect_matrix(num, den)
            il = left.indices(costs(c.T if swapped else c, R, skip))
            L = left.fill(il)
            num, den = score()
            c = effect_matrix(num, den)
            ir = right.indices(costs(c if swapped else c.T, L, skip))
            R = right.fill(ir)
            num, den = score()
            if den <= 0 or num * oldd > oldn * den:
                raise ValueError("Nonmonotone completion")
            if num * oldd == oldn * den:
                break
        if best is None or num * best[1] < best[0] * den:
            best = num, den
            if record is not None:
                ia, ib = (ir, il) if swapped else (il, ir)
                record["early"] = dict(a.witness(ia))
                record["late"] = dict(b.witness(ib))

    for swapped in (False, True):
        for first in (False, True):
            improve(swapped, first)
    return best


def bound(a, b, skip=None):
    """Bracket the smallest late-minus-early change with exact integer arithmetic."""
    _, required = ratio_parts(a.fixed, b.fixed, skip)
    if required == 0:
        raise ValueError("At least one match must be guaranteed")

    def floor(c):
        return lower_cost(a, b, np.array(c, dtype=np.int64), skip) // PARTS

    wins = floor([[0, 1], [0, 0]])
    losses = -floor([[0, 0], [-1, 0]])
    lo, hi = -BASIS, BASIS + 1
    while hi > lo + 1:
        k = (lo + hi) // 2
        if lower_cost(a, b, effect_matrix(k, BASIS), skip) >= 0:
            lo = k
        else:
            hi = k
    num, den = feasible(a, b, skip)
    if num * BASIS < lo * den or wins < 0 or losses < 0:
        raise ValueError("Invalid guarantee")
    return dict(
        fixed_pairs=required,
        guaranteed_wins=wins,
        loss_ceiling=losses,
        lower=lo / BASIS,
        attained=num / den,
        attained_net=num,
        attained_matches=den,
        decision="positive"
        if lo > 0 or wins > losses
        else "negative_possible"
        if num < 0
        else "zero_possible"
        if num == 0
        else "unresolved",
    )


def limits(rows, summary):
    """Bracket both extremes. A construction on each side proves ambiguity."""

    def direction(source):
        a, b, _ = prepare(source)
        r = bound(a, b)
        net = lower_cost(a, b, effect_matrix(0, 1))
        safe = max(r["lower"], net / (PARTS * a.n * b.n) if net > 0 else -1)
        return safe, r["attained"]

    lo, left = direction(rows)
    neg, right = direction((x, y, m, n) for x, y, n, m in rows)
    hi = -neg
    right = -right
    lo, hi = max(lo, summary["lower"]), min(hi, summary["upper"])
    if not lo <= left + 1e-14 or not left <= right + 1e-14 or not right <= hi + 1e-14:
        raise ValueError("Inconsistent completion range")
    if lo > 0:
        conclusion = "positive"
    elif hi < 0:
        conclusion = "negative"
    elif left < 0 < right:
        conclusion = "both_signs"
    elif lo == hi == 0:
        conclusion = "zero"
    elif left == 0 or right == 0:
        conclusion = "zero_possible"
    else:
        conclusion = "unresolved"
    return dict(
        lower=lo, feasible_low=left, feasible_high=right, upper=hi, decision=conclusion
    )
