"""Exact monotone annotation bounds on finite sets of binary patterns.

A word is a nonnegative integer with one bit per recorded position. A label
is increasing if changing a zero to a one cannot turn the label off. The
implementation only uses observed words, even for very wide windows.
"""

from collections import Counter, deque
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import comb
from typing import Mapping


def integer(n):
    if type(n) is not int or n < 0:
        raise ValueError("Expected a nonnegative integer")
    return n


def sparse(counts: Mapping[int, int]):
    result = {integer(k): integer(v) for k, v in counts.items()}
    if not any(result.values()):
        raise ValueError("Need observations on both sides")
    return {k: n for k, n in result.items() if n}


def minimal(words):
    """Canonical inclusion-minimal generators for the union of principal upsets."""
    distinct = {integer(w) for w in words}
    out = []
    for x in sorted(distinct, key=lambda k: (k.bit_count(), -k)):
        if not any((y & x) == y for y in out):
            out.append(x)
    return tuple(out)


@dataclass(frozen=True)
class Label:
    """Accept a word containing any one clause, or use a total-count threshold."""

    clauses: tuple[int, ...] = ()
    threshold: int | None = None

    def __post_init__(self):
        if self.threshold is not None:
            if self.clauses or not integer(self.threshold):
                raise ValueError("Use either clauses or one positive threshold")
        else:
            object.__setattr__(self, "clauses", minimal(self.clauses))

    def __call__(self, word):
        if self.threshold is not None:
            return word.bit_count() >= self.threshold
        return any((x & word) == x for x in self.clauses)

    def count(self, hist):
        return sum(v for k, v in hist.items() if self(k))

    def describe(self, positions):
        """Render a disjunction. Positions are provided in high-to-low bit order."""
        if self.threshold is not None:
            return "at least " + str(self.threshold)
        if not self.clauses:
            return "never"
        if self.clauses == (0,):
            return "always"
        if any(k.bit_length() > len(positions) for k in self.clauses):
            raise ValueError("Pattern extends past the supplied positions")

        def clause(x):
            return " & ".join(
                str(k)
                for i, k in enumerate(positions)
                if x & (1 << (len(positions) - 1 - i))
            )

        return " or ".join(
            "(" + clause(x) + ")"
            if x.bit_count() > 1 and len(self.clauses) > 1
            else clause(x)
            for x in self.clauses
        )


def cut(weights):
    """Maximize a signed sum over upsets and return the *smallest* maximizer.

    Link positive nodes to their negative supersets. Negative nodes with no
    selected predecessor can always be omitted. Residual reachability yields
    the smallest source side of all minimum cuts. All capacities are integers.
    """
    pos = sorted(k for k, v in weights.items() if v > 0)
    neg = sorted(k for k, v in weights.items() if v < 0)
    source, sink = 0, 1
    n = len(pos) + len(neg) + 2
    graph = [[] for i in range(n)]

    def edge(i, j, cap):
        graph[i].append([j, cap, len(graph[j])])
        graph[j].append([i, 0, len(graph[i]) - 1])

    total = sum(weights[x] for x in pos)
    large = total + 1
    for i, x in enumerate(pos, 2):
        edge(source, i, weights[x])
        for j, y in enumerate(neg, 2 + len(pos)):
            if x & y == x:
                edge(i, j, large)
    for j, y in enumerate(neg, 2 + len(pos)):
        edge(j, sink, -weights[y])
    flow = 0
    # Dinic blocking flows, using a stack rather than recursion.
    while True:
        depth = [-1] * n
        depth[source] = 0
        todo = deque([source])
        while todo:
            i = todo.popleft()
            for j, cap, _ in graph[i]:
                if cap and depth[j] < 0:
                    depth[j] = depth[i] + 1
                    todo.append(j)
        if depth[sink] < 0:
            break
        next_edge = [0] * n
        path = [source]
        while path:
            i = path[-1]
            if i == sink:
                route = path[:-1]
                available = min(graph[u][next_edge[u]][1] for u in route)
                for u in route:
                    arc = graph[u][next_edge[u]]
                    arc[1] -= available
                    graph[arc[0]][arc[2]][1] += available
                flow += available
                path = [source]
                continue
            while next_edge[i] < len(graph[i]):
                j, cap, _ = graph[i][next_edge[i]]
                if cap and depth[j] == depth[i] + 1:
                    path.append(j)
                    break
                next_edge[i] += 1
            else:
                depth[i] = -1
                path.pop()

    label = Label(tuple(x for i, x in enumerate(pos, 2) if depth[i] >= 0))
    if label.count(weights) != total - flow:
        raise ArithmeticError("Minimum cut and label disagree")
    return label, total - flow


@dataclass(frozen=True)
class Contrast:
    """Second minus first, or its negative, on an integer probability scale."""

    weights: dict[int, int]
    denominator: int

    def effect(self, label):
        return Fraction(label.count(self.weights), self.denominator)

    def reverse(self):
        return Contrast({k: -v for k, v in self.weights.items()}, self.denominator)

    def best(self):
        rule, amount = cut(self.weights)
        return rule, Fraction(amount, self.denominator)

    def extremes(self, check):
        """Smallest and largest check score across *all* training-optimal rules."""
        # Any one-unit pilot advantage outweighs the entire check range.
        big = 2 * check.denominator + 1
        primary = None
        out = []
        for direction in (-1, 1):
            joint = {
                k: big * self.weights.get(k, 0) + direction * check.weights.get(k, 0)
                for k in self.weights.keys() | check.weights.keys()
            }
            rule, _ = cut(joint)
            level = self.effect(rule)
            if primary is not None and level != primary:
                raise ArithmeticError("Training optimum changed under tie resolution")
            primary = level
            out.append(check.effect(rule))
        if out[0] > out[1]:
            raise ArithmeticError("Invalid tied-rule range")
        return tuple(out)


def contrast(before, after):
    x, y = sparse(before), sparse(after)
    a, b = sum(x.values()), sum(y.values())
    return Contrast(
        {k: a * y.get(k, 0) - b * x.get(k, 0) for k in x.keys() | y.keys()}, a * b
    )


def counts(rows, width=None):
    """Return the lowest, highest and complete-pattern histograms for partial calls.

    Missing entries use '?'. Each observed pattern may represent several rows.
    The extremes are simultaneous for every increasing label.
    """
    low, high, known = Counter(), Counter(), Counter()
    for s, n in rows.items():
        integer(n)
        if not isinstance(s, str) or not s or set(s) - set("01?"):
            raise ValueError("Use binary patterns with '?' for missing positions")
        if width is None:
            width = len(s)
        if len(s) != width:
            raise ValueError("All patterns need the same width")
        a, b = int(s.replace("?", "0"), 2), int(s.replace("?", "1"), 2)
        low[a] += n
        high[b] += n
        if a == b:
            known[a] += n
    if not any(low.values()):
        raise ValueError("Need at least one molecule")
    return low, high, known


def bounds(first, second, direction=1):
    """Worst and best contrast for any fixed increasing label with missing calls."""
    if direction not in (-1, 1):
        raise ValueError("Specify which version is favored")
    if direction < 0:
        first, second = second, first
    lo, hi, _ = first
    other_lo, other_hi, _ = second
    return contrast(hi, other_lo), contrast(lo, other_hi)


def simple(width, order=3):
    """Each threshold and every nonconstant increasing event on up to three bits."""
    if not integer(width) or order not in (1, 2, 3):
        raise ValueError("Choose a positive width and an order from one to three")
    for t in range(1, width + 1):
        yield "count", Label(threshold=t)
    bits = tuple(1 << i for i in reversed(range(width)))
    for i in bits:
        yield "site", Label((i,))
    if order >= 2:
        for i, j in combinations(bits, 2):
            yield "pair", Label((i | j,))
            yield "pair", Label((i, j))
    if order >= 3:
        for i, j, k in combinations(bits, 3):
            yield "triple", Label((i | j | k,))
            yield "triple", Label((i, j, k))
            yield "triple", Label((i | j, i | k, j | k))
            for a, b, c in ((i, j, k), (j, k, i), (k, i, j)):
                yield "triple", Label((a, b | c))
                yield "triple", Label((a | b, a | c))


def upper_tail(a, n, b, m):
    """Inclusive Fisher tail for a larger second proportion, exact rational."""
    if integer(a) > integer(n) or integer(b) > integer(m) or not m or not n:
        raise ValueError("Need two valid samples and their positive counts")
    total = a + b
    t = comb(n, a) * comb(m, b)
    z = t
    for i in range(b, min(total, m)):
        t = t * (m - i) * (total - i) // ((i + 1) * (n - total + i + 1))
        z += t
    return Fraction(z, comb(n + m, total))
