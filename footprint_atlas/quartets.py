"""Certify alternative molecular patterns that preserve every pair in a window.

A marked cell is encoded as a 1 in the low p bits. An unknown cell has a 1
in the high p bits instead. Inputs and their anonymous row counts never
leave this process. See quartets/METHODS.md for the four-row classification.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations, permutations


def encode(calls):
    """Pack one row of calls (-1 unknown, 0 accessible, 1 protected)."""
    val = 0
    n = len(calls)
    for j, k in enumerate(calls):
        if k == 1:
            val |= 1 << j
        elif k == -1:
            val |= 1 << (j + n)
        elif k != 0:
            raise ValueError("A call must be 0, 1 or unknown")
    return val


def unpack(t, p):
    return tuple(-1 if (t >> (p + j)) & 1 else (t >> j) & 1 for j in range(p))


def positions(code):
    while code:
        low = code & -code
        yield low.bit_length() - 1
        code ^= low


@dataclass(frozen=True)
class Move:
    rows: tuple
    parts: tuple
    free: tuple
    balanced: tuple

    @property
    def change(self):
        return (self.balanced or self.free)[0]

    def alternative(self):
        return tuple(q ^ self.change for q in self.rows)


def classify(a, b, c, d, p):
    """Three orthogonal partitions of four rows, with missingness fixed."""
    if a ^ b ^ c ^ d:
        return None
    low = (1 << p) - 1
    # Different sites between the first two rows, then the first and third.
    diff = a ^ b
    left = (diff | (diff >> p)) & low
    diff = a ^ c
    right = (diff | (diff >> p)) & low
    split = (right & ~left, left & ~right, left & right)
    if not all(split):
        return None
    unknown = (a | b | c | d) >> p
    parts = tuple(x & ~unknown for x in split)
    if not all(parts):
        return None
    free = tuple(x for x in split if not x & unknown)
    if not free:
        return None
    balanced = tuple(x for x in free if (x & a).bit_count() * 2 == x.bit_count())
    return Move((a, b, c, d), parts, free, balanced)


def moves(rows, p):
    """Enumerate each valid set of four row types exactly once by pair collisions."""
    if p < 1:
        raise ValueError("Need at least one position")
    low = (1 << p) - 1
    types = sorted(set(rows))
    if any(
        not isinstance(t, int) or t < 0 or t >> (2 * p) or t & (t >> p) & low
        for t in types
    ):
        raise ValueError("Invalid packed call")
    if p < 3 or len(types) < 4:
        return
    pairs = {}
    for c, d in combinations(types, 2):
        key = c ^ d
        previous = pairs.get(key)
        if previous is None:
            pairs[key] = [(c, d)]
            continue
        for a, b in previous:
            if b < c:
                result = classify(a, b, c, d, p)
                if result:
                    yield result
        previous.append((c, d))


def choose(parts, coords, separation=0, anchor=None):
    """Lexicographically first three sites in distinct partitions, or an anchored third."""
    if separation < 0:
        raise ValueError("Use a nonnegative separation")
    if anchor is not None:
        i, j = anchor
        if abs(coords[i] - coords[j]) < separation:
            return None
        first = next((z for z in parts if z >> i & 1), 0)
        second = next((z for z in parts if z >> j & 1), 0)
        if not first or not second or first == second:
            return None
        rest = next(z for z in parts if z not in (first, second))
        for h in positions(rest):
            if (
                min(abs(coords[i] - coords[h]), abs(coords[j] - coords[h]))
                >= separation
            ):
                return (i, j, h)
        return None
    wanted = []
    for perm in permutations(parts):
        # Taking the earliest possible site can only expand the remaining options.
        triple = []
        bound = coords[0]
        for t in perm:
            h = next((h for h in positions(t) if coords[h] >= bound), None)
            if h is None:
                break
            triple.append(h)
            bound = coords[h] + separation
        if len(triple) == 3:
            wanted.append(tuple(triple))
    return min(wanted, default=None)


def verify(move, p):
    after = move.alternative()
    before = move.rows
    if set(before) & set(after):
        raise ValueError("Move would only relabel rows")
    if any(a >> p != b >> p for a, b in zip(before, after, strict=True)):
        raise ValueError("A missing call moved")
    mask = (1 << p) - 1
    preserved = all(
        (a & mask).bit_count() == (b & mask).bit_count()
        for a, b in zip(before, after, strict=True)
    )
    if preserved != bool(move.balanced):
        raise ValueError("Protected totals changed")
    x, y = [list(zip(*(unpack(z, p) for z in v), strict=True)) for v in (before, after)]
    for i, j in combinations(range(p), 2):
        # Pairs that did not change cannot differ.
        if x[i] == y[i] and x[j] == y[j]:
            continue
        if sorted(zip(x[i], x[j], strict=True)) != sorted(zip(y[i], y[j], strict=True)):
            raise ValueError("Pair count changed")


def histogram(rows, p, three):
    cols = sum(1 << i for i in three)
    result = [0] * 8
    for v in rows:
        if (v >> p) & cols:
            continue
        i, j, k = three
        key = 4 * ((v >> i) & 1) + 2 * ((v >> j) & 1) + ((v >> k) & 1)
        result[key] += 1
    return tuple(result)


def example(rows, coords, move, three):
    """Report the actual and alternative 3-site counts without read identifiers."""
    p = len(coords)
    verify(move, p)
    old = histogram(move.rows, p, three)
    new = histogram(move.alternative(), p, three)
    count = histogram(rows, p, three)
    if sum(old) != 4 or any(a + b != 1 for a, b in zip(old, new, strict=True)):
        raise ValueError("Three fully called partitions required")
    alt = tuple(v + b - a for v, a, b in zip(count, old, new, strict=True))
    if min(alt) < 0:
        raise ValueError("Witness rows absent from sample")
    return dict(
        **{k: coords[i] for k, i in zip(("x", "y", "z"), three, strict=True)},
        original=count,
        alternative=alt,
        complete=sum(count),
        flip=tuple(coords[i] for i in positions(move.change)),
        balanced=bool(move.balanced),
        spacing=min(abs(coords[i] - coords[j]) for i, j in combinations(three, 2)),
    )


def audit(rows, coords, anchors=(), remote=50):
    """Count sets of four row types and return one certificate per requested anchor."""
    if not coords or list(coords) != sorted(set(coords)) or remote < 0:
        raise ValueError("Use distinct ordered coordinates and a nonnegative distance")
    keys = {None, *anchors}
    p = len(coords)
    if any(
        len(a) != 2 or a[0] == a[1] or not all(0 <= z < p for z in a)
        for a in keys
        if a is not None
    ):
        raise ValueError("Expect two distinct in-range indices per anchor")
    best = {}
    tallies = defaultdict(Counter)
    for move in moves(rows, p):
        for anchor in keys:
            far = choose(move.parts, coords, remote, anchor)
            three = far or choose(move.parts, coords, 0, anchor)
            if three is None:
                continue
            t = tallies[anchor]
            t["sets"] += 1
            t["balanced"] += int(bool(move.balanced))
            t["far"] += int(bool(far))
            t["both"] += int(bool(far and move.balanced))
            key = (not move.balanced, not far, three, move.rows)
            if anchor not in best or key < best[anchor][0]:
                best[anchor] = (key, move, three)
    return {
        anchor: dict(
            **{s: tallies[anchor][s] for s in ("sets", "balanced", "far", "both")},
            certificate=example(rows, coords, *best[anchor][1:])
            if anchor in best
            else None,
        )
        for anchor in sorted(keys, key=lambda k: k or ())
    }
