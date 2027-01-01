"""Minimize the number of readout pairs in a descriptive display.

Rules are arbitrary hashable obligations mapped to nonempty sets of (i, j).
A minimum display can have many valid choices. Solve those ties explicitly.
"""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache

Pair = tuple[int, int]


@dataclass(frozen=True)
class Display:
    selected: tuple[Pair, ...]
    possible: frozenset[Pair] | None
    required: frozenset[Pair] | None
    exact: bool
    states: int


class _Limit(Exception):
    pass


def _greedy(by_pair, quality):
    """Retain every obligation even when minimum size cannot be certified."""
    left = set().union(*by_pair.values())
    candidates = set(by_pair)
    selected = []
    while left:
        choice = min(
            candidates, key=lambda p: (-len(left & by_pair[p]), -quality.get(p, 0), p)
        )
        selected.append(choice)
        candidates.remove(choice)
        left -= by_pair[choice]
    return tuple(sorted(selected))


def minimum(needs, quality=None, *, limit=100000):
    """Display all targets. Preserve union and intersection over *all* minima.

    Among minimum-cardinality sets maximize total quality, then take the
    lexicographically smallest set of coordinates. This last choice affects
    only the displayed example and never the required or possible pairs.
    """
    if type(limit) is not int or limit < 1:
        raise ValueError("A positive state limit is required")
    quality = {} if quality is None else quality
    by_pair = defaultdict(set)
    for i, options in enumerate(needs.values()):
        if not options:
            raise ValueError("A target has no witness")
        for p in options:
            by_pair[p].add(i)
    if not needs:
        return Display((), frozenset(), frozenset(), True, 0)
    # Branch on the least flexible remaining target. Collapse readouts
    # equivalent for all remaining targets while retaining their identities.
    priority = sorted(enumerate(needs.values()), key=lambda item: len(item[1]))
    index = {i: j for j, (i, _) in enumerate(priority)}
    coords = sorted(by_pair)
    covers = [sum(1 << index[i] for i in by_pair[p]) for p in coords]
    slots = [[] for _ in needs]
    for j, p in enumerate(coords):
        for i in by_pair[p]:
            slots[index[i]].append(j)
    value = [quality.get(p, 0) for p in coords]
    states = 0

    @lru_cache(maxsize=None)
    def visit(left):
        nonlocal states
        if not left:
            return (0, 0, ()), 0, 0
        states += 1
        if states > limit:
            raise _Limit
        target = (left & -left).bit_length() - 1
        best = None
        joined = common = 0
        groups = defaultdict(list)
        for j in slots[target]:
            groups[left & ~covers[j]].append(j)
        for rest, group in groups.items():
            (d, neg_q, items), maybe, always = visit(rest)
            if best and d + 1 > best[0]:
                continue
            k = min(group, key=lambda j: (-value[j], j))
            key = d + 1, neg_q - value[k], tuple(sorted((*items, k)))
            option = maybe | sum(1 << j for j in group)
            mandatory = always | ((1 << k) if len(group) == 1 else 0)
            if not best or d + 1 < best[0]:
                best, joined, common = key, option, mandatory
            else:
                best = min(key, best)
                joined |= option
                common &= mandatory
        return best, joined, common

    try:
        (_, _, pick), maybe, always = visit((1 << len(needs)) - 1)
    except (_Limit, RecursionError):
        return Display(_greedy(by_pair, quality), None, None, False, states)
    finally:
        visit.cache_clear()

    def expand(mask):
        return frozenset(p for i, p in enumerate(coords) if mask >> i & 1)

    return Display(
        tuple(coords[i] for i in pick), expand(maybe), expand(always), True, states
    )
