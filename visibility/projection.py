"""A paired audit of information lost on a shorter coordinate list.

A run means that every listed call in an interval is protected. No minimum
length, TF labels, or claim about the unmeasured bases is part of this event.
The functions accept a grid for each version, so a missing target and an
unresolved target have different meanings.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, pairwise

from records_io import OBSERVED, check

YES, NO, MAYBE = "run", "interrupted", "unknown"
MODES = ("shared", "native", "union")


def event(calls):
    """Universal, impossible, or possible after completing question marks.

    Input is restricted to the span between two observed endpoints, inclusive.
    A dot can be included as an unknown for the union sensitivity analysis.
    """
    check(
        len(calls) >= 2
        and calls[0] in OBSERVED
        and calls[-1] in OBSERVED
        and set(calls) <= set("Po?."),
        "A run must span two observed endpoints with no clipping",
    )
    if "o" in calls:
        return NO
    if "?" in calls or "." in calls:
        return MAYBE
    return YES


@dataclass(frozen=True)
class Row:
    """One aligned fragment over the union of the two lists of targets.

    P and o encode protected and accessible, ? an unknown reading, . an
    unavailable target and ~ a coordinate beyond a fragment's supported span.
    shared is a subset of positions eligible on both versions. It can be
    smaller if a context filter removes additional positions from the comparison.
    """

    pos: tuple[int, ...]
    marks: str
    shared: tuple[bool, ...]

    def __post_init__(self):
        check(
            len(self.pos) == len(self.marks) == len(self.shared),
            "Mismatched row length",
        )
        check(all(a < b for a, b in pairwise(self.pos)), "Positions must increase")
        check(
            set(self.marks) <= set("Po?.~") and "~" not in self.marks.strip("~"),
            "Invalid calls or internal clipping",
        )
        check(
            all(not shared or c != "." for shared, c in zip(self.shared, self.marks)),
            "Shared site absent",
        )

    def gaps(self):
        """Yield adjacent retained anchors, including unobserved flanks for attrition."""
        selected = [i for i, keep in enumerate(self.shared) if keep]
        for i, j in pairwise(selected):
            if j > i + 1 and "~" not in self.marks[i : j + 1]:
                yield i, j

    def pairs(self):
        """Every pair with shared, observed endpoints on this fragment."""
        selected = [
            i
            for i, keep in enumerate(self.shared)
            if keep and self.marks[i] in OBSERVED
        ]
        yield from combinations(selected, 2)

    def outcomes(self, i, j):
        check(
            0 <= i < j < len(self.pos)
            and self.shared[i]
            and self.shared[j]
            and self.marks[i] in OBSERVED
            and self.marks[j] in OBSERVED,
            "Need two measured shared endpoints",
        )
        span = self.marks[i : j + 1]
        if self.marks[i] == "o" or self.marks[j] == "o":
            return (NO,) * 3
        shared = "".join(self.marks[h] for h in range(i, j + 1) if self.shared[h])
        return event(shared), event(span.replace(".", "")), event(span)

    def lost_sites(self, i, j):
        return tuple(
            self.pos[h]
            for h in range(i + 1, j)
            if not self.shared[h] and self.marks[h] == "o"
        )

    def bracketed_lengths(self, i, j):
        """Lengths of the runs containing i and j separated by one accessible block.

        Require measured flanking accessible marks and complete native data locally.
        Missing or clipped evidence stops a run rather than supplying a boundary.
        """
        keep = [h for h, c in enumerate(self.marks) if c != "."]
        m = "".join(self.marks[h] for h in keep)
        p = [self.pos[h] for h in keep]
        a, b = keep.index(i), keep.index(j)
        if m[a] != "P" or m[b] != "P":
            return None
        interior = m[a : b + 1].strip("P")
        if not interior or set(interior) != {"o"}:
            return None
        first = m.index("o", a, b)
        last = m.rindex("o", a, b)
        while a > 0 and m[a - 1] == "P":
            a -= 1
        while b + 1 < len(m) and m[b + 1] == "P":
            b += 1
        if a == 0 or b + 1 == len(m) or m[a - 1] != "o" or m[b + 1] != "o":
            return None
        left = (p[first - 1] + p[first] - p[a - 1] - p[a]) / 2 + 1
        right = (p[b] + p[b + 1] - p[last] - p[last + 1]) / 2 + 1
        return left, right


def align(ref_sites, alt_sites, marks, version, exclude=()):
    """Align a list of native calls without deleting or inventing a value."""
    check(version in (0, 1), "Version must be zero or one")
    native = (ref_sites, alt_sites)[version]
    check(
        all(a < b for p in (ref_sites, alt_sites) for a, b in pairwise(p)),
        "Bad input grid",
    )
    check("." not in marks, "Dots are assigned by alignment")
    check(len(marks) == len(native), "Expected a call for each native site")
    lookup = dict(zip(native, marks, strict=True))
    pos = tuple(sorted(set(ref_sites).union(alt_sites)))
    common = set(ref_sites).intersection(alt_sites)
    check(set(exclude) <= common, "Only common positions can be additionally filtered")
    common.difference_update(exclude)
    untrimmed = [p for p in native if lookup[p] != "~"]
    lo, hi = (untrimmed[0], untrimmed[-1]) if untrimmed else (1, 0)
    padded = "".join(lookup.get(p, "." if lo < p < hi else "~") for p in pos)
    return Row(pos, padded, tuple(p in common for p in pos))


def endpoint_sign(b6, cast, mode):
    """Sign of a difference in empirical event shares, robust to missing calls."""
    n0, n1 = b6["n"], cast["n"]
    if not n0 or not n1:
        return "no_rows"
    lo0, lo1 = b6[mode, YES], cast[mode, YES]
    hi0, hi1 = lo0 + b6[mode, MAYBE], lo1 + cast[mode, MAYBE]
    if lo1 * n0 > hi0 * n1:
        return "CAST_higher"
    if lo0 * n1 > hi1 * n0:
        return "B6_higher"
    if lo0 == hi0 and lo1 == hi1:
        return "tie"
    return "unresolved"


def tally(counts, outcomes, ends_protected):
    counts["n"] += 1
    counts["protected"] += int(ends_protected)
    for mode, outcome in zip(MODES, outcomes, strict=True):
        counts[mode, outcome] += 1
    if outcomes[0] == YES and outcomes[1] == NO:
        counts["erased"] += 1
    if outcomes[0] == YES and outcomes[1] == MAYBE:
        counts["withheld"] += 1


def both_libraries(counts, mode):
    """Return a strict sign only if the resolved direction agrees in both libraries."""
    signs = [endpoint_sign(counts[2 * i], counts[2 * i + 1], mode) for i in range(2)]
    return signs[0] if signs[0] == signs[1] else "mixed"
