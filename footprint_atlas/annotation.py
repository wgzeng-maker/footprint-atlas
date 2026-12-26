"""Pilot-only increasing protection rules with two later checks and coverage on WT."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256

import numpy as np

from . import dominance as order
from .core import check

FAMILIES = ("site", "count", "pair", "full")
SIGNS = {"more": 1, "less": -1}


def words(x):
    """Pack a binary matrix at unrestricted width. First position is the high bit."""
    w = x.shape[1]
    check(
        w > 0 and np.isin(x, [0, 1]).all(),
        "Expected at least one position with binary draws",
    )
    return Counter(
        int.from_bytes(row, "big") >> (-w % 8) for row in np.packbits(x, axis=1)
    )


def measured(x):
    if x is None or not len(x):
        return None
    check(np.isin(x, [-1, 0, 1]).all(), "Unknown read code")
    return words(x == 1), words(x != 0)


def resolution(rule, reference):
    if reference is None:
        return (0, 0, 0)
    lo, hi = reference
    yes = rule.count(lo)
    possible = rule.count(hi)
    return yes, sum(hi.values()) - possible, possible - yes


def margins(x, pairs):
    """All restricted labels by simultaneous tallies. First entry always means never."""
    x = np.asarray(x, dtype=np.int64)
    w = x.shape[1]
    y = x.sum(0)
    count = np.bincount(x.sum(1), minlength=w + 1)[1:][::-1].cumsum()[::-1]
    i, j = pairs
    both = (x.T @ x)[i, j]
    either = y[i] + y[j] - both
    return dict(site=np.r_[0, y], count=np.r_[0, count], pair=np.r_[0, y, both, either])


def restricted(family, train, held, sign, width, pairs):
    """Pick the first restricted winner. All equally good choices inform the range."""
    early = sign * train[family]
    tied = np.flatnonzero(early == early.max())
    later = sign * held[family][tied]
    k = int(tied[0])
    if not k:
        rule = order.Label()
    elif family == "count":
        rule = order.Label(threshold=k)
    elif k <= width:
        rule = order.Label((1 << (width - k),))
    else:
        mode, pos = divmod(k - width - 1, len(pairs[0]))
        a, b = (1 << (width - 1 - int(v[pos])) for v in pairs)
        rule = order.Label((a, b) if mode else (a | b,))
    return rule, int(early[k]), int(later.min()), int(later.max())


def digest(rule):
    text = (
        "t" + str(rule.threshold)
        if rule.threshold
        else "c" + ".".join(map(str, rule.clauses))
    )
    return sha256(text.encode("ascii")).hexdigest()


def pvalue(a, b, sign):
    if sign < 0:
        a, b = b, a
    return order.upper_tail(a, 64, b, 64)


@dataclass
class Entry:
    family: str
    direction: str
    rule: order.Label
    counts: tuple
    low: int
    high: int
    resolved: tuple

    @property
    def sign(self):
        return SIGNS[self.direction]

    @property
    def changes(self):
        return tuple(self.sign * (b - a) for a, b in self.counts)

    @property
    def tail(self):
        return max(pvalue(*k, self.sign) for k in self.counts[1:])

    def record(self, comparisons):
        rule = self.rule
        yes, no, unresolved = self.resolved
        d0, d1, d2 = self.changes
        p = self.tail
        cutoff = Fraction(1, 20 * len(FAMILIES) * comparisons)
        repeat = min(d0, d1, d2) * 20 >= 64
        return dict(
            family=self.family,
            direction=self.direction,
            threshold=rule.threshold or 0,
            clauses=len(rule.clauses),
            largest=max((mask.bit_count() for mask in rule.clauses), default=0),
            fingerprint=digest(rule),
            early_ref=self.counts[0][0],
            early_alt=self.counts[0][1],
            first_ref=self.counts[1][0],
            first_alt=self.counts[1][1],
            second_ref=self.counts[2][0],
            second_alt=self.counts[2][1],
            early=d0 / 64,
            weakest=min(d1, d2) / 64,
            later=(d1 + d2) / 128,
            low=self.low / 128,
            high=self.high / 128,
            p=format(float(p), ".12g"),
            repeated=int(repeat),
            joint_ok=int(repeat and p <= cutoff),
            passed=int(repeat and p <= cutoff / 2),
            original_yes=yes,
            original_no=no,
            original_unknown=unresolved,
        )


def choose(grid, v, reference=None):
    """All four families see only rows 1-64 for rule choice. Never pool matched seeds in a test."""
    w = len(grid.sites)
    check(
        w > 0 and 0 < v < len(grid.tags),
        "Choose an edited version with eligible positions",
    )
    x = grid.versions[[0, v], :192]
    check(x.shape == (2, 192, w), "Need 192 predictions per version")
    pairs = np.triu_indices(w, 1)

    def differences(slice_):
        first, second = (margins(a[slice_], pairs) for a in x)
        return {k: second[k] - first[k] for k in first}

    train = differences(slice(64))
    held = differences(slice(64, 192))
    main, a, b = (
        (words(first), words(second))
        for first, second in (
            (x[0, :64], x[1, :64]),
            (x[0, 64:128], x[1, 128:]),
            (x[0, 128:], x[1, 64:128]),
        )
    )
    pilot = order.contrast(*main)
    future = order.contrast(a[0] + b[0], a[1] + b[1])
    if reference is None:
        reference = measured(grid.original)
    results = []
    for name, sign in SIGNS.items():
        p, q = (pilot, future) if sign > 0 else (pilot.reverse(), future.reverse())
        full, score = p.best()
        interval = p.extremes(q)
        check(
            all((i * 128).denominator == 1 for i in interval),
            "Tie range disagrees with sample size",
        )
        for family in FAMILIES:
            if family == "full":
                rule, early, low, high = (
                    full,
                    int(score * 64),
                    int(interval[0] * 128),
                    int(interval[1] * 128),
                )
            else:
                rule, early, low, high = restricted(family, train, held, sign, w, pairs)
            counts = tuple((rule.count(u), rule.count(vv)) for u, vv in (main, a, b))
            result = Entry(
                family, name, rule, counts, low, high, resolution(rule, reference)
            )
            d, e, f = result.changes
            check(
                0 <= d == early <= score * 64 and low <= e + f <= high,
                "Restricted and full tallies disagree",
            )
            results.append(result)
    return results


def archive(edit, guard=5):
    """Locate an archived edit on its frozen region-wide common grid."""
    from . import data, shapes

    for w in data.files("archive"):
        for name, sites in w.edits.items():
            if w.key(name) == edit and len(sites) == 1:
                g = shapes.prepare(w, guard=guard, minimum=1, keep_sparse=True)
                return g, choose(g, g.tags.index(name))
    raise ValueError("No matching single substitution in the archive")
