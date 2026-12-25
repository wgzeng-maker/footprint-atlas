"""Observable choices for a pair of long footprints on the authors' grid."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from project import Grid, Rules, calls, coordinates, published

NEITHER, APART, TOGETHER = 0, 1, 2
CATS = ("other", "separate", "joined")
GATES = ("paper", "row85", "observed_inside", "separator", "two_flanks", "twice", "sharp")


def matches(mask, expected, reason):
    if not np.array_equal(mask, expected):
        raise AssertionError(reason)


def prefix(x):
    return np.cumsum(x, axis=1, dtype=np.int32)


def long_classes(x, p, rules=Rules()):
    return published(x, p, rules) == 3


def classify(is_long, zeros, i, j):
    """Both endpoints long, and if so is there an accessible mark between?"""
    positive = is_long[:, i] & is_long[:, j]
    split = zeros[:, j] != zeros[:, i]
    return positive.astype(np.uint8) * (1 + (~split).astype(np.uint8))


@dataclass
class Label:
    x: np.ndarray
    is_long: np.ndarray
    zeros: np.ndarray
    missing: np.ndarray
    before: np.ndarray
    after: np.ndarray

    @classmethod
    def prepare(cls, x, p, rules=Rules()):
        a = calls(x, len(p))
        # At an observed one, find whether the first mark different from one
        # on each side is a known zero. Unknowns never count as brackets.
        i = np.arange(len(p))
        lft = np.maximum.accumulate(np.where(a != 1, i, -1), axis=1)
        rgt = np.minimum.accumulate(np.where(a != 1, i, len(p))[:, ::-1], axis=1)[:, ::-1]
        ix = np.arange(len(a))[:, None]
        before = (lft >= 0) & (a[ix, np.maximum(0, lft)] == 0)
        after = (rgt < len(p)) & (a[ix, np.minimum(len(p) - 1, rgt)] == 0)
        return cls(a, long_classes(a, p, rules), prefix(a == 0), prefix(a < 0), before, after)

    def classes(self, i, j):
        return classify(self.is_long, self.zeros, i, j)

    def direct(self, i, j):
        return (self.x[:, i] == 1) & (self.x[:, j] == 1)

    def complete(self, i, j):
        return (
            self.direct(i, j)
            & self.before[:, i]
            & self.after[:, j]
            & (self.missing[:, i] == self.missing[:, j])
        )


@dataclass
class Twice:
    low: np.ndarray
    high: np.ndarray
    zeros0: np.ndarray
    zeros1: np.ndarray

    @classmethod
    def prepare(cls, x, p, rules=Rules()):
        p = coordinates(p)
        if len(p) < 3 or rules.cutoff < rules.border:
            raise ValueError("Need >=3 positions and long cutoff >= protected edge threshold")
        a = calls(x, len(p))
        zero = np.maximum(a, 0)
        one = np.where(a < 0, 1, a)
        return cls(
            long_classes(zero, p, rules),
            long_classes(one, p, rules),
            prefix(zero == 0),
            prefix(one == 0),
        )

    def at(self, i, j):
        lo = classify(self.low, self.zeros0, i, j)
        hi = classify(self.high, self.zeros1, i, j)
        if (hi < lo).any():
            raise AssertionError("Violation of monotone order")
        return lo, hi


@dataclass
class Evidence:
    low: np.ndarray
    high: np.ndarray
    split_real: np.ndarray
    split_gap: np.ndarray

    @property
    def split_extreme(self):
        return (self.low == APART) | (self.high == APART)


class Analysis:
    def __init__(self, x, p, rules=Rules(), label=None):
        self.label = Label.prepare(x, p, rules) if label is None else label
        self.simple = Twice.prepare(x, p, rules)
        self.grid = Grid(x, p, rules)
        self.coverage = (self.label.x >= 0).sum(1)[:, None]

    def evidence(self, i, j):
        lo, hi = self.simple.at(i, j)
        q = self.grid.at(i, j)
        matches(q.both_must, lo > 0, "lower parent")
        matches(q.both_can, hi > 0, "upper parent")
        matches(q.same_must, lo == TOGETHER, "lower join")
        matches(q.same_can, hi == TOGETHER, "upper join")
        matches(q.split_must, (lo == APART) & (hi == APART), "guaranteed split")
        matches(
            q.same_must | q.split_must | ~q.both_can,
            lo == hi,
            "two fills and all completions disagree",
        )
        # A known zero or unknown strictly between the endpoints is
        # necessary for a split. The shortcut does not check lengths.
        cuts = self.simple.zeros0[:, j - 1] != self.simple.zeros0[:, i]
        loose = cuts & (hi > 0)
        z = Evidence(lo, hi, q.split_can, loose)
        if (q.split_can & ~loose).any() or (z.split_extreme & ~q.split_can).any():
            raise AssertionError("Split options not nested")
        return z, q

    def claims(self, i, j, z, q):
        predicted = self.label.classes(i, j)
        direct = self.label.direct(i, j)
        offer = direct & (predicted > 0) & (self.coverage >= 3)
        interior = self.label.missing[:, j] == self.label.missing[:, i]
        masks = dict(
            paper=offer,
            row85=offer & (self.coverage * 100 >= 85 * self.label.x.shape[1]),
            observed_inside=offer & interior,
            separator=offer & (interior | (predicted == APART)),
            two_flanks=offer & self.label.complete(i, j),
            twice=offer & (z.low == z.high) & (predicted == z.low),
            sharp=offer
            & (((predicted == APART) & q.split_must) | ((predicted == TOGETHER) & q.same_must)),
        )
        matches(masks["twice"], masks["sharp"], "Gate mismatch")
        matches(offer & (predicted == z.low), masks["sharp"], "One extra zero pass failed")
        if (masks["two_flanks"] & ~masks["sharp"]).any():
            raise AssertionError("A complete bracketed call changed")
        return predicted, masks


def divide(a, b, empty):
    return np.divide(a, b, where=b > 0, out=np.full(np.shape(b), empty, dtype=float))


def bounds(z, use=None):
    """Bounds given positive denominators. Always record empty groups separately."""

    def count(a):
        return (a if use is None else a & use).sum(0)

    low, high = z.low, z.high
    mn = count(low > 0)
    mx = count(high > 0)
    s = count(low == TOGETHER)
    S = count(high == TOGETHER)
    d = count((low == APART) & (high == APART))
    D = count(z.split_real)
    Dgap = count(z.split_gap)
    Dend = count(z.split_extreme)

    # If nobody must or can separate, every nonempty denominator gives 1.
    # If nobody can join, it gives 0.
    def lower(n):
        return np.where(mx > 0, divide(s, s + n, 1), np.nan)

    lo = lower(D)
    hi = np.where(mx > 0, divide(S, S + d, 0), np.nan)
    ordered = lower(mx - s)
    shortcut = lower(Dgap)
    endpoints = lower(Dend)
    f0 = divide(s, mn, np.nan)
    f1 = divide(S, mx, np.nan)
    if ((ordered > shortcut) | (shortcut > lo) | (lo > endpoints) | (endpoints > hi)).any():
        raise AssertionError("Inconsistent conditional limits")
    return dict(
        parent_min=mn,
        parent_max=mx,
        same_min=s,
        same_max=S,
        split_min=d,
        split_max=D,
        gap_split_max=Dgap,
        end_split_max=Dend,
        lo=lo,
        hi=hi,
        ordered=ordered,
        gap=shortcut,
        two=endpoints,
        ext_low=np.minimum(f0, f1),
        ext_high=np.maximum(f0, f1),
    )
