"""Exact same-run vs separated-run choices on an incomplete measurement grid."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from stability import LONG, Rules, borders, calls, coordinates, possibilities


@dataclass
class Link:
    same_must: np.ndarray
    same_can: np.ndarray
    split_must: np.ndarray
    split_can: np.ndarray
    both_must: np.ndarray
    both_can: np.ndarray

    def counts(self):
        return tuple(
            x.sum(axis=0)
            for x in (
                self.same_must,
                self.same_can,
                self.split_must,
                self.split_can,
                self.both_must,
                self.both_can,
            )
        )


def conditional_bounds(link):
    """Sharp interval among rows where both endpoints are long. Feasible
    denominators are positive. No joint parent possible means undefined.
    """
    if link.both_can.ndim != 1:
        raise ValueError("Give one pair of columns")
    return bounds_from_counts(*link.counts())


def bounds_from_counts(*counts):
    s, S, d, D, a, A = map(int, counts)
    if A:
        low = s / (s + D) if s + D else 1.0
        high = S / (S + d) if S + d else 0.0
    else:
        low = high = None
    return dict(
        same_min=s, same_max=S, split_min=d, split_max=D, both_min=a, both_max=A, low=low, high=high
    )


def cumulative(a):
    return np.cumsum(a, axis=1, dtype=np.int32)


class Grid:
    """O(rows*sites) preprocessing. Each pair costs O(rows)."""

    def __init__(self, raw, sites, rules=Rules(), options=None):
        p = coordinates(sites)
        n = len(p)
        if rules.cutoff < rules.border:
            raise ValueError("Long-run monotonicity requires cutoff >= edge border")
        if n < 3:
            raise ValueError("Need at least three measurement positions")
        a = calls(raw, n)
        if options is None:
            options = possibilities(a, p, rules)
        if options.shape != a.shape or (options == 0).any():
            raise ValueError("Bad support table")
        self.n = n
        self.must = options == LONG
        self.can = (options & LONG) > 0
        self.zeros = cumulative(a == 0)
        self.breaks = cumulative(a != 1)
        # Fill every unknown with protection, except for a possible cut at k.
        # If k is missing, each side must be long enough. If k is a fixed
        # zero, possible long labels on its two sides can coexist directly.
        idx = np.arange(n)
        left, right = borders(p)
        start = np.maximum.accumulate(np.where(a == 0, idx + 1, 0), axis=1)
        stop = np.minimum.accumulate(np.where(a == 0, idx - 1, n - 1)[:, ::-1], axis=1)[:, ::-1]
        cuts = a == 0
        lsize = right[:-2] - left[np.minimum(start[:, 1:-1], n - 1)] + 1
        rsize = right[np.maximum(stop[:, 1:-1], 0)] - left[2:] + 1
        cuts[:, 1:-1] |= (a[:, 1:-1] < 0) & (lsize >= rules.cutoff) & (rsize >= rules.cutoff)
        self.cuts = cumulative(cuts)

    def at(self, i, j):
        """Return row booleans for one pair or equal arrays of pairs."""
        i, j = np.asarray(i), np.asarray(j)
        if (
            i.shape != j.shape
            or i.dtype.kind not in "iu"
            or j.dtype.kind not in "iu"
            or (i < 0).any()
            or (i >= j).any()
            or (j >= self.n).any()
        ):
            raise ValueError("Expected ordered pairs of column indices")
        both_can = self.can[:, i] & self.can[:, j]
        both_must = self.must[:, i] & self.must[:, j]
        # Endpoints of a possible pair have already been made protected.
        # Only a separator strictly inside counts.
        separated = self.zeros[:, j] != self.zeros[:, i]
        maybe = self.cuts[:, j - 1] != self.cuts[:, i]
        return Link(
            same_must=both_must & (self.breaks[:, j] == self.breaks[:, i]),
            same_can=both_can & ~separated,
            split_must=both_must & separated,
            split_can=both_can & maybe,
            both_must=both_must,
            both_can=both_can,
        )


def complete_events(raw, labels, i, j):
    if (raw < 0).any() or raw.shape != labels.shape or not 0 <= i < j < raw.shape[1]:
        raise ValueError("Expected a valid pair on complete rows")
    both = (labels[:, i] == 3) & (labels[:, j] == 3)
    same = both & (raw[:, i : j + 1] == 1).all(1)
    return same, both


def pilot_scores(raw, labels):
    """All pairs on the complete pilot draws, retaining the original grid."""
    if (raw < 0).any() or raw.shape != labels.shape:
        raise ValueError("Expected complete pilot rows")
    n = raw.shape[1]
    i, j = np.triu_indices(n, 2)
    both = (labels[:, i] == 3) & (labels[:, j] == 3)
    z = cumulative(raw == 0)
    same = both & (z[:, j] == z[:, i])
    return i, j, same.sum(0), both.sum(0)
