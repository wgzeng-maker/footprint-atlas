"""Uncertainty in the published size labels conditional on the supplied site grid.

One bit per possible outcome after resolving the input -1 values. Bits are NOT
the caller's label codes. We deliberately pool accessible, linker and censored
raw zero since none of these is a short or long protected footprint.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from vendor import call_states as paper

ZERO, EDGE, SHORT, LONG = 1, 2, 4, 8
SIZE_BITS = (SHORT, LONG)
NAMES = {ZERO: "raw zero", EDGE: "edge", SHORT: "short", LONG: "long"}


def describe(mask):
    return "|".join(name for flag, name in NAMES.items() if int(mask) & flag)


@dataclass(frozen=True)
class Rules:
    cutoff: float = paper.OC_THRESH
    border: float = paper.OC_BORDER_VAL
    accessible_cutoff: float = paper.AC_THRESH
    accessible_border: float = paper.AC_BORDER_VAL

    def __post_init__(self):
        for x in (self.cutoff, self.border, self.accessible_cutoff, self.accessible_border):
            if not np.isfinite(x) or x <= 0:
                raise ValueError("Require positive, finite thresholds")


def coordinates(sites):
    p = np.asarray(sites)
    if (
        p.ndim != 1
        or p.dtype.kind not in "iuf"
        or not np.isfinite(p).all()
        or (np.abs(p.astype(float)) > 2**50).any()
        or not np.equal(p, np.floor(p)).all()
        or (np.diff(p.astype(float)) <= 0).any()
    ):
        raise ValueError("Expected increasing, integer base positions")
    return p.astype(float)


def calls(matrix, n):
    m = np.asarray(matrix)
    if (
        m.ndim != 2
        or m.shape[1] != n
        or m.dtype.kind not in "iuf"
        or not np.isin(m, (-1, 0, 1)).all()
    ):
        raise ValueError(
            "Expected rows of -1 (missing), 0 (accessible) and 1 (protected) on this grid"
        )
    return np.ascontiguousarray(m, dtype=np.int8)


def published(matrix, sites, rules=Rules()):
    """Serial invocation of the paper code. Keep even labels over missing inputs."""
    p = coordinates(sites)
    m = calls(matrix, len(p))
    occupied, _ = paper.stretches(m, p, rules.border)
    accessible, _ = paper.stretches(
        paper.occupied_classes(occupied, rules.cutoff), p, rules.accessible_border, True
    )
    return paper.final_classes(accessible, rules.accessible_cutoff)


def completed_bits(matrix, labels):
    """Encode *complete* raw/called rows for comparison to the bound."""
    raw, y = np.asarray(matrix), np.asarray(labels)
    if (
        raw.shape != y.shape
        or not np.isin(raw, [0, 1]).all()
        or not np.isin(y, [0, 1, 2, 3, -1]).all()
    ):
        raise ValueError("Expected complete calls and corresponding paper labels")
    if ((raw == 0) & (y >= 2)).any() or ((raw == 1) & ((y == 0) | (y == 1))).any():
        raise ValueError("Inconsistent protection states")
    return np.where(raw == 0, ZERO, np.where(y == 2, SHORT, np.where(y == 3, LONG, EDGE))).astype(
        np.uint8
    )


def borders(p):
    mid = (p[:-1] + p[1:]) / 2
    return np.r_[p[0], mid], np.r_[mid, p[-1]]


def run_class(i, j, p, rules):
    """For witnesses. Full binary runs have only true grid edges to trim."""
    left, right = borders(p)
    bp = right[j] - left[i] + 1
    if (i == 0 or j == len(p) - 1) and bp < rules.border:
        return EDGE, bp
    return (SHORT if bp < rules.cutoff else LONG), bp


def possibilities(matrix, sites, rules=Rules()):
    """Exact per-site protected outcomes for every completion, O(rows*sites)
    after coordinate preprocessing. Only the final column needs its own
    right-border test. See METHODS.md for the running-maximum argument.
    """
    p = coordinates(sites)
    n = len(p)
    if n < 3:
        raise ValueError("Need >=3 listed positions to classify a completed row")
    a = calls(matrix, n)
    out = np.where(a != 1, ZERO, 0).astype(np.uint8)
    i = np.arange(n)
    row = np.arange(len(a))[:, None]
    # A run may start if the previous call could be zero.
    start = a != 1
    start[:, 1:] = a[:, :-1] != 1
    start[:, 0] = True
    # Latest permitted run end at or before j, ignoring interior zeroes.
    end = a != 1
    end[:, :-1] = a[:, 1:] != 1
    end[:, -1] = True
    last_end = np.maximum.accumulate(np.where(end, i, -1), axis=1)
    # A known zero cannot lie inside any proposed protected run.
    stop = np.minimum.accumulate(np.where(a == 0, i, n)[:, ::-1], axis=1)[:, ::-1] - 1
    left, right = borders(p)
    # Last column treated separately. For the other endpoints the only
    # possible grid edge lies at the left. Half-bp lengths are exact.
    first_allowed = np.where(i == 0, np.searchsorted(right, left + rules.border - 1), 0)
    first_long = np.searchsorted(right, left + rules.cutoff - 1)
    tail = right[-1] - left + 1
    last_label = np.where(tail < rules.border, EDGE, np.where(tail < rules.cutoff, SHORT, LONG))
    for bit, lo, hi in (
        (EDGE, i, first_allowed - 1),
        (SHORT, np.maximum(i, first_allowed), first_long - 1),
        (LONG, np.maximum(i, np.maximum(first_allowed, first_long)), n - 1),
    ):
        cap = np.minimum(stop, np.minimum(hi, n - 2))
        j = last_end[row, np.maximum(0, cap)]
        endpoint = np.where((cap >= lo) & (j >= lo), j, -1)
        endpoint = np.where((stop == n - 1) & (last_label == bit), n - 1, endpoint)
        reach = np.maximum.accumulate(np.where(start, endpoint, -1), axis=1)
        out[reach >= i] |= bit
    if (out == 0).any():
        raise AssertionError("Every input admits at least one completion")
    return out


@dataclass
class Brackets:
    internal: np.ndarray
    minimum: np.ndarray
    maximum: np.ndarray

    def possible(self, cutoff=paper.OC_THRESH):
        """Sharp short/long options at directly protected, bracketed sites.
        Zero here denotes unassessed. Do not treat a missing bracket as short.
        """
        return np.where(
            self.internal, SHORT * (self.minimum < cutoff) + LONG * (self.maximum >= cutoff), 0
        ).astype(np.uint8)


def boundary_range(matrix, sites):
    """Integer-base extremes if every protected grid run is connected, but
    either boundary may move anywhere before a flanking accessible site.
    """
    p = coordinates(sites).astype(np.int64)
    n = len(p)
    if n < 3:
        raise ValueError("Need >=3 listed positions")
    a = calls(matrix, n)
    i = np.arange(n)

    def around(breaks):
        before = np.maximum.accumulate(np.where(breaks, i, -1), axis=1)
        after = np.minimum.accumulate(np.where(breaks, i, n)[:, ::-1], axis=1)[:, ::-1]
        return before, after

    # Extremes require only the all-open and all-protected completions.
    prev_zero, next_zero = around(a == 0)
    before, after = around(a != 1)
    ok = (a == 1) & (prev_zero >= 0) & (next_zero < n)
    minimum = p[after[ok] - 1] - p[before[ok] + 1] + 1
    maximum = p[next_zero[ok]] - p[prev_zero[ok]] - 1
    if (minimum > maximum).any():
        raise AssertionError("Inconsistent bracket lengths")
    low = np.full(a.shape, -1, dtype=np.int64)
    high = low.copy()
    low[ok], high[ok] = minimum, maximum
    return Brackets(ok, low, high)


def witnesses(row, sites, at, rules=Rules()):
    """Return one actual completed molecule for each feasible focal class.
    Simple independent interval enumeration. Re-run each through paper code.
    """
    p = coordinates(sites)
    n = len(p)
    a = calls(np.asarray(row)[None, :], n)[0]
    if not 0 <= at < n:
        raise ValueError("Focal column outside grid")
    want = int(possibilities(a[None, :], p, rules)[0, at])
    examples = {}
    base = np.maximum(a, 0)
    if a[at] != 1:
        examples[ZERO] = (base, None, None, None)
    if a[at] != 0:
        for i in range(at, -1, -1):
            if a[i] == 0:
                break
            if i and a[i - 1] == 1:
                continue
            for j in range(at, n):
                if a[j] == 0:
                    break
                if j + 1 < n and a[j + 1] == 1:
                    continue
                bit, length = run_class(i, j, p, rules)
                if bit not in examples:
                    b = base.copy()
                    b[i : j + 1] = 1
                    examples[bit] = (b, i, j, length)
    if sum(examples) != want:
        raise AssertionError("Exhaustive witness disagreement")
    for bit, (b, *_) in examples.items():
        b = b[None, :]
        if (
            not (b[0, a >= 0] == a[a >= 0]).all()
            or completed_bits(b, published(b, p, rules))[0, at] != bit
        ):
            raise AssertionError("Example fails paper replay")
    return examples
