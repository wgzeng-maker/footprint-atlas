"""Audit individual proposals, and bound population fractions on a fixed grid.

Use the paper's protected labels and the existing exact Grid implementation.
Positions are column indices for .at(); panel coordinates for scan().
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from logic import APART, TOGETHER, Label, classify, long_classes, prefix
from project import Grid, Rules, coordinates


@dataclass
class Claims:
    proposed: np.ndarray
    confirmed: np.ndarray
    protected: np.ndarray


def indices(i, j, n):
    a, b = np.atleast_1d(i), np.atleast_1d(j)
    if (
        a.shape != b.shape
        or a.ndim != 1
        or a.dtype.kind not in "iu"
        or b.dtype.kind not in "iu"
        or (a < 0).any()
        or (a >= b).any()
        or (b >= n).any()
    ):
        raise ValueError("Expected equally sized vectors of ordered, in-range column indices")
    return a.astype(int), b.astype(int)


class Links:
    """Two calls total. The original analysis plus one extra all-zero pass."""

    def __init__(self, raw, sites, rules=Rules()):
        self.p = coordinates(sites).astype(int)
        if len(self.p) < 3 or rules.cutoff < rules.border:
            raise ValueError("At least 3 positions and long cutoff >= protected border required")
        self.original = Label.prepare(raw, self.p, rules)
        self.x = self.original.x
        if not len(self.x):
            raise ValueError("No molecular rows")
        self.enough = (self.x >= 0).sum(1)[:, None] >= 3
        zero = np.maximum(self.x, 0)
        self.low = long_classes(zero, self.p, rules)
        self.zero_count = prefix(zero == 0)

    def at(self, i, j):
        i, j = indices(i, j, len(self.p))
        direct = self.original.direct(i, j)
        proposed = self.original.classes(i, j) * (direct & self.enough)
        lower = classify(self.low, self.zero_count, i, j)
        return Claims(proposed, (proposed > 0) & (lower == proposed), direct)


def decision(low, high):
    if low is None:
        return "no_qualifying_row"
    if low > 0.5:
        return "joined"
    if high < 0.5:
        return "separate"
    return "tie_or_unresolved"


def fraction(a, b):
    return a / b if b else None


def candidate_columns(p, pair=None, lo=1, hi=None, inside=0):
    """Yield small blocks. Avoid allocating a full triangle for long input grids."""
    if pair is not None:
        if len(pair) != 2 or not all(isinstance(x, (int, np.integer)) for x in pair):
            raise ValueError("Provide two integer site coordinates")
        col = np.searchsorted(p, pair)
        if (col >= len(p)).any() or not np.array_equal(p[col], pair) or col[0] >= col[1]:
            raise ValueError("Both coordinates must be listed in increasing order")
        yield col[:1], col[1:]
        return
    if lo < 1 or (hi is not None and hi < lo) or inside < 0:
        raise ValueError("Check the span and minimum interior count")
    for a, x in enumerate(p):
        start = max(a + inside + 1, int(np.searchsorted(p, int(x) + lo)))
        end = len(p) if hi is None else int(np.searchsorted(p, int(x) + hi, side="right"))
        if start < end:
            yield np.full(end - start, a, dtype=int), np.arange(start, end)


class SiteIndex:
    """Collapse overlapping pairs on a read before ranking individual sites."""

    def __init__(self):
        self.p = self.x = self.seen = self.events = None

    def prepare(self, p, x):
        self.p, self.x = p, x
        self.seen = np.zeros_like(x, dtype=bool)
        self.events = np.zeros(len(p), dtype=np.int64)

    def note(self, rows, cols):
        self.seen[rows, cols] = True
        np.add.at(self.events, cols, 1)

    def rows(self):
        if self.p is None:
            raise ValueError("Consume the scan iterator before reading site counts")
        x, p = self.x, self.p
        for t, position in enumerate(p):
            gap = int(p[t + 1] - p[t - 1] - 1) if 0 < t < len(p) - 1 else None
            yield dict(
                site=int(position),
                accessible=int((x[:, t] == 0).sum()),
                protected=int((x[:, t] == 1).sum()),
                missing=int((x[:, t] < 0).sum()),
                reads_with_single_break=int(self.seen[:, t].sum()),
                pair_occurrences=int(self.events[t]),
                gap_if_removed=gap,
            )


def scan(
    raw,
    sites,
    rules=Rules(),
    *,
    pair=None,
    lo=1,
    hi=None,
    inside=0,
    visible=False,
    proposals_only=False,
    batch=100000,
    site_index=None,
    alert_gap=15,
):
    """One summary for every pair. 'visible' restricts the denominator to rows
    directly protected at both endpoints. It does not alter the proposals.
    """
    from links import bounds_from_counts

    if batch < 1:
        raise ValueError("Require a positive work batch")
    if not isinstance(alert_gap, (int, np.integer)) or alert_gap < 1:
        raise ValueError("The gap warning must be a positive number of bases")
    caller = Links(raw, sites, rules)
    p, x = caller.p, caller.x
    n = len(x)
    grid = None if proposals_only else Grid(x, p, rules)
    sub = max(1, batch // n)
    known = prefix(x >= 0)
    if site_index is not None:
        site_index.prepare(p, x)
    last_zero = np.maximum.accumulate(np.where(x == 0, np.arange(len(p)), -1), axis=1)
    for ii, jj in candidate_columns(p, pair, lo, hi, inside):
        # Each block has one left coordinate and one or more increasing right columns.
        gaps = np.maximum.accumulate(np.diff(p[ii[0] : jj[-1] + 1]) - 1)
        for b in range(0, len(ii), sub):
            i, j = ii[b : b + sub], jj[b : b + sub]
            c = caller.at(i, j)
            same = c.proposed == TOGETHER
            split = c.proposed == APART
            observed = (x[:, i] >= 0) & (x[:, j] >= 0)
            bracketed = split & caller.original.complete(i, j)
            single = bracketed & (caller.original.zeros[:, j] - caller.original.zeros[:, i] == 1)
            # Every bracketed separation is confirmed. If this one interior
            # zero is removed from the grid, no separator remains.
            if (bracketed & ~c.confirmed).any():
                raise AssertionError("A fully measured split failed confirmation")
            rr, kk = np.nonzero(single)
            site = last_zero[rr, j[kk]]
            if site_index is not None:
                site_index.note(rr, site)
            best = {}
            if len(kk):
                # Sorted keys break frequency ties by earliest position.
                codes, freq = np.unique(kk * len(p) + site, return_counts=True)
                for code, count in zip(codes, freq):
                    col, base = divmod(int(code), len(p))
                    if col not in best or count > best[col][0]:
                        best[col] = (int(count), int(p[base]))
            numbers = dict(
                endpoints_recorded=observed.sum(0),
                endpoints_protected=c.protected.sum(0),
                continuous_coverage=((known[:, j] - known[:, i] == j - i) & observed).sum(0),
                proposed_join=same.sum(0),
                proposed_split=split.sum(0),
                certified_join=(same & c.confirmed).sum(0),
                certified_split=(split & c.confirmed).sum(0),
                bracketed_split=bracketed.sum(0),
                one_break=single.sum(0),
            )
            if grid is not None:
                z = grid.at(i, j)
                totals = [
                    (v & c.protected if visible else v).sum(0)
                    for v in (
                        z.same_must,
                        z.same_can,
                        z.split_must,
                        z.split_can,
                        z.both_must,
                        z.both_can,
                    )
                ]
            for k, (a, t) in enumerate(zip(i, j, strict=True)):
                d = {name: int(v[k]) for name, v in numbers.items()}
                joint = d["proposed_join"]
                proposals = joint + d["proposed_split"]
                checked = d["certified_join"] + d["certified_split"]
                top_count, top_site = best.get(k, (0, None))
                yield_row = dict(
                    left=int(p[a]),
                    right=int(p[t]),
                    span=int(p[t] - p[a]),
                    interior=t - a - 1,
                    longest_gap_bp=int(gaps[t - a - 1]),
                    warning_bp=int(alert_gap),
                    gap_warning=bool(gaps[t - a - 1] >= alert_gap),
                    rows=n,
                    **d,
                    top_break_site=top_site,
                    top_break_count=top_count,
                    held_for_review=proposals - checked,
                    no_proposal=n - proposals,
                    proposed_fraction=fraction(joint, proposals),
                )
                if grid is not None:
                    s = bounds_from_counts(*(v[k] for v in totals))
                    yield_row.update(
                        cohort="directly_protected" if visible else "all",
                        cohort_rows=d["endpoints_protected"] if visible else n,
                        **s,
                        may_be_empty=s["both_min"] == 0,
                        majority=decision(s["low"], s["high"]),
                    )
                yield yield_row
