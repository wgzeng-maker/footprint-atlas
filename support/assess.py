"""Keep the raw observations, existing annotation and its support separate."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from stability import (
    EDGE,
    LONG,
    SHORT,
    Rules,
    boundary_range,
    calls,
    coordinates,
    possibilities,
    published,
)


@dataclass
class Assessment:
    raw: np.ndarray
    labels: np.ndarray
    possible: np.ndarray
    moving: np.ndarray
    minimum: np.ndarray
    maximum: np.ndarray
    enough: np.ndarray

    @property
    def original(self):
        return np.where(self.labels == 2, SHORT, np.where(self.labels == 3, LONG, 0)).astype(
            np.uint8
        )

    @property
    def direct(self):
        return self.enough[:, None] & (self.raw == 1) & (self.labels >= 2)

    @property
    def supported(self):
        return self.direct & (self.possible == self.original)

    @property
    def robust(self):
        return self.supported & (self.moving == self.original)


def assess(matrix, sites, rules=Rules()):
    p = coordinates(sites)
    a = calls(matrix, len(p))
    labels = published(a, p, rules)
    enough = (a >= 0).sum(1) >= 3
    if len(p) < 3:
        na = np.zeros_like(a, dtype=np.uint8)
        return Assessment(a, labels, na, na, np.full_like(a, -1), np.full_like(a, -1), enough)
    opts = possibilities(a, p, rules)
    bracket = boundary_range(a, p)
    return Assessment(
        a, labels, opts, bracket.possible(rules.cutoff), bracket.minimum, bracket.maximum, enough
    )


def runs(q):
    """One record per retained span. Use index arrays to avoid counting its
    many columns as many unequally sized runs. Each recorded member must
    keep its original size label. Boundaries are assessed separately.
    """
    span = (q.labels >= 2) & q.enough[:, None]
    previous = np.zeros_like(span)
    following = np.zeros_like(span)
    previous[:, 1:] = span[:, :-1]
    following[:, :-1] = span[:, 1:]
    r, i = np.nonzero(span & ~previous)
    s, j = np.nonzero(span & ~following)
    if not (
        np.array_equal(r, s)
        and (i <= j).all()
        and (q.raw[r, i] == 1).all()
        and (q.raw[r, j] == 1).all()
        and (q.labels[r, i] == q.labels[r, j]).all()
    ):
        raise AssertionError("Unexpected protected runs")

    # A protected run produced by the caller can bridge any number of
    # missing columns. A measured zero always ends that run.
    def any_inside(mask):
        count = np.pad(np.cumsum(mask, axis=1), ((0, 0), (1, 0)))
        return count[r, j + 1] != count[r, i]

    if any_inside(q.raw == 0).any():
        raise AssertionError("Unexpected accessible call inside a protected run")
    separated = any_inside(q.raw < 0)
    unknown_left = (i > 0) & (q.raw[r, i - 1] < 0)
    unknown_right = (j + 1 < span.shape[1]) & (q.raw[r, np.minimum(j + 1, span.shape[1] - 1)] < 0)
    definite = ~any_inside(q.direct & ~q.supported)
    other = np.where(q.labels == 2, LONG, SHORT)
    return dict(
        row=r,
        first=i,
        last=j,
        code=q.labels[r, i],
        fixed_size=definite,
        other_size=any_inside(q.direct & ((q.possible & other) != 0)),
        can_trim=any_inside(q.direct & ((q.possible & EDGE) != 0)),
        split=separated,
        fixed_span=~(separated | unknown_left | unknown_right),
        internal=q.moving[r, i] > 0,
        both=~any_inside(q.direct & ~q.robust),
    )


def summaries(q):
    """Additive summaries. A row can appear once per class. A span can
    appear at several coordinates, so report both counts explicitly.
    """
    spans = runs(q)
    enough = q.enough[:, None]
    for label, bit, other in ((2, SHORT, LONG), (3, LONG, SHORT)):
        seen = q.labels == label
        direct = seen & q.direct
        fixed = direct & q.supported
        inside = direct & (q.moving > 0)
        idx = spans["code"] == label
        yield dict(
            size="short" if label == 2 else "long",
            raw_labels=seen.sum(),
            fallback=(seen & ~enough).sum(),
            over_missing=(seen & enough & (q.raw < 0)).sum(),
            direct=direct.sum(),
            fixed=fixed.sum(),
            other_possible=(direct & ((q.possible & other) > 0)).sum(),
            edge_possible=(direct & ((q.possible & EDGE) > 0)).sum(),
            incompatible=(direct & ((q.possible & bit) == 0)).sum(),
            internal=inside.sum(),
            fixed_internal=(inside & fixed).sum(),
            both=(direct & q.robust).sum(),
            rows_with_label=direct.any(1).sum(),
            rows_can_change=(direct & ~fixed).any(1).sum(),
            spans=idx.sum(),
            stable_spans=spans["fixed_size"][idx].sum(),
            spans_can_switch=spans["other_size"][idx].sum(),
            spans_can_trim=spans["can_trim"][idx].sum(),
            spans_can_split=spans["split"][idx].sum(),
            fixed_endpoints=spans["fixed_span"][idx].sum(),
            internal_spans=spans["internal"][idx].sum(),
            stable_internal_spans=(spans["fixed_size"] & spans["internal"])[idx].sum(),
            both_spans=spans["both"][idx].sum(),
        )


def frequencies(possible, bit):
    """Per-site marginal count bounds. Intervals cannot be multiplied."""
    if bit not in (SHORT, LONG) or (possible == 0).any():
        raise ValueError("Need assessed positions and a size bit")
    return (possible == bit).sum(0), ((possible & bit) > 0).sum(0)


def rows_summary(q):
    counts = (q.raw >= 0).sum(1)
    with_any = q.direct.any(1)
    return dict(
        rows=len(counts),
        empty=(counts == 0).sum(),
        below_three=(counts < 3).sum(),
        cells=q.raw.size,
        missing=(q.raw < 0).sum(),
        protected=(q.raw == 1).sum(),
        direct_trimmed=((q.raw == 1) & (q.labels < 2) & q.enough[:, None]).sum(),
        with_any=with_any.sum(),
        any_ambiguous=(q.direct & ~q.supported).any(1).sum(),
        with_internal=(q.direct & (q.moving > 0)).any(1).sum(),
        any_internal_ambiguous=(q.direct & (q.moving > 0) & ~q.supported).any(1).sum(),
        any_spacing_ambiguous=(q.supported & (q.moving > 0) & ~q.robust).any(1).sum(),
    )
