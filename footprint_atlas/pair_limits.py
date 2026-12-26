"""What can separate totals or linked measurements establish about a pair?

Use one 3 by 3 frequency table per version, in assay order 0, 1, missing.
The event of interest is (1, 1), and the conditional event is a right 1
given a left 1. Reverse the two binary labels before use for (0, 0).
"""

from dataclasses import dataclass
import numpy as np
from .core import check
from .mark_links import _table, excess_interval


@dataclass(frozen=True)
class Interval:
    low: np.ndarray
    high: np.ndarray

    def __sub__(self, other):
        return Interval(self.low - other.high, self.high - other.low)


@dataclass(frozen=True)
class Bounds:
    joint: Interval
    excess: Interval
    within: Interval

    def __sub__(self, other):
        return Bounds(
            self.joint - other.joint,
            self.excess - other.excess,
            self.within - other.within,
        )


def _maximum(n, a, b):
    """Maximize n*min(x,y) - x*y over two integer intervals."""
    low = np.maximum(a.low, b.low)
    high = np.minimum(a.high, b.high)
    # When the intervals intersect, choose equal counts nearest n/2.
    k = np.clip(n // 2, low, high)
    # Otherwise choose the closest endpoints. All products are integers.
    return np.where(low <= high, k * (n - k), high * (n - low))


def condition(low, n_low, high, n_high, known):
    # Require the conditioning group to be nonempty under every completion.
    def fraction(x, y):
        return np.divide(x, y, out=np.full_like(x, np.nan, dtype=float), where=known)

    return Interval(fraction(low, n_low), fraction(high, n_high))


def limits(table):
    """Two sharp ranges per quantity. First discard and then retain linkage."""
    h = _table(table)
    n = h.sum(axis=(-1, -2))
    check(n.min() > 0 and n.max() <= 3_000_000_000, "Invalid table depth")
    a = Interval(h[..., 1, :].sum(-1), n - h[..., 0, :].sum(-1))
    b = Interval(h[..., :, 1].sum(-1), n - h[..., :, 0].sum(-1))
    other = Interval(n - b.high, n - b.low)
    low = np.maximum(0, a.low + b.low - n)
    high = np.minimum(a.high, b.high)
    totals = Bounds(
        Interval(low / n, high / n),
        Interval(-_maximum(n, a, other) / (n * n), _maximum(n, a, b) / (n * n)),
        condition(low, a.low, np.minimum(a.low, b.high), a.low, a.low > 0),
    )
    observed = h[..., 1, 1]
    possible = h[..., 1:, 1:].sum(axis=(-1, -2))
    paired = Bounds(
        Interval(observed / n, possible / n),
        Interval(*excess_interval(h)),
        condition(
            observed,
            a.low + h[..., 2, 0] + h[..., 2, 2],
            possible,
            possible + h[..., 1, 0],
            a.low > 0,
        ),
    )
    return totals, paired


def changes(before, after):
    """Separate totals only, then restore original pairs, then both tables."""
    a, b = limits(before)
    c, d = limits(after)
    check(a.joint.low.shape == c.joint.low.shape, "Different pair collections")
    return {"sites": c - a, "original": c - b, "both": d - b}


def _convert(known, missing):
    flat = np.column_stack((known, missing))
    return flat[:, [0, 1, 4, 2, 3, 5, 6, 7, 8]].reshape(-1, 3, 3)


def overview(table, points):
    """Screen every saved pair. Keep only up to four examples in the report.

    Only declare a threshold if the entire interval lies beyond it. This
    describes the stored rows, including blanks. There is no noise model.
    """
    check(table.ndim == 2 and table.shape[1] in (16, 26), "Unrecognized pair ledger")
    check(0 < points <= 100, "Specify a percentage-point cutoff")
    if not len(table):
        return [], []
    missing = (
        table[:, 16:] if table.shape[1] == 26 else np.zeros((len(table), 10), np.int64)
    )
    x = _convert(table[:, 2:6], missing[:, :5])
    y = _convert(table[:, 6:10], missing[:, 5:])
    spans = changes(x, y)
    joint = np.minimum(x[:, :2, :2].sum((1, 2)), y[:, :2, :2].sum((1, 2)))
    left = np.minimum(x[:, 1, :2].sum(1), y[:, 1, :2].sum(1))
    right = np.minimum(x[:, :2, 1].sum(1), y[:, :2, 1].sum(1))
    reverse = changes(x.swapaxes(1, 2), y.swapaxes(1, 2))
    scores = []
    picks = []
    for event, source, support in (
        ("joint", spans, joint),
        ("within", spans, left),
        ("reverse", reverse, right),
        ("excess", spans, joint),
    ):
        risk = np.zeros(len(table), dtype=np.int8)
        for stage, info in enumerate(source.values(), 1):
            v = getattr(info, "within" if event == "reverse" else event)
            amount = np.maximum(v.low, -v.high)
            flag = (support >= 5) & (100 * amount + 1e-12 >= points)
            risk[(risk == 0) & flag] = stage
        # The tightest range is last. Include lower-support cases as
        # unresolved regardless of point estimate.
        idx = risk >= 2
        example = None
        if idx.any():
            k = int(np.flatnonzero(idx & (amount >= amount[idx].max() - 1e-14))[0])
            example = tuple(map(int, table[k, :2]))
            picks.append(k)
        low = support < 5
        below = (
            (~low) & (risk == 0) & (100 * np.maximum(v.high, -v.low) + 1e-12 < points)
        )
        unresolved = (~low) & (risk == 0) & ~below
        scores.append(
            dict(
                metric=event,
                points=points,
                total=len(table),
                sites=int((risk == 1).sum()),
                original=int((risk == 2).sum()),
                both=int((risk == 3).sum()),
                below=int(below.sum()),
                uncertain=int(unresolved.sum()),
                few=int(low.sum()),
                left=example[0] if example else None,
                right=example[1] if example else None,
            )
        )
    return scores, picks
