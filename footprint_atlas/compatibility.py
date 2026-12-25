"""Exact comparison of four mutually exclusive labels with unresolved calls."""

import numpy as np
from .core import LABELS, check

MASKS = tuple(range(1, 16))
SINGLE = tuple(1 << i for i in range(4))


def names(bits):
    return "|".join(v for mask, v in zip(SINGLE, LABELS, strict=True) if mask & bits)


def histogram(allowed):
    """Count rows by exact choice set. The 0th element must be zero."""
    check(
        allowed.ndim == 2 and len(allowed) == 4 and allowed.dtype == bool,
        "Need four boolean membership masks",
    )
    values = np.bincount(np.array(SINGLE) @ allowed.astype(int), minlength=16)
    check(values[0] == 0, "A row has no possible group")
    return values.tolist()


def can_enter(hist, group):
    return sum(hist[k] for k in MASKS if k & group)


def forced_in(hist, group):
    return sum(hist[k] for k in MASKS if (k & group) == k)


def gap(predicted, observed):
    """Minimum TV between two assignment polytopes, allowing fractional membership.

    Cut the flow network at a set S of labels. Rows with all choices in S
    must send mass there. Only rows with any choice in S can receive it.
    The maximum supply deficit equals the unmatched mass by max flow/min cut.
    """
    for counts in (predicted, observed):
        check(
            len(counts) == 16
            and not counts[0]
            and sum(counts) > 0
            and all(type(n) is int and n >= 0 for n in counts),
            "Invalid label histogram",
        )
    a, b = sum(predicted), sum(observed)
    cross = {s: forced_in(predicted, s) * b - can_enter(observed, s) * a for s in MASKS}
    best = max(MASKS, key=lambda s: (cross[s], -s.bit_count(), -s))
    single = max(0, max(cross[s] for s in MASKS if s.bit_count() in (1, 3)))
    return dict(
        numerator=cross[best],
        denominator=a * b,
        distance=cross[best] / (a * b),
        single=single / (a * b),
        witness=names(best) if cross[best] else "",
        minimum_predicted=forced_in(predicted, best) if cross[best] else None,
        maximum_observed=can_enter(observed, best) if cross[best] else None,
    )


def limits(alternative, original):
    """Exact interval for TV when labels are partially observed.

    Minimum uses fractional allocations. Maximum puts every optional row on
    the favored side of one cut. It can be attained without splitting a row.
    """
    out = gap(alternative, original)
    n, m = sum(alternative), sum(original)
    high = max(
        can_enter(alternative, s) * m - forced_in(original, s) * n for s in MASKS
    )
    check(0 <= out["numerator"] <= high <= n * m, "Invalid group comparison limits")

    # The high-left set is HL or HH, high-right is LH or HH. Ask how
    # much difference remains if the two labels are no longer paired.
    def one_side(s):
        return max(
            0,
            forced_in(alternative, s) * m - can_enter(original, s) * n,
            forced_in(original, s) * n - can_enter(alternative, s) * m,
        )

    left, right = one_side(4 | 8), one_side(2 | 8)
    separate = max(left, right)
    check(separate <= out["numerator"], "Coarsening increased the required difference")
    return dict(
        low=out["distance"],
        high=high / (n * m),
        numerator=out["numerator"],
        denominator=n * m,
        high_numerator=high,
        witness=out["witness"],
        flanks=dict(
            left=left / (n * m),
            right=right / (n * m),
            gain=(out["numerator"] - separate) / (n * m),
            crosses=10 * separate < n * m <= 10 * out["numerator"],
        ),
    )


def projected_counts(predicted, measured, left, right, threshold):
    """Enumerate all predicted rows crossed with all empirical call masks.

    Only the presence of a mark is used from the measured rows. Matrix
    products count known protected calls for every mask without constructing
    an artificial reads-by-draws-by-positions cube.
    """
    check(
        left.any()
        and right.any()
        and not (left & right).any()
        and len(measured)
        and len(predicted),
        "Need two distinct flanks and two nonempty samples",
    )
    check(
        np.isin(predicted[:, left | right], [0, 1]).all(),
        "Need complete predicted flanks",
    )
    totals = np.zeros(16, dtype=np.int64)
    for i in range(0, len(measured), 512):
        calls = measured[i : i + 512]
        options = []
        for flank in (left, right):
            present = (calls[:, flank] >= 0).astype(float)
            known = predicted[:, flank].astype(float) @ present.T
            n = int(flank.sum())
            unknown = n - present.sum(1)
            options.append(
                (100 * known < threshold * n, 100 * (known + unknown) >= threshold * n)
            )
        masks = sum(
            k * (options[0][j // 2] & options[1][j % 2]) for j, k in enumerate(SINGLE)
        )
        totals += np.bincount(masks.ravel(), minlength=16)
    check(
        not totals[0] and totals.sum() == len(predicted) * len(measured),
        "Missing projections",
    )
    return totals.tolist()
