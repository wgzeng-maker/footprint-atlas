"""Conservative intervals over both partial calls and hypothetical sampling error."""

from scipy.special import betaincinv
import numpy as np

from patches.tables import require


def exact(lower_success, lower_n, upper_success, upper_n, alpha):
    """Envelope of two-sided Clopper-Pearson intervals over admissible counts."""
    a, b, c, d = np.broadcast_arrays(lower_success, lower_n, upper_success, upper_n)
    require(
        0 < alpha < 1
        and all(z.dtype.kind in "iu" for z in (a, b, c, d))
        and np.all((a >= 0) & (b >= a) & (c >= a) & (d >= c) & (d - c <= b - a)),
        "Invalid limiting counts",
    )
    # No evidence if a denominator can be zero. The caller also checks
    # membership of the conditioning group before inferring a direction.
    lo = betaincinv(np.maximum(1, a), b - a + 1, alpha / 2)
    hi = betaincinv(c + 1, np.maximum(1, d - c), 1 - alpha / 2)
    return np.where(a == 0, 0.0, lo), np.where(c == d, 1.0, hi)


def envelope(h, kind, alpha):
    h = np.asarray(h, dtype=np.int64)
    require(h.shape[-2:] == (3, 3) and (h >= 0).all(), "Need 3 by 3 tables")
    positive = h[..., 1, 1]
    possible = h[..., 1:, 1:].sum(axis=(-1, -2))
    if kind == "joint":
        n = h.sum(axis=(-1, -2))
        return exact(positive, n, possible, n, alpha)
    require(kind == "within", "Invalid measurement")
    guaranteed = h[..., 1, :].sum(-1)
    lo, hi = exact(
        positive,
        guaranteed + h[..., 2, 0] + h[..., 2, 2],
        possible,
        possible + h[..., 1, 0],
        alpha,
    )
    return np.where(guaranteed > 0, lo, 0.0), np.where(guaranteed > 0, hi, 1.0)


def difference(x, y, alpha):
    result = {}
    for kind in ("joint", "within"):
        a, b = envelope(x, kind, alpha)
        c, d = envelope(y, kind, alpha)
        result[f"{kind}_sample_low"] = c - b
        result[f"{kind}_sample_high"] = d - a
    return result
