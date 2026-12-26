"""Compare a forecast of overlap counts with other forecasts at fixed margins."""

from functools import lru_cache
from math import exp, fsum, log, isfinite

from pathlib import Path

if Path(__file__).with_name("_engine").is_dir():
    from ._engine.replication.conditional import margins, weights
else:
    from replication.conditional import margins, weights

LN2 = log(2)


def log_odds(table, correction=0.0):
    if (
        len(table) != 4
        or not isfinite(correction)
        or correction < 0
        or any(not isfinite(t) or t < 0 or t + correction <= 0 for t in table)
    ):
        raise ValueError("Need a positive four-cell table or a positive correction")
    return fsum(
        log(x + correction) * s for x, s in zip(table, (1, -1, -1, 1), strict=True)
    )


@lru_cache(maxsize=8192)
def base(n, x, y):
    if not (0 <= min(x, y) <= max(x, y) <= n) or not all(
        type(k) is int for k in (n, x, y)
    ):
        raise ValueError("Expected integer totals between zero and n")
    lo, hi = max(0, x + y - n), min(x, y)
    return lo, tuple(log(weights(n, x, y, k)) for k in range(lo, hi + 1))


def law(coef, t):
    """Log probabilities on the support from base, centered to avoid overflow."""
    if not isfinite(t) or not coef:
        raise ValueError("Invalid log odds or support")
    raw = [v + i * t for i, v in enumerate(coef)]
    high = max(raw)
    z = log(fsum(exp(v - high) for v in raw))
    return [v - high - z for v in raw]


def evaluate(target, matching, other):
    """Score matching, other, a shared log odds and independence on one table."""
    n, x, y = margins(target)
    lo, coef = base(n, x, y)
    index = target[3] - lo
    match = law(coef, matching)
    truth = [exp(v) for v in match]
    odds = [
        ("matching", matching),
        ("other", other),
        ("shared", 0.5 * (matching + other)),
        ("independent", 0.0),
    ]
    stats = dict(n=n, variable=int(len(match) > 1), defined=int(x > 0))
    for label, t in odds:
        lg = match if label == "matching" else law(coef, t)
        prob = truth if label == "matching" else [exp(v) for v in lg]
        expected = fsum(i * v for i, v in enumerate(prob))
        stats["bits_" + label] = lg[index] / LN2
        stats["error_" + label] = 100 * abs(expected - index) / x if x else None
        if label != "matching":
            stats["gain_" + label] = (match[index] - lg[index]) / LN2
            stats["kl_" + label] = (
                fsum(p * (a - b) for p, a, b in zip(truth, match, lg, strict=True))
                / LN2
            )
            if label == "other":
                stats["optimal"] = 0.5 + 0.25 * fsum(
                    abs(a - b) for a, b in zip(truth, prob, strict=True)
                )
    return stats
