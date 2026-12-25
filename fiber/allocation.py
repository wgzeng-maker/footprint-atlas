"""Condition on which positions disagree and how many calls belong to each row.

A weight vector gives the log odds of placing each protection on row 0.
All calculations use the measured masks. No assumption of independent
experimental calls is used in constructing or comparing these forecasts.
"""

from math import comb, log

import numpy as np

from sources import require


def allocation(y, log_odds):
    """Return log scores and KL of forecast 0 relative to forecast 1.

    The coefficient of u^k in prod_j (1 + u exp(w_j)) normalizes all
    allocations of k marks. Propagate the derivative of its log along
    the contrast w0-w1 to obtain E0[sum_j y_j(w0_j-w1_j)] exactly.
    """
    y = np.asarray(y)
    w = np.asarray(log_odds, dtype=float)
    require(y.ndim == 1 and np.isin(y, [0, 1]).all(), "Binary assignment required")
    require(
        w.ndim == 2 and len(w) >= 2 and w.shape[1] == len(y) and np.isfinite(w).all(),
        "Need at least two finite forecasts",
    )
    m = len(y)
    k = int(y.sum())
    if k == 0 or k == m:
        return np.zeros(len(w)), 0.0
    if 2 * k > m:
        y = 1 - y
        w = -w
        k = m - k
    # Any per-row intercept cancels at fixed row totals.
    w = w - w.mean(axis=1, keepdims=True)
    z = np.full((len(w), k + 1), -np.inf)
    z[:, 0] = 0
    slope = np.zeros(k + 1)
    for j, column in enumerate(w.T):
        stop = min(j + 1, k)
        old = z[:, 1 : stop + 1]
        take = z[:, :stop] + column[:, None]
        both = np.logaddexp(old, take)
        p = np.exp(take[0] - both[0])
        slope[1 : stop + 1] += p * (
            slope[:stop] + (column[0] - column[1]) - slope[1 : stop + 1]
        )
        old[:] = both
    actual = w @ y.astype(float) - z[:, k]
    kl = slope[k] - (z[0, k] - z[1, k])
    require(
        actual.max() <= 1e-8 and kl >= -1e-8, "Bad normalized probability or divergence"
    )
    return actual, max(0.0, kl)


def compare_rows(a, b, first, second, allowed):
    """Use both readouts at a shared coordinate or neither. Score one mask."""
    ok = allowed & (a >= 0) & (b >= 0) & (a != b)
    y = a[ok]
    log_odds = first[:, ok] - second[:, ok]
    scores, kl = allocation(y, log_odds)
    uniform = -log(comb(len(y), int(y.sum())))
    return np.r_[scores, uniform, kl, len(y), int(uniform < 0)]


def profile(calls, version, logits, eligible):
    """Single-position assignment using all discordant cross-version pairs.

    Conditional on exactly one protection at a given site, the log odds
    of its being on the reference read are logit(ref)-logit(alt).
    Inclusion of the same molecule in many comparisons is handled by
    reporting one summary per locus.
    """
    protected = []
    accessible = []
    for v in (0, 1):
        c = calls[version == v]
        protected.append(np.sum(c == 1, axis=0))
        accessible.append(np.sum(c == 0, axis=0))
    left = (protected[0] * accessible[1])[eligible]
    right = (protected[1] * accessible[0])[eligible]
    n = int((left + right).sum())
    require(n > 0, "No discordant cross-version comparisons")
    delta = (logits[0] - logits[1])[eligible]
    predictions = np.stack(
        [delta, np.full_like(delta, delta.mean()), np.zeros_like(delta)]
    )
    log_left = -np.logaddexp(0, -predictions)
    log_right = -np.logaddexp(0, predictions)
    score = (log_left @ left + log_right @ right) / n
    q = np.exp(log_left[0])
    kl = ((left + right) @ (q * log_left[0] + (1 - q) * log_right[0] + log(2))) / n
    return {
        "discordances": n,
        "site_gain": score[0] - score[2],
        "site_vs_constant": score[0] - score[1],
        "site_kl": kl,
    }
