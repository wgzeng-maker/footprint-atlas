"""One-sided binomial limits and conservative paired contrasts, with no SciPy runtime."""

from functools import lru_cache
from math import exp, expm1, lgamma, log, log1p

import numpy as np


@lru_cache(maxsize=4096)
def upper(n, k, alpha):
    """Clopper–Pearson upper limit. Invert the lower binomial tail at alpha."""
    if int(n) != n or int(k) != k or not (0 <= k <= n and n >= 1 and 0 < alpha < 0.5):
        raise ValueError("Invalid counts or error probability")
    n, k = int(n), int(k)
    if k == n:
        return 1.0
    if k == 0:
        return -expm1(log(alpha) / n)
    c = lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)
    lo, hi = k / n, 1.0
    for _ in range(55):
        p = (lo + hi) / 2
        if p >= hi or p <= lo:
            break
        term = exp(c + k * log(p) + (n - k) * log1p(-p))
        cdf = term
        odds = (1 - p) / p
        # All ratios are below one on this branch, including for a remote tail.
        for j in range(k, 0, -1):
            term *= odds * j / (n - j + 1)
            cdf += term
            if term < 1e-17 * cdf or cdf > alpha:
                break
        if cdf > alpha:
            lo = p
        else:
            hi = p
    return hi


def lower(n, k, alpha):
    return 1 - upper(n, n - k, alpha)


def contrast_lower(n, gains, losses, alpha):
    """Lower bound on P(gain) minus P(loss). Dependence between cells is allowed."""
    if gains + losses > n:
        raise ValueError("Disjoint outcomes required")
    return lower(n, gains, alpha / 2) - upper(n, losses, alpha / 2)


def signed_lower(d, alpha):
    return contrast_lower(len(d), int((d > 0).sum()), int((d < 0).sum()), alpha)


def profile_upper(delta, alpha):
    """Test equivalence by intersection of one-sided tests, one boundary at a time.

    This is a bound on the maximum, not a collection of simultaneous site intervals.
    """
    if delta.ndim != 2 or not delta.shape[1]:
        raise ValueError("Need at least one site")
    plus, minus = (delta > 0).sum(0), (delta < 0).sum(0)
    return max(
        -contrast_lower(len(delta), int(min(g, loss)), int(max(g, loss)), alpha)
        for g, loss in zip(plus, minus, strict=True)
    )


def assessment(x, y, a, b, sign, alpha):
    """For one pilot-selected pair. All inputs are evaluation draws only."""
    u = x[:, a] * 2 + x[:, b]
    v = y[:, a] * 2 + y[:, b]
    agree = sign * (np.isin(v, (0, 3)).astype(int) - np.isin(u, (0, 3)))
    lo = signed_lower(agree, alpha)
    high = profile_upper(y.astype(int) - x, alpha)
    cells = min(
        signed_lower(sign * d * ((v == j).astype(int) - (u == j)), alpha)
        for j, d in enumerate((1, -1, -1, 1))
    )
    return dict(
        agreement_lower=lo,
        profile_upper=high,
        cell_lower=cells,
        certified=int(lo > 0.10 and high < 0.05 and cells > 0),
    )


def envelope(x, y, maximum_gains, site_delta, tests):
    """Three simultaneous statements per edit. The site is fixed by a separate pilot."""
    alpha = 0.05 / (3 * tests)
    n = len(x)
    changes = (x != y).any(axis=1)
    vector = int(changes.sum())
    if n % 16 or not 0 <= maximum_gains <= vector:
        raise ValueError("Expected aligned blocks and admissible gains")
    any_hi = upper(n, vector, alpha)
    pair_hi = upper(n, maximum_gains, alpha)
    site_lo = max(0.0, signed_lower(site_delta, alpha))
    # Separate sensitivity if blocks alone can be treated as independent.
    block_hi = upper(n // 16, int(changes.reshape(-1, 16).any(1).sum()), alpha)
    return dict(
        bound_draws=n,
        any_different=vector,
        any_upper=any_hi,
        block_upper=block_hi,
        pair_max_gains=maximum_gains,
        pair_upper=pair_hi,
        site_lower=site_lo,
        excluded_by_pair=int(pair_hi < 0.10),
        excluded_by_site=int(site_lo > 0.05),
        excluded=int(pair_hi < 0.1 or site_lo > 0.05),
    )
