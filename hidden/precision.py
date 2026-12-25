"""Design limits, a two-null likelihood ratio bound, and a count sensitivity."""

from math import floor, lgamma, log, log1p
import numpy as np

from limits import contrast_lower, signed_lower, upper

DEPTHS = (64, 128, 192, 256, 320, 512, 832, 1024)


def feasibility(n, alpha):
    """Necessary conditions, allowing the most favorable counts at each site."""
    # No losses gives the largest possible lower bound for fixed agreement gains.
    need = next(
        (k for k in range(n + 1) if contrast_lower(n, k, 0, alpha) > 0.1), n + 1
    )
    # At fixed total discordance, the worst of the two directions is minimized
    # by splitting the changes as evenly as the integer counts allow.
    allow = max(
        (
            k
            for k in range(n + 1)
            if -contrast_lower(n, k // 2, k - k // 2, alpha) < 0.05
        ),
        default=-1,
    )
    return dict(
        min_gains=need,
        per_site_max=allow,
        impossible=int(allow < 0 or 2 * allow < need),
    )


def law(n, effect, margin=0.05):
    """Exact finite distributions of (gain count, loss count) at one endpoint.

    The planted effect is the total switch probability across the two sites.
    Under the two nulls we vary the split between gain and loss at ONE site.
    Its total switch rate stays fixed. The sign is chosen once per experiment.
    """
    if int(n) != n or not (n > 0 and 0 < margin < effect / 2 <= 0.25):
        raise ValueError("Invalid artificial effect or sample size")
    fac = np.array([lgamma(k + 1) for k in range(n + 1)])
    total, gain = np.tril_indices(n + 1)
    loss = total - gain
    p = effect / 4
    relative = margin / (2 * p)
    logmass = (
        fac[n]
        - fac[gain]
        - fac[loss]
        - fac[n - total]
        + total * log(p)
        + (n - total) * log1p(-2 * p)
    )
    plus = log1p(relative)
    minus = log1p(-relative)
    logratio = np.logaddexp(
        gain * plus + loss * minus, loss * plus + gain * minus
    ) - log(2)
    truth = np.exp(logmass)
    null = np.exp(logmass + logratio)
    if max(abs(truth.sum() - 1), abs(null.sum() - 1)) > 1e-10:
        raise ValueError("Probability mass lost")
    return truth / truth.sum(), null / null.sum(), logratio


def ceiling(n, effect, alpha):
    """Best possible power against a necessary mixture null, via a randomized cutoff."""
    if not (0 < alpha < 1):
        raise ValueError("Invalid level")
    truth, null, logratio = law(n, effect)
    order = np.argsort(logratio, kind="stable")
    cost = np.cumsum(null[order])
    j = int(np.searchsorted(cost, alpha))
    fraction = (alpha - (cost[j - 1] if j else 0)) / null[order[j]]
    return float(truth[order[:j]].sum() + fraction * truth[order[j]])


def design():
    for n in DEPTHS:
        for tests in (1, 790):
            alpha = 0.05 / tests
            yield dict(
                draws=n,
                tests=tests,
                alpha=alpha,
                **feasibility(n, alpha),
                ceiling_20=ceiling(n, 0.20, alpha),
                ceiling_40=ceiling(n, 0.40, alpha),
            )


def count_bound(limits):
    """Separate follow-up bound on how MANY edits could meet the joint condition."""
    undetermined = 0
    for r in limits:
        if r["count_pair_upper"] >= 0.1 and r["count_site_lower"] <= 0.05:
            undetermined += 1
    # At most 0.005 of the true positives are excluded in expectation. With
    # probability >=95%, at least 9/10 remain. Round conservatively at equality.
    return dict(
        edits=len(limits),
        retained=undetermined,
        upper=min(len(limits), floor(10 * undetermined / 9)),
    )


def count_inputs(bounds, site_delta):
    return dict(
        count_pair_upper=upper(bounds["bound_draws"], bounds["pair_max_gains"], 0.004),
        count_site_lower=max(0.0, signed_lower(site_delta, 0.001)),
    )
