"""Nested classifiers for aggregate, complete protection patterns."""

from functools import lru_cache
import numpy as np
from scipy.special import expit

from .source import require, LABELS, DOSES

LOG2 = np.log(2.0)
PENALTY = 0.001


@lru_cache(maxsize=4)
def basis(n):
    """Columns span any count function, then site, local and distant products.

    Removing the per-row mean across sites prevents adding the linear count
    effect twice. The sum of all pair products is a count function too.
    """
    codes = np.arange(1 << n)
    bits = (codes[:, None] >> np.arange(n - 1, -1, -1)) & 1
    total = bits.sum(axis=1)
    signs = 2.0 * bits - 1
    count = np.eye(n + 1)[total]
    main = (signs - signs.mean(axis=1, keepdims=True)) / np.sqrt(n)
    i, j = np.triu_indices(n, 1)
    products = signs[:, i] * signs[:, j]
    average = products.mean(axis=1, keepdims=True)
    base = np.column_stack((count, main))
    out = dict(count=count, baseline=base)
    if n > 2 and n % 2 == 0:
        local = (i % 2 == 0) & (j == i + 1)
        within = (products[:, local] - average) / np.sqrt(local.sum())
        other = products[:, ~local]
        centered = other - other.mean(axis=1, keepdims=True)
        base = out["local"] = np.column_stack([base, within])
    else:
        centered = products - average
    out["full"] = np.column_stack([base, centered / np.sqrt(centered.shape[1])])
    for x in (bits, *out.values()):
        x.flags.writeable = False
    return bits, out


def distributions(data, mode, region, dose, rep, label):
    _, hist = data[mode, region, dose, rep, label]
    return hist / hist.sum()


def split(data, mode, region, rep, on, off):
    """One test replicate. Exclude all its doses and both test dose levels."""
    doses = [d for d in DOSES if d not in (on, off)]
    train = np.array(
        [
            np.mean(
                [distributions(data, mode, region, d, 3 - rep, label) for d in doses],
                axis=0,
            )
            for label in LABELS
        ]
    )
    test = np.array(
        [
            distributions(data, mode, region, d, rep, label)
            for label, d in zip(LABELS, (off, on), strict=True)
        ]
    )
    require(np.allclose(np.vstack([train, test]).sum(axis=1), 1), "Class weights")
    return train, test


def solve(design, w, observed, initial, regularizer):
    """Damped Newton solution, stopping on the moment equations themselves."""
    v = initial.copy()

    def objective(u):
        z = design @ u
        return w @ np.logaddexp(0, z) - observed @ z + 0.5 * regularizer @ (u * u)

    for _ in range(80):
        p = expit(design @ v)
        gradient = design.T @ (w * p - observed) + regularizer * v
        if np.max(abs(gradient)) < 2e-12:
            return v
        hessian = (design.T * (w * p * (1 - p))) @ design
        hessian[np.diag_indices_from(hessian)] += regularizer
        if regularizer.any():
            step = np.linalg.solve(hessian, gradient)
        else:
            step = np.linalg.lstsq(hessian, gradient, rcond=1e-12)[0]
        cost = objective(v)
        scale = 1.0
        while (
            objective(v - scale * step)
            > cost - 1e-4 * scale * (gradient @ step) + 1e-14
        ):
            scale *= 0.5
            require(scale > 1e-10, "Newton step did not decrease loss")
        v -= scale * step
    raise ValueError("Moment equations did not converge")


def logistic(x, train, penalty=PENALTY):
    """Balanced mean negative log likelihood with a free intercept."""
    w = train.mean(axis=0)
    keep = w > 0
    matrix = np.column_stack([np.ones(keep.sum()), x[keep]])
    reg = np.full(matrix.shape[1], penalty, dtype=float)
    reg[0] = 0
    beta = solve(matrix, w[keep], train[1, keep] / 2, np.zeros_like(reg), reg)
    return beta[0] + x @ beta[1:]


def auc(z, test):
    """Mass-weighted rank probability. Give half credit to tied logits."""
    _, group = np.unique(np.round(z, 10), return_inverse=True)
    a, b = (np.bincount(group, weights=v) for v in test)
    return float(b @ (np.cumsum(a) - a / 2))


def loss(z, test):
    return float((test.mean(axis=0) @ np.logaddexp(0, z) - test[1] @ z / 2) / LOG2)


def allocation(bits, test):
    """Maximum conditional entropy null on held pooled patterns.

    Keep each class's histogram of total protection and each position's
    frequency. Use it only to decompose scores, never to train a predictor.
    """
    n = bits.shape[1]
    total = bits.sum(axis=1)
    off, on = (np.bincount(total, weights=a, minlength=n + 1) for a in test)
    pool = test.sum(axis=0)
    # Strata entirely in one class force that class. Zero mass is irrelevant.
    use = (pool > 0) & (off[total] > 0) & (on[total] > 0)
    target = test[1].copy()
    if use.any():
        observed = test[1, use]
        w = pool[use]
        cols = np.flatnonzero((off > 0) & (on > 0))
        indicators = (total[use, None] == cols[None, :]).astype(float)
        # The last site is implicit given the count and all other sites.
        design = np.column_stack([indicators, bits[use, :-1]])
        v = np.r_[np.log(on[cols] / off[cols]), np.zeros(n - 1)]

        v = solve(design, w, observed, v, np.zeros_like(v))
        target[use] = w * expit(design @ v)
    delta = test[1] - target
    error = max(
        np.max(abs(delta @ bits)), np.max(abs(np.bincount(total, weights=delta)))
    )
    require(error < 1e-8, "Allocation did not match marginal totals")
    return np.array([pool - target, target]), error
