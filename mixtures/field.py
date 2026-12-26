"""Reconstruct binding counts at a known mean with a common activity shift."""

import numpy as np
from scipy.optimize import minimize, brentq
from scipy.special import logsumexp, softmax
from activation.extract import require
from .alternate import by_count, count_map
from .select import bits


def smooth(h):
    """Half a count per bin, then equal weight per sample."""
    a = np.asarray(h, dtype=float)
    require(
        a.ndim in (1, 2)
        and np.all(np.isfinite(a))
        and (a >= 0).all()
        and (a.sum(axis=-1) > 0).all(),
        "Counts",
    )
    return (a + 0.5) / (a.sum(axis=-1, keepdims=True) + 0.5 * a.shape[-1])


def fit(y):
    """Fit reference log weights and one free activity per sample.

    The two affine degrees of freedom in the log weights are unidentifiable.
    Assign zero to log weights at K=0 and K=1. In that representation theta
    equals the log odds of one bound site versus none.
    """
    y = np.asarray(y, float)
    require(
        y.ndim == 2
        and len(y) > 0
        and y.shape[1] >= 2
        and (y > 0).all()
        and np.max(abs(y.sum(1) - 1)) < 1e-10,
        "Expected positive training probabilities",
    )
    k = np.arange(y.shape[1])
    j = len(k) - 2

    def loss(x):
        scores = np.r_[0.0, 0.0, x[:j]] + x[j:, None] * k
        logp = scores - logsumexp(scores, axis=1, keepdims=True)
        error = np.exp(logp) - y
        grad = np.r_[error.sum(0)[2:], error @ k]
        return float(-(y * logp).sum()), grad

    result = minimize(
        loss,
        np.zeros(j + len(y)),
        method="BFGS",
        jac=True,
        options={"gtol": 1e-10, "maxiter": 1500},
    )
    residue = float(abs(result.jac).max())
    require(
        residue < 2e-7 and np.isfinite(result.fun),
        "Stationarity error in activity model",
    )
    return np.r_[0.0, 0.0, result.x[:j]], result.x[j:], residue


def tilt(logweights, target):
    """Match a requested count mean. The derivative of this mean is Var(K)."""
    w = np.asarray(logweights, float)
    require(
        w.ndim == 1
        and len(w) > 1
        and np.isfinite(w).all()
        and np.isfinite(target)
        and 0 <= target <= len(w) - 1,
        "Mean or log weights",
    )
    if target in (0, len(w) - 1):
        return np.eye(len(w))[int(target)]
    k = np.arange(len(w))
    bound = float(100 + np.ptp(w))
    theta = brentq(lambda a: softmax(w + a * k) @ k - target, -bound, bound, xtol=1e-13)
    p = softmax(w + theta * k)
    require(abs(p @ k - target) < 1e-9, "Could not match target mean")
    return p


def interpolate(dose, target):
    """Use unsmoothed means as knots. Correct the tiny smoothing shift."""
    k = np.arange(dose.shape[1])
    means = (dose @ k) / dose.sum(1)
    p = smooth(dose)
    order = np.argsort(means, kind="stable")
    where = np.searchsorted(means[order], target)
    if where in (0, len(order)):
        i = j = order[0 if where == 0 else -1]
        f = 0.0
    else:
        i, j = order[where - 1], order[where]
        f = (target - means[i]) / (means[j] - means[i])
    base = (1 - f) * p[i] + f * p[j]
    return tilt(np.log(base), target), float(means.min()), float(means.max())


def evaluate(p, q):
    """TV and held negative log likelihood in bits per molecule."""
    valid = p > 0
    require(
        (q[valid] > 0).all()
        and abs(q.sum() - 1) < 1e-10
        and abs(p.sum() - 1) < 1e-10
        and (q >= 0).all()
        and (p >= 0).all(),
        "Distribution support",
    )
    return float(abs(p - q).sum() / 2), float(-p[valid] @ np.log2(q[valid]))


def condition(h, training, strength=1.0):
    """Score where the occupied sites lie given the measured count on each read."""
    require(
        strength > 0
        and h.ndim == 1
        and h.shape == training.shape
        and (h >= 0).all()
        and (training >= 0).all()
        and h.sum() > 0,
        "Conditional inputs",
    )
    n = int(h.size).bit_length() - 1
    groups = count_map(n)
    observed = h / h.sum()
    a = by_count(observed)
    b = by_count(training)
    z = bits(n)
    neighbors = (z[:, 1:] * z[:, :-1]).sum(1)
    pseudo = strength / np.bincount(groups)[groups]
    conditional = (training + pseudo) / (b[groups] + strength)
    q = conditional * a[groups]
    require(np.max(abs(by_count(q) - a)) < 1e-10, "Count mass changed")
    return dict(
        bits=float(-observed @ np.log2(conditional)),
        unsupported=float(a[b == 0].sum()),
        tv=float(np.abs(q - observed).sum() / 2),
        adjacent=float(q @ neighbors),
        residual=float((observed - q) @ neighbors),
        abs_error=float(abs((observed - q) @ neighbors)),
    )
