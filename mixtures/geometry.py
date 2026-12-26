"""Certificates against a common pair of fixed component distributions.

No ordering of time or dose is assumed. Each score maps one molecule to [0,1].
"""

from itertools import combinations
import numpy as np
from activation.extract import require

EPS = 1e-12
ORIENT = ((0, 1, 2), (1, 0, 2), (2, 0, 1))


def probabilities(h):
    h = np.asarray(h, float)
    require(
        h.ndim == 2
        and np.all(np.isfinite(h))
        and h.min() >= 0
        and (h.sum(1) > 0).all(),
        "Expected a nonempty histogram per sample",
    )
    return h / h.sum(axis=1, keepdims=True)


def histogram(p, a, b):
    """Return TV distance to a segment and an attaining bounded read score."""
    d = a - b
    u = p - a
    change = d != 0
    if change.any():
        roots = -u[change] / d[change]
        weights = np.abs(d[change])
        order = roots.argsort(kind="stable")
        cut = np.searchsorted(np.cumsum(weights[order]), weights.sum() / 2)
        t = np.clip(roots[order[cut]], 0, 1)
    else:
        t = 0.0
    residual = u + t * d
    ties = np.abs(residual) <= EPS
    # The minimum total variation is a sum of positive parts. At a tie
    # choose the subgradient giving equal endpoint margins if possible.
    f = (residual > EPS).astype(float)
    f[ties & (d == 0)] = 0.5
    low = f.copy()
    low[ties & (d < 0)] = 1.0
    high = f.copy()
    high[ties & (d > 0)] = 1.0
    start = low @ d
    width = (high - low) @ d
    if width > 0:
        f = low + np.clip(-start / width, 0, 1) * (high - low)
    else:
        f = low
    target = float(np.abs(residual).sum() / 2)
    require(abs(min(f @ u, f @ (p - b)) - target) < 1e-9, "TV witness mismatch")
    return target, f


def marginals(p, a, b):
    """Best bounded linear contrast using only the individual probabilities.

    The two gaps for a single signed bit are a point in the plane. A mixture
    of two such points suffices to reach the upper boundary of their hull.
    """
    u, v = p - a, p - b
    x, y = np.r_[u, -u], np.r_[v, -v]
    d = x - y
    single = np.minimum(x, y)
    best = int(np.argmax(single))
    score = float(single[best])
    w = np.zeros(len(d))
    if score > 0:
        w[best] = 1.0
    else:
        score = 0.0
    i = np.flatnonzero(d > 0)
    j = np.flatnonzero(d < 0)
    if len(i) and len(j):
        share = -d[j] / (d[i, None] - d[j])
        both = share * x[i, None] + (1 - share) * x[j]
        first, last = np.unravel_index(np.argmax(both), both.shape)
        if both[first, last] > score + EPS:
            score = float(both[first, last])
            f = share[first, last]
            w.fill(0)
            w[i[first]], w[j[last]] = f, 1 - f
    m = len(p)
    coef = w[:m] - w[m:]
    require(
        abs(min(coef @ u, coef @ v) - score) < 1e-9 and np.abs(coef).sum() <= 1 + EPS,
        "Site witness mismatch",
    )
    return score, coef


def triangle(x, linear=False):
    require(
        x.ndim == 2
        and x.shape[0] == 3
        and x.shape[1] > 0
        and np.all(np.isfinite(x))
        and x.min() >= -EPS
        and x.max() <= 1 + EPS,
        "Expected three bounded profiles",
    )
    if not linear:
        require(np.max(abs(x.sum(axis=1) - 1)) < EPS, "Expected probabilities")
    fit = marginals if linear else histogram
    v, w = zip(*(fit(x[j], x[a], x[b]) for j, a, b in ORIENT))
    return np.asarray(v), np.array(w)


def search(x, linear=False):
    """Enumerate triples from the supplied training series only."""
    require(len(x) >= 3, "Need at least three samples")
    best = None
    for key in combinations(range(len(x)), 3):
        values, w = triangle(x[list(key)], linear)
        if best is None or values.min() > best[1].min() + EPS:
            best = key, values, w
    return best


def margins(means):
    """Rows are samples, columns are frozen choices of a high-scoring sample."""
    require(means.shape == (3, 3), "Three samples and three scores required")
    return np.array([means[j, j] - means[i, j] for j, a, b in ORIENT for i in (a, b)])
