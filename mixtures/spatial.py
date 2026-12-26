"""Conditional maximum entropy fits over the possible layouts at each count."""

from functools import lru_cache
from itertools import combinations
import numpy as np
from activation.extract import require
from .alternate import count_map
from .select import bits

FEATURES = ("sites", "neighbors", "pairs")


@lru_cache(maxsize=4)
def structure(n):
    z = bits(n)
    groups = count_map(n)
    member = np.eye(n + 1)[groups]
    pairs = np.column_stack([z[:, i] * z[:, j] for i, j in combinations(range(n), 2)])
    adjacent = (z[:, 1:] * z[:, :-1]).sum(1)
    design = dict(
        sites=z,
        neighbors=np.column_stack([z, adjacent]),
        pairs=np.column_stack([z, pairs]),
    )
    return member, design, adjacent


def evaluate(b, x, groups, member, h, nk, penalty, derivatives=True):
    """Regularized conditional loss in nats. The data fix every count total."""
    logits = x @ b
    peak = np.full(len(nk), -np.inf)
    np.maximum.at(peak, groups, logits)
    scores = logits - peak[groups]
    logq = scores - np.log(np.bincount(groups, weights=np.exp(scores)))[groups]
    objective = float(-h @ logq + penalty * (b @ b) / 2)
    if not derivatives:
        return objective
    q = np.exp(logq)
    p = nk[groups] * q
    means = member.T @ (q[:, None] * x)
    residuals = x - means[groups]
    grad = x.T @ (p - h) + penalty * b
    hess = residuals.T @ (p[:, None] * residuals) + penalty * np.eye(len(b))
    return objective, grad, hess, logq


def fit(h, model="sites", penalty=1.0):
    """One set of coefficients across K. Positive penalty fixes all gauges."""
    h = np.asarray(h, dtype=float)
    require(
        h.ndim == 1
        and h.size >= 4
        and (h >= 0).all()
        and np.isfinite(h).all()
        and h.sum() > 0
        and penalty > 0
        and model in FEATURES,
        "Conditional fit",
    )
    n = int(h.size).bit_length() - 1
    require(1 << n == h.size, "All binary layouts required")
    groups = count_map(n)
    member, design, _ = structure(n)
    return fit_grouped(h, design[model], groups, member, penalty)


def fit_grouped(h, x, groups, member, penalty):
    """Use the same solver when grouping by both occupancy and an exclusion mask."""
    require(
        len(h) == len(groups) == len(x) == member.shape[0]
        and h.sum() > 0
        and h.min() >= 0
        and penalty > 0,
        "Design dimensions or totals",
    )
    nk = h @ member
    args = x, groups, member, h, nk, penalty
    beta = np.zeros(x.shape[1])
    for step in range(80):
        loss, grad, hess, logq = evaluate(beta, *args)
        error = float(abs(grad).max())
        if error < 1e-7 or error / h.sum() < 1e-10:
            break
        direction = np.linalg.solve(hess, grad)
        scale = 1.0
        while scale > 1e-9:
            new = beta - scale * direction
            cost = evaluate(new, *args, derivatives=False)
            if cost <= loss - 0.0001 * scale * (grad @ direction) + 1e-10:
                beta = new
                break
            scale *= 0.5
        else:
            raise ArithmeticError("Conditional fit line search failed")
    else:
        raise ArithmeticError("Conditional fit did not converge")
    require(np.max(abs(np.exp(logq) @ member - 1)) < 1e-10, "Conditional normalization")
    return logq / np.log(2), beta, error


def references(h, scale):
    """The scale changes the regularizer or the pseudocount for a histogram."""
    n = int(h.size).bit_length() - 1
    g = count_map(n)
    size = np.bincount(g)[g]
    freq = np.bincount(g, weights=h)[g]
    logs = {
        "uniform": -np.log2(size),
        "empirical": np.log2((h + scale / size) / (freq + scale)),
    }
    error = 0.0
    for model in FEATURES:
        logs[model], _, residue = fit(h, model, scale)
        error = max(residue, error)
    return logs, error


def position_score(h, trained):
    """Conditional cross entropy in bits for each method at a known K."""
    logs, err = trained
    p = h / h.sum()
    out = {k: float(-p @ q) for k, q in logs.items()}
    out.update(
        position_gain=out["uniform"] - out["sites"],
        neighbor_gain=out["sites"] - out["neighbors"],
        pair_gain=out["neighbors"] - out["pairs"],
        histogram_gain=out["pairs"] - out["empirical"],
    )
    return out


def tendency(n):
    """Linear [0,1] scale within each K, with a separate informative flag."""
    k = np.arange(n + 1)
    lo = np.maximum(0, 2 * k - n - 1)
    hi = np.maximum(0, k - 1)
    groups = count_map(n)
    _, _, adjacent = structure(n)
    valid = hi > lo
    score = (adjacent - lo[groups]) / np.maximum(hi - lo, 1)[groups]
    require(score.min() >= 0 and score.max() <= 1, "Neighbor rescaling")
    return valid, score


def standardize(data, min_reads=50):
    """Match count strata over the named samples, retaining common support."""
    h = np.array(list(data.values()), float)
    require(
        h.ndim == 2
        and len(h) >= 2
        and (h >= 0).all()
        and (h.sum(1) > 0).all()
        and min_reads >= 1,
        "Standardization inputs",
    )
    n = int(h.shape[1]).bit_length() - 1
    member, _, _ = structure(n)
    valid, score = tendency(n)
    totals = h @ member
    masses = totals / h.sum(1, keepdims=True)
    within = ((h * score) @ member) / np.maximum(totals, 1)
    keep = valid & (totals.min(0) >= min_reads)
    mass = masses.min(0) * keep
    w = mass.sum()
    rows = {}
    for j, key in enumerate(data):
        rows[key] = dict(
            informative=float(masses[j, valid].sum()),
            overlap=float(w),
            score=float(within[j] @ mass / w) if w > 0 else None,
            strata=int(keep.sum()),
        )
    return rows
