"""Forecast columns built only from SMFNet predictions and readout coordinates."""

from dataclasses import dataclass
import numpy as np

from footprint_atlas import triples as tr
from footprint_atlas.core import check


@dataclass
class PairMap:
    pos: np.ndarray
    count: int
    rate: np.ndarray
    joint: np.ndarray
    corr: np.ndarray
    same: np.ndarray
    skew: np.ndarray
    shape: np.ndarray


def pair_map(pos, draws):
    """Cross-moments of correlation profiles around every site.

    Any two draw sets with the same counts at every pair yield the same map.
    Diagonal zeros keep each of the three focal positions out of skew and shape.
    """
    p = len(pos)
    check(
        p >= 3
        and draws.shape == (len(draws), p)
        and len(draws) > 0
        and np.isin(draws, (0, 1)).all(),
        "Need complete model draws",
    )
    check(np.all(np.diff(pos) > 0), "Coordinates must be strictly increasing")
    x = draws.astype(float)
    rate = x.sum(axis=0) / len(x)
    joint = (x.T @ x) / len(x)
    scale = np.sqrt(rate * (1 - rate))
    sd = np.outer(scale, scale)
    corr = np.divide(
        joint - np.outer(rate, rate), sd, out=np.zeros_like(sd), where=sd > 0
    )
    np.fill_diagonal(corr, 0)
    same = corr @ corr.T
    skew = np.zeros((p, p, p))
    shape = np.zeros_like(skew)
    weighted = corr * (1 - 2 * rate)
    for i in range(p):
        terms = corr[i] * corr[i + 1 :]
        shape[i, i + 1 :] = terms @ corr.T / max(1, p - 3)
        skew[i, i + 1 :] = terms @ weighted.T / max(1, p - 3)
    return PairMap(pos, len(draws), rate, joint, corr, same, skew, shape)


def columns(profile, idx, cells, law):
    """Keep the alternative predictors isolated from all lower order columns."""
    h = profile
    i, j, k = idx
    if not (np.all(i < j) and np.all(j < k)):
        raise ValueError("Expected increasing site indices")
    left = h.pos[j] - h.pos[i]
    right = h.pos[k] - h.pos[j]
    width = left + right
    size = len(i)
    d = {
        "log_left": np.log(left),
        "log_right": np.log(right),
        "log_span": np.log(width),
        "gap_small": np.log(np.minimum(left, right)),
        "gap_balance": left / width,
        "density": (k - i) / width,
        "span": width,
        "mean": np.full(size, h.rate.mean()),
        "sd": np.full(size, h.rate.std()),
        "window_size": np.full(size, len(h.pos)),
    }
    a, b, c = 2 * h.rate[idx] - 1
    for name, v, x in zip("abc", (a, b, c), idx, strict=True):
        d[name] = v
        d[name + "2"] = v * v
        d[name + "3"] = v**3
        d[name + "_rank"] = x / (len(h.pos) - 1)
    d.update(ab=a * b, ac=a * c, bc=b * c, abc=a * b * c)
    r = h.corr[i, j]
    s = h.corr[i, k]
    t = h.corr[j, k]
    pairp = {}
    for name, u, v, x, y, z, rho, gap, excluded in (
        ("ab", i, j, a, b, c, r, left, s * t),
        ("ac", i, k, a, c, b, s, width, r * t),
        ("bc", j, k, b, c, a, t, right, r * s),
    ):
        d["both_" + name] = h.joint[u, v]
        d["r_" + name] = rho
        d["r2_" + name] = rho**2
        d["r_other_" + name] = rho * z
        d["r_sum_" + name] = rho * (x + y)
        d["dist_" + name] = np.exp(-gap / 150)
        d["gap_mean_" + name] = np.log(gap) * (a + b + c)
        pairp["common_" + name] = (h.same[u, v] - excluded) / max(1, len(h.pos) - 3)
    d.update(
        rs=r * s,
        rt=r * t,
        st=s * t,
        rst=r * s * t,
        mid=b * r * t,
        first=a * r * s,
        last=c * s * t,
    )
    # Conditional moments, support width and smoothed null forecast are
    # determined by just the three pairs. Verify on different pair-equivalent rows.
    null = cells.astype(float)
    null[:, tr.ODD] -= cells[:, 7, None]
    null[:, tr.EVEN] += cells[:, 7, None]
    null[:, tr.ODD] += law.mean[:, None]
    null[:, tr.EVEN] -= law.mean[:, None]
    d.update(
        support=law.upper - law.lower,
        mean111=law.mean / h.count,
        null_var=law.variance / h.count,
        null_p=tr.probability(np.maximum(null, 0)),
    )
    for name, x in zip("abc", idx, strict=True):
        pairp["avg_" + name] = h.corr.mean(axis=1)[x]
        pairp["rms_" + name] = np.sqrt(h.same[x, x] / len(h.pos))
        pairp["other_" + name] = (h.corr @ (1 - 2 * h.rate))[x] / len(h.pos)
    pairp["shape"] = h.shape[i, j, k]
    pairp["skew"] = h.skew[i, j, k]
    pairp["shape_mean"] = pairp["shape"] * (a + b + c)
    raw = tr.probability(cells)
    out = np.column_stack([*d.values(), *pairp.values(), law.score, raw])
    limit = len(d) + len(pairp)
    local = np.arange(len(d))
    full = np.arange(limit)
    models = dict(
        local=local,
        local_score=np.r_[local, limit],
        pairs=full,
        score=np.r_[full, limit],
        smooth=np.r_[full, limit + 1],
    )
    names = (*d, *pairp, "conditional", "smoothed")
    check(np.isfinite(out).all(), "Invalid triple feature")
    return out, names, models
