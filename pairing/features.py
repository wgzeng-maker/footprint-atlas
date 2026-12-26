"""Measured two-read outcomes and predictors made only from simulated calls."""

from dataclasses import dataclass
import numpy as np
from footprint_atlas.core import check

MINIMUM = 20
CUT = 50
METHODS = ("distance", "profile", "paired", "controls", "combined")


@dataclass
class Counts:
    reads: np.ndarray
    same: np.ndarray
    split: np.ndarray

    @property
    def total(self):
        return self.same + self.split

    @property
    def use(self):
        return (self.reads >= MINIMUM) & (self.total > 0)

    @property
    def target(self):
        return self.same / np.maximum(1, self.total)


def empirical(calls, ij, *, balance=False):
    """Informative unordered pairs of reads per unordered pair of sites.

    For a 00 pair within one row, all protected calls are outside the two
    positions. For 01 or 10 subtract one, for 11 subtract two. This lets
    us classify background protection before multiplying cell counts.
    """
    n = (calls >= 0).sum(axis=1)
    k = (calls == 1).sum(axis=1)
    zero = (calls == 0).astype(float)
    one = (calls == 1).astype(float)

    def cross(a, b, mask):
        return np.rint((a[mask].T @ b[mask])[ij]).astype(np.int64)

    eligible = n >= 12 if balance else np.ones(len(calls), bool)
    all_reads = cross(zero + one, zero + one, eligible)
    same = np.zeros_like(all_reads)
    split = np.zeros_like(all_reads)
    check(len(calls) < 10**8, "Pair product too large")
    count = np.zeros_like(all_reads)
    bins = [np.minimum(4, (5 * (k - j)) // np.maximum(n - 2, 1)) for j in range(3)]
    for level in range(5 if balance else 1):
        m0, m1, m2 = [eligible & (v == level) if balance else eligible for v in bins]
        a = cross(zero, zero, m0)
        b = cross(zero, one, m1)
        c = cross(one, zero, m1)
        d = cross(one, one, m2)
        same += a * d
        split += b * c
        count += a + b + c + d
    check(np.array_equal(count, all_reads), "Read binning changed coverage")
    return Counts(all_reads, same, split)


def observed(calls, ij):
    check(
        calls.ndim == 2 and len(calls) > 0 and np.isin(calls, (-1, 0, 1)).all(),
        "Invalid observed calls",
    )
    interior = calls.astype(np.int8, copy=True)
    known = interior >= 0
    rows = np.arange(len(calls))
    # With a call at each endpoint of a pair, neither can be the first or
    # last call if the read must have other calls on both exterior sides.
    interior[rows, known.argmax(axis=1)] = -1
    interior[rows, -1 - known[:, ::-1].argmax(axis=1)] = -1
    out = dict(
        all=empirical(calls, ij),
        spanning=empirical(interior, ij),
        balanced=empirical(calls, ij, balance=True),
    )
    for v in ("spanning", "balanced"):
        check(
            (out[v].reads <= out["all"].reads).all()
            and (out[v].same <= out["all"].same).all()
            and (out[v].split <= out["all"].split).all(),
            "Lost nesting of read subsets",
        )
    return out


def q_from_joint(first, second, both):
    """Probability both marks sit on one molecule given both sites disagree."""
    same = both * (1 - first - second + both)
    split = (first - both) * (second - both)
    check((same > 0).all() and (split > 0).all(), "Nonpositive smoothed table")
    return same / (same + split)


def chain_correlation(r):
    """Endpoint correlations in the binary Markov chain with local links r."""
    n = len(r) + 1
    factors = np.ones((n, n))
    for i in range(n - 1):
        factors[i, i + 1 :] = r[i:]
    return np.cumprod(factors, axis=1)


def burden(centered, ij):
    """Product of site correlations with total protection at the other sites."""
    i, j = ij
    gram = centered.T @ centered
    var = gram.diagonal()
    cov = gram.sum(axis=1)
    # Removing both endpoints prevents their sum from defining its own control.
    rest = gram.sum() + var[i] + var[j] + 2 * (gram[ij] - cov[i] - cov[j])
    left = cov[i] - var[i] - gram[ij]
    right = cov[j] - var[j] - gram[ij]
    den = rest * np.sqrt(var[i] * var[j])
    out = np.divide(left * right, den, out=np.zeros_like(den), where=den > 1e-8)
    check((np.abs(out) < 1 + 1e-7).all(), "Invalid projection")
    return np.clip(out, -1, 1)


def predicted(draws, ij):
    """Use 1/2 in each of four cells, giving compatible margins along the chain."""
    check(
        draws.ndim == 2 and len(draws) > 0 and np.isin(draws, (0, 1)).all(),
        "Invalid simulated calls",
    )
    x = draws.astype(float)
    i, j = ij
    p = (x.sum(axis=0) + 1) / (len(x) + 2)
    both = (x.T @ x + 0.5) / (len(x) + 2)
    sd = np.sqrt(p * (1 - p))
    adj = (both.diagonal(1) - p[:-1] * p[1:]) / (sd[:-1] * sd[1:])
    check((np.abs(adj) < 1).all(), "Invalid adjacent correlations")
    chained = p[i] * p[j] + chain_correlation(adj)[ij] * sd[i] * sd[j]
    direct = q_from_joint(p[i], p[j], both[ij])
    nearby = q_from_joint(p[i], p[j], chained)
    check(
        np.allclose(direct[j == i + 1], nearby[j == i + 1], atol=1e-12, rtol=0),
        "Chain broke adjacent table",
    )
    return p, direct, nearby, burden(x - x.mean(axis=0), ij)


def profile_features(pos, p, ij):
    """Symmetric descriptions of both ends and the intervening mean profile."""
    i, j = ij
    count = j - i + 1
    d = pos[j] - pos[i]

    def interval(values):
        acc = np.r_[0.0, np.cumsum(values)]
        return (acc[j + 1] - acc[i]) / count

    m = interval(p)
    v = np.maximum(0, interval(p**2) - m * m)
    local = np.abs(pos[:, None] - pos[None, :]) <= 32
    around = (local @ p) / local.sum(axis=1)
    pairs = []
    for values in (p, around, p - around):
        u, w = values[i], values[j]
        pairs.extend([0.5 * (u + w), np.abs(u - w), u * w])
    out = np.column_stack(
        [
            *pairs,
            m,
            np.sqrt(v),
            np.log(count),
            count / (d + 1),
            np.abs(m - 0.5 * (p[i] + p[j])),
            np.full(len(i), p.mean()),
            np.full(len(i), p.std()),
            np.full(len(i), len(p) / 1024),
        ]
    )
    return out


def features(pos, draws, ij):
    check(
        len(pos) == draws.shape[1] and len(pos) > 1 and (np.diff(pos) > 0).all(),
        "Invalid site grid",
    )
    d = pos[ij[1]] - pos[ij[0]]
    p, direct, chain, global_axis = predicted(draws, ij)
    knots = np.array(
        [
            1,
            4,
            8,
            12,
            16,
            24,
            32,
            40,
            50,
            64,
            80,
            100,
            125,
            150,
            180,
            225,
            275,
            350,
            450,
            600,
            800,
        ]
    )
    delta = np.log1p(d[:, None]) - np.log1p(knots)
    distance = np.maximum(0, delta)

    def interact(a):
        return np.column_stack(
            [a, a * np.exp(-d[:, None] / 80), a * np.exp(-d[:, None] / 300)]
        )

    profile = interact(profile_features(pos, p, ij))
    controls = interact(np.column_stack([chain, global_axis]))
    pair = interact(direct[:, None])
    widths = list(map(lambda z: z.shape[1], (distance, profile, controls, pair)))
    a, b, c, e = np.cumsum(widths)
    layout = dict(
        distance=np.arange(a),
        profile=np.arange(b),
        paired=np.r_[0:b, c:e],
        controls=np.arange(c),
        combined=np.arange(e),
    )
    values = np.column_stack([distance, profile, controls, pair])
    check(
        np.isfinite(values).all() and (values[:, -3] == direct).all(),
        "Predictor columns",
    )
    return d, values, layout


@dataclass
class Region:
    name: str
    chrom: str
    positions: np.ndarray
    ij: tuple
    d: np.ndarray
    x: np.ndarray
    columns: dict
    counts: dict

    @property
    def raw(self):
        return self.x[:, -3]

    @property
    def n(self):
        return len(self.d)


def make(name, chrom, pos, draws, calls):
    check(len(pos) == calls.shape[1], "Observed positions do not align")
    ij = np.triu_indices(len(pos), 1)
    d, x, cols = features(pos, draws, ij)
    return Region(name, chrom, pos, ij, d, x, cols, observed(calls, ij))
