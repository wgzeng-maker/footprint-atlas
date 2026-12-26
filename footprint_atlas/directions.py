"""Compare arbitrary profiles across versions without tabulating 2**p patterns.

Matrix indices are versions. A row of predictions belongs to one seed block,
whose entire set of versions can be dependent. All evaluation products use
distinct blocks. Each feature, including parity, is on the binary call scale.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
from math import comb

import numpy as np
from .core import check

VIEWS = ("sites", "pairs", "whole", "higher")
PILOT = 64
DEPTH = 192
BLOCK = 16


def weights(p):
    """Probability mass on subset sizes 0, 1, 2 and >=3."""
    check(p >= 3, "Need at least three positions")
    q = 2.0 / p
    a = [(comb(p, j) * q**j * (1 - q) ** (p - j)) for j in range(3)]
    return np.array(a + [1 - sum(a)])


def kernels(p):
    """Expected products of two +/-1 parities at each possible Hamming distance."""
    w = weights(p)
    d = np.arange(p + 1)
    z = p - 2.0 * d
    sites = z / p
    pairs = (z**2 - p) / (p * (p - 1))
    whole = (1 - 4.0 / p) ** d
    high = (whole - w[0] - sites * w[1] - pairs * w[2]) / w[3]
    return np.stack((sites, pairs, whole, high), axis=1)


def center(g):
    """Center the version profiles on each side, scale spins to call probabilities."""
    g = g - g.mean(axis=-1, keepdims=True)
    return (g - g.mean(axis=-2, keepdims=True)) / (4 * g.shape[-1])


def raw_products(x, block=BLOCK):
    """Uncentered sign products. x is versions by draws by sites.

    Hamming distances need only small exact integer dot products. Accumulate
    each histogram as integers, while evaluating the kernels in float64.
    """
    x = np.asarray(x)
    check(x.ndim == 3 and x.shape[0] >= 2, "Expected an original and an alternative")
    m, n, p = x.shape
    check(
        3 <= p <= 16384 and block > 0 and n >= block and n % block == 0,
        "Check block size and common site count",
    )
    check(
        np.all((x == 0) | (x == 1)),
        "Only complete binary prediction arrays can be compared",
    )
    b = n // block
    lut = kernels(p)
    out = np.empty((len(VIEWS), b, b, m, m))
    rows = (2 * x.astype(np.float32) - 1).reshape(m, b, block, p).transpose(1, 0, 2, 3)
    rows = np.ascontiguousarray(rows).reshape(b, m * block, p)
    base = (p + 1) * np.arange(m * m, dtype=np.int64).reshape(m, 1, m, 1)
    for i, r in enumerate(rows):
        for j in range(i + 1):
            h = (p - r @ rows[j].T) * 0.5
            ids = h.astype(np.int32).reshape(m, block, m, block) + base
            counts = np.bincount(ids.ravel(), minlength=m * m * (p + 1)).reshape(
                m * m, p + 1
            )
            k = (counts @ lut).T.reshape(len(VIEWS), m, m) / block**2
            out[:, i, j] = k
            if i != j:
                out[:, j, i] = k.swapaxes(-2, -1)
    return out


def products(x, block=BLOCK):
    check(np.ndim(x) == 3 and len(x) >= 3, "Expected at least three version matrices")
    return center(raw_products(x, block))


def responses(g):
    """Gram of changes from version zero on the probability scale."""
    return (g[..., 1:, 1:] - g[..., :1, 1:] - g[..., 1:, :1] + g[..., :1, :1]) * 0.25


def axes(g, k=3):
    """Return nested orthogonal projectors. Leave pilot-null directions unused."""
    val, vec = np.linalg.eigh((g + g.T) * 0.5)
    val, vec = val[::-1], vec[:, ::-1]
    take = int(np.count_nonzero(val > max(1e-14, val[0] * 1e-12)))
    result = []
    for r in range(1, k + 1):
        # At an exact cutoff tie a particular direction is not identified.
        # Retain only complete eigenspaces in the available budget.
        size = min(r, take)
        while 0 < size < take and val[size - 1] - val[size] <= max(
            1e-14, val[0] * 1e-12
        ):
            size -= 1
        v = vec[:, :size]
        result.append(v @ v.T)
    return result


@dataclass
class Pilot:
    sites: list
    own: list
    mean: np.ndarray

    def projectors(self, j):
        return dict(
            mean=self.mean,
            one=self.sites[0],
            two=self.sites[1],
            three=self.sites[2],
            own=self.own[j],
        )


def learn(x):
    """Learn version axes only on the discovery rows."""
    grams = products(x).mean((1, 2))
    a = x.mean((1, 2))
    a = a - a.mean()
    norm = a @ a
    mean = np.outer(a, a) / norm if norm > 1e-14 else np.zeros((len(x), len(x)))
    return Pilot(axes(grams[0]), [axes(g, 1)[0] for g in grams], mean)


@lru_cache(maxsize=16)
def disjoint(b):
    """Upper-triangle pair IDs and all ways to use four distinct blocks.

    Each pair Gram is symmetrized over its two orders. The remaining two
    products are symmetric in the pairs. Evaluate all three matchings per
    four-subset, retaining the leave-one-block-out masks for sensitivity.
    """
    check(b >= 5, "At least five validation blocks needed for a deletion check")
    pairs = list(combinations(range(b), 2))
    ai, bi = np.array(pairs).T
    i, j = np.triu_indices(len(pairs), 1)
    ok = (ai[i] != ai[j]) & (ai[i] != bi[j]) & (bi[i] != ai[j]) & (bi[i] != bi[j])
    i, j = i[ok], j[ok]
    check(len(i) == 3 * comb(b, 4), "Missing block products")
    keep = (np.arange(-1, b)[:, None] != ai) & (np.arange(-1, b)[:, None] != bi)
    four = keep[:, i] & keep[:, j]

    def normalize(mask):
        return mask / mask.sum(1, keepdims=True)

    return ai, bi, i, j, normalize(keep), normalize(four)


def estimates(g, projectors):
    """One view. First component of each output uses all blocks.

    signal = tr(C), square = tr(C)^2, area = [tr(C)^2-tr(C^2)]/2,
    where C is the population Gram of centered profile means. Neither
    multiplying noisy plug-in estimates nor truncating negatives is valid.
    """
    a, b, i, j, keep, four = disjoint(len(g))
    pair = (g[a, b] + g[b, a]) * 0.5
    trace = np.trace(pair, axis1=1, axis2=2)
    t = trace[i] * trace[j]
    # Symmetric matrices allow a Frobenius product in place of tr(A B).
    gram = pair.reshape(len(pair), -1)
    cross = (gram @ gram.T)[i, j]
    out = dict(signal=keep @ trace, square=four @ t, area=four @ ((t - cross) * 0.5))
    for key, p in projectors.items():
        out[key] = keep @ (gram @ p.ravel())
    return out


def compare(x):
    """Fixed split. Return per-view dictionaries and delete-one-block results."""
    check(
        x.ndim == 3 and x.shape[1] >= DEPTH, "Need at least 192 predictions per version"
    )
    fitted = learn(x[:, :PILOT])
    scores = products(x[:, PILOT:DEPTH])
    return {
        view: estimates(g, fitted.projectors(j))
        for j, (view, g) in enumerate(zip(VIEWS, scores, strict=True))
    }


def residual_bounds(ratio, *, single_window=False):
    """Bounds on the population fraction lost to the best rank-one projection.

    An estimate outside the population range must remain visible to readers.
    """
    if ratio is None or not 0 <= ratio < 0.5:
        return None, None
    lower = 2 * ratio / (1 + (1 - 2 * ratio) ** 0.5)
    # The tighter single-window curve is convex. Applying it to a
    # mixture of windows can give a false upper bound.
    upper = 2 * ratio
    if single_window and ratio <= 0.25:
        upper /= 1 + (1 - 4 * ratio) ** 0.5
    return lower, upper
