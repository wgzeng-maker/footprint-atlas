"""Three-site summaries of called molecules and exact conditional reference laws."""

from dataclasses import dataclass
from itertools import product

import numpy as np

WORDS = tuple(product((0, 1), repeat=3))
EVEN = (0, 3, 5, 6)
ODD = (1, 2, 4, 7)


def indices(p, chunk=32768):
    """Yield all i < j < k in blocks, without allocating a cubic index array."""
    if p < 0 or chunk < 1:
        raise ValueError("Need nonnegative width and positive batch size")
    if p < 3:
        return
    b, c = np.triu_indices(p - 1, 1)
    start = 0
    while start < p - 2:
        spans = []
        count = 0
        for i in range(start, p - 2):
            n = (p - i - 1) * (p - i - 2) // 2
            if spans and n + count > chunk:
                break
            spans.append((i, n))
            count += n
        batch = np.empty((3, count), dtype=np.intp)
        idx = 0
        for i, n in spans:
            batch[0, idx : idx + n] = i
            batch[1, idx : idx + n] = b[-n:] + 1
            batch[2, idx : idx + n] = c[-n:] + 1
            idx += n
        start += len(spans)
        for off in range(0, count, chunk):
            yield batch[:, off : off + chunk]


def pack(mask):
    """Use uint64 words with zero padding at the right edge."""
    a = np.packbits(mask, axis=-1, bitorder="little")
    if a.shape[-1] % 8:
        a = np.pad(a, [(0, 0)] * (a.ndim - 1) + [(0, -a.shape[-1] % 8)])
    return np.ascontiguousarray(a).view(np.uint64)


def binary(calls):
    if calls.ndim != 2 or not len(calls) or not np.isin(calls, (-1, 0, 1)).all():
        raise ValueError("Expected nonempty rows of 0, 1 or -1 for missing")
    return pack(np.stack((calls.T == 0, calls.T == 1)))


def exterior(calls):
    """Removing each row's extreme calls requires calls on both sides of a triple."""
    out = calls.astype(np.int8, copy=True)
    known = out >= 0
    rows = np.arange(len(calls))
    out[rows, known.argmax(axis=1)] = -1
    out[rows, -1 - known[:, ::-1].argmax(axis=1)] = -1
    return binary(out)


def bins(calls):
    """The tested word contributes 0 to 3 protected marks and three called sites."""
    remaining = (calls >= 0).sum(axis=1) - 3
    other = (calls == 1).sum(axis=1)[None, :] - np.arange(4)[:, None]
    k = np.minimum(4, (5 * other) // np.maximum(1, remaining))
    return pack((k[:, None, :] == np.arange(5)[None, :, None]) & (remaining >= 10))


def cells(bits, ijk, matched=None):
    """Eight counts 000..111. Optionally stratify by the rest of the molecule."""
    i, j, k = ijk
    n = len(i)
    if matched is None:
        out = np.empty((n, 8), dtype=np.int64)
    else:
        out = np.empty((n, 5, 8), dtype=np.int64)
    for digit, (x, y, z) in enumerate(WORDS):
        same = bits[x, i] & bits[y, j] & bits[z, k]
        if matched is None:
            out[:, digit] = np.bitwise_count(same).sum(axis=1)
        else:
            for b, m in enumerate(matched[x + y + z]):
                out[:, b, digit] = np.bitwise_count(same & m).sum(axis=1)
    return out


def products(counts):
    """Number of unordered sets with identical flat pair tables by parity."""
    v = np.asarray(counts, dtype=np.float64)
    return (np.prod(v[..., EVEN], axis=-1), np.prod(v[..., ODD], axis=-1))


@dataclass(frozen=True)
class Target:
    called: np.ndarray
    even: np.ndarray
    odd: np.ndarray

    @property
    def sets(self):
        return self.even + self.odd

    @property
    def y(self):
        return self.odd / np.maximum(1, self.sets)

    def keep(self, n=20):
        return (self.called >= n) & (self.sets > 0)


def target(counts):
    even, odd = products(counts)
    called = counts.sum(axis=-1)
    if counts.ndim == 3:
        return Target(called.sum(axis=1), even.sum(axis=1), odd.sum(axis=1))
    return Target(called, even, odd)


def probability(counts, prior=0.5):
    if not np.isfinite(prior) or prior <= 0:
        raise ValueError("Use a positive finite smoothing count")
    a, b = products(counts + float(prior))
    return b / (a + b)


@dataclass(frozen=True)
class Law:
    lower: np.ndarray
    upper: np.ndarray
    mean: np.ndarray
    variance: np.ndarray
    score: np.ndarray


def conditional(counts):
    """Exact conditional law of n111 given all 3 pair tables at zero log contrast.

    Shift every odd cell by t and every even cell by -t. The factorial ratio of
    consecutive tables is the product of current evens over the next odds.
    Stream one support point at a time using log weights for numerical stability.
    """
    counts = np.asarray(counts)
    if (
        counts.ndim != 2
        or counts.shape[1] != 8
        or counts.dtype.kind not in "iu"
        or np.any(counts < 0)
        or np.any(counts > 10**7)
    ):
        raise ValueError("Expected rows of eight nonnegative integer counts")
    v = counts.astype(float)
    e, o = v[:, EVEN], v[:, ODD]
    down = o.min(axis=1)
    up = e.min(axis=1)
    width = down + up
    cur = v[:, 7]
    low = cur - down
    high = cur + up
    even = e + down[:, None]
    odd = o - down[:, None]
    log_norm = np.zeros(len(v))
    log_mass = np.zeros(len(v))
    mean = np.zeros(len(v))
    variance = np.zeros(len(v))
    for t in range(1, int(width.max(initial=0)) + 1):
        # The support shrinks rapidly for large t. Use direct indexing on a sparse tail.
        use = np.flatnonzero(width >= t)
        rat = np.ones(len(use))
        for k in range(4):
            rat *= (even[use, k] + 1 - t) / (odd[use, k] + t)
        log_mass[use] += np.log(rat)
        norm = np.logaddexp(log_norm[use], log_mass[use])
        new = np.exp(log_mass[use] - norm)
        old = np.exp(log_norm[use] - norm)
        d = t - mean[use]
        variance[use] = old * (variance[use] + new * d * d)
        mean[use] += new * d
        log_norm[use] = norm
    score = np.divide(
        down - mean, np.sqrt(variance), out=np.zeros(len(v)), where=variance > 0
    )
    return Law(low, high, low + mean, variance, score)


def at(counts, t):
    """All eight counts implied by a feasible choice of n111 in one table."""
    v = np.asarray(counts)
    if (
        v.shape != (8,)
        or v.dtype.kind not in "iu"
        or np.any(v < 0)
        or not isinstance(t, (int, np.integer))
    ):
        raise ValueError("Expected eight counts and an integer choice")
    v = v.astype(np.int64)
    change = t - int(v[7])
    if change < -int(v[list(ODD)].min()) or change > int(v[list(EVEN)].min()):
        raise ValueError("That count is incompatible with these pair tables")
    v[list(ODD)] += change
    v[list(EVEN)] -= change
    return v
