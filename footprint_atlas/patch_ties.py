"""Adverse and favorable check scores over every early optimum, for diagnosis."""

from collections import Counter
from fractions import Fraction
from math import lcm
import numpy as np

from . import annotation as ann
from . import dominance as order
from .core import check
from .patch_search import Windows, SPANS, HUMAN


def spatial_choices(scan, x, optimistic=False):
    """Count YES results or YES + unresolved, including negative flanks."""
    total = np.ones((len(x), len(scan.starts)), dtype=bool)
    for j, success in enumerate(scan.order):
        present = (x == success) | ((x < 0) & optimistic)
        sums = np.pad(present.cumsum(axis=1), ((0, 0), (1, 0)))
        a, b = scan.bounds[:, j : j + 2].T
        total &= sums[:, b] - sums[:, a] >= scan.k[:, j]
    return total.sum(axis=0)


def ranked(scan, ref, alt):
    if not len(scan.starts):
        return np.array([], dtype=int)
    return scan.tally(alt) - scan.tally(ref)


def bounded(indices, sign, samples, get):
    """Exact extremes for a finite tied set, using one common denominator."""
    if not len(indices) or not sign.any():
        return Fraction(0), Fraction(0)
    z = lcm(*(len(x) for pair in samples for x in pair))
    scale = z * len(samples)
    dtype = object if scale >= 2**60 else np.int64
    out = []
    for high in (False, True):
        delta = np.zeros(len(indices), dtype=dtype)
        for group in samples:
            for multiplier, x in zip((-1, 1), group, strict=True):
                pos = sign * multiplier
                c, d = get(x)
                event = np.where((pos > 0) == high, d, c)
                delta += pos * (event.astype(dtype) * (z // len(x)))
        out.append(Fraction(int(delta.max() if high else delta.min()), scale))
    return tuple(out)


def full_check(samples, sign, optimistic):
    """Integer weights for equal stratum contributions under extreme fills."""
    z = lcm(*(len(x) for pair in samples for x in pair))
    weights = Counter()
    for pair in samples:
        for s, x in zip((-sign, sign), pair, strict=True):
            high = optimistic == (s > 0)
            for key, num in ann.words(x != 0 if high else x == 1).items():
                weights[key] += s * num * (z // len(x))
    return order.Contrast(dict(weights), z * len(samples))


def full_extremes(ref, alt, samples):
    train = order.contrast(ann.words(ref), ann.words(alt))
    pos, neg = train.best()[1], train.reverse().best()[1]
    if max(pos, neg) == 0:
        return Fraction(), Fraction()
    lows, highs = [], []
    for sign, fit, value in ((1, train, pos), (-1, train.reverse(), neg)):
        if value < max(pos, neg):
            continue
        low = full_check(samples, sign, False)
        high = full_check(samples, sign, True)
        a, b = fit.extremes(low)
        if high != low:
            b = fit.extremes(high)[1]
        lows.append(a)
        highs.append(b)
    return min(lows), max(highs)


def columns(data, delta):
    if not len(delta):
        return (), np.empty(0)
    index = np.flatnonzero(abs(delta) == abs(delta).max())
    check(
        len(index) == data.tied and len(delta) == data.searched,
        "Different pilot tie set",
    )
    return index, np.sign(delta[index]).astype(np.int64)


def sensitivity(pos, ref, alt, samples, choices, segments=HUMAN, spans=SPANS):
    """Tied rules and directions never use a held label for nomination."""
    fixed = {c.family: c for c in choices}
    check(
        samples
        and all(
            len(pair) == 2
            and all(
                x.ndim == 2
                and len(x) > 0
                and x.shape[1] == len(pos)
                and np.isin(x, [-1, 0, 1]).all()
                for x in pair
            )
            for pair in samples
        ),
        "Invalid check samples",
    )
    out = {}
    ij = np.triu_indices(len(pos), 1)
    first = ann.margins(ref, ij)
    last = ann.margins(alt, ij)
    # Cache just the tied sites and pairs. A held sample can be much larger than the pilot.
    for family in ("site", "pair", "count"):
        delta = last[family][1:] - first[family][1:]
        ix, sign = columns(fixed[family], delta)

        def get(x, family=family, ix=ix):
            def count(y):
                if family == "count":
                    return (y.sum(1)[:, None] >= ix[None, :] + 1).sum(0)
                is_pair = ix >= len(pos)
                counts = np.empty(len(ix), dtype=np.int64)
                counts[~is_pair] = y[:, ix[~is_pair]].sum(0)
                if is_pair.any():
                    mode, w = np.divmod(ix[is_pair] - len(pos), len(ij[0]))
                    a, b = (j[w] for j in ij)
                    counts[is_pair] = np.where(
                        mode, y[:, a] | y[:, b], y[:, a] & y[:, b]
                    ).sum(0)
                return counts

            c = count(x == 1)
            return c, count(x != 0) if (x < 0).any() else c

        out[family] = bounded(ix, sign, samples, get)
    for family in ("short", "long", "flanked"):
        scan = Windows(pos, spans[family], segments)
        ix, sign = columns(fixed[family], ranked(scan, ref, alt))

        def get(x, scan=scan, ix=ix):
            values = spatial_choices(scan, x)[ix]
            return values, (
                spatial_choices(scan, x, True)[ix] if (x < 0).any() else values
            )

        out[family] = bounded(ix, sign, samples, get)
    out["full"] = full_extremes(ref, alt, samples)
    return out
