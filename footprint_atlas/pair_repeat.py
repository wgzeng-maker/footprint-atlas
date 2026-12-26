"""Freeze one candidate per metric, then inspect that pair in disjoint saved draws.

These checks apply to complete simulated rows only. They do not assume
independence between alleles and they do not constitute significance tests.
"""

from dataclasses import dataclass

import numpy as np

from .core import check
from .pair_evidence import EVENTS

REQUIREMENTS = ("below", "sites", "original", "alternative", "either", "both")


@dataclass(frozen=True)
class Measurement:
    delta: np.ndarray
    minimum: np.ndarray
    maximum: np.ndarray
    support: np.ndarray
    stage: np.ndarray
    requirement: np.ndarray

    def choose(self, min_count):
        eligible = (self.support >= min_count) & (self.stage >= 2)
        if not eligible.any():
            return None
        # Non-tied fractions for these 64 or 128 draws differ by at least
        # 1/128**4. Treat round-off within exact ties as equal.
        shift = abs(self.delta)
        return int(
            np.flatnonzero(eligible & (shift >= shift[eligible].max() - 1e-14))[0]
        )


def measure(x, y, event, points):
    """x and y are complete rows summarized as 00/01/10/11 counts per pair."""

    def limits(h):
        n = h.sum(1)
        a = h[:, 2] + h[:, 3]
        b = h[:, 1] + h[:, 3]
        d = h[:, 3]
        u = np.maximum(0, a + b - n)
        v = np.minimum(a, b)
        if event in ("within", "reverse"):
            size = a if event == "within" else b
            denom = np.maximum(size, 1)
            return d / denom, u / denom, v / denom, size
        if event == "excess":
            return tuple((t * n - a * b) / (n * n) for t in (d, u, v)) + (n,)
        check(event == "joint", "Unexpected pair measure")
        return d / n, u / n, v / n, n

    q, a, b, s = limits(x)
    p, c, d, t = limits(y)
    delta = p - q
    ok = np.minimum(s, t)
    low, high = c - b, d - a

    def large(u, v):
        return (100 * np.maximum(u, -v) + 1e-12 >= points) & (ok > 0)

    site = large(low, high)
    original = large(c - q, d - q)
    alternative = large(p - b, p - a)
    hit = large(delta, delta)
    stage = np.select(
        [site, original, hit],
        [1, 2, 3],
        default=0,
    )
    # At fixed margins, try retaining the alternative pairs first as well.
    # Stage 3 alone says only that original pairs were insufficient.
    requirement = np.select(
        [site, original & alternative, original, alternative, hit],
        [1, 4, 2, 3, 5],
        default=0,
    )
    return Measurement(delta, low, high, ok, stage, requirement)


def tables(x, y):
    check(
        x.shape == y.shape and x.ndim == 2 and len(x) == 192 and x.shape[1] >= 2,
        "Need three equal blocks of 64 at shared probes",
    )
    check(
        all(np.all((h == 0) | (h == 1)) for h in (x, y)), "Need complete binary calls"
    )
    i, j = np.triu_indices(x.shape[1], 1)

    def count(h):
        z = h.astype(np.float64)
        d = (z.T @ z)[i, j].astype(np.int64)
        a = z.sum(0).astype(np.int64)
        return np.stack((64 - a[i] - a[j] + d, a[j] - d, a[i] - d, d), axis=1)

    blocks = [tuple(count(h[q : q + 64]) for h in (x, y)) for q in range(0, 192, 64)]
    combined = tuple(a + b for a, b in zip(*blocks[1:], strict=True))
    return (i, j), (*blocks, combined)


def summarize(values, ij, positions, event, select, minimum):
    start = 0 if select == "pilot" else 3
    check(select in ("pilot", "pooled"), "Unknown selection sample")
    pick = values[start].choose(minimum)
    evidence = values[start]
    row = dict(
        metric=event,
        selection=select,
        minimum=minimum,
        candidates=int(
            np.count_nonzero((evidence.stage >= 2) & (evidence.support >= minimum))
        ),
        left=None,
        right=None,
    )
    if pick is not None:
        row.update(left=int(positions[ij[0][pick]]), right=int(positions[ij[1][pick]]))
    for v, key in zip(values, ("pilot", "second", "third", "pooled"), strict=True):
        if pick is None:
            support = change = stage = None
        else:
            support = int(v.support[pick])
            change = float(v.delta[pick]) if support else None
            stage = int(v.stage[pick]) if support >= minimum else None
        row[key + "_n"] = support
        row[key + "_delta"] = change
        row[key + "_stage"] = stage
        row[key + "_keep"] = (
            None if stage is None else REQUIREMENTS[int(v.requirement[pick])]
        )
    # "repeated" always evaluates unused blocks. The retrospective pooled
    # example has just one earlier check, not two later ones.
    if pick is None:
        result = "none"
    else:
        later = values[1:3] if start == 0 else values[:1]
        if any(v.support[pick] < minimum for v in later):
            result = "few"
        elif any(v.delta[pick] * values[start].delta[pick] <= 0 for v in later):
            result = "direction"
        elif any(v.stage[pick] == 0 for v in later):
            result = "smaller"
        elif any(v.stage[pick] == 1 for v in later):
            result = "repeated"
        else:
            result = "linked"
    row["outcome"] = result
    return row, pick


def inspect(x, y, positions, points, minimums=(5,), selections=("pilot",)):
    check(
        0 < points <= 100
        and len(positions) == x.shape[1]
        and np.all(np.diff(positions) > 0),
        "Invalid pair grid or threshold",
    )
    indices, blocks = tables(x, y)
    return inspect_blocks(indices, blocks, positions, points, minimums, selections)


def inspect_blocks(
    indices, blocks, positions, points, minimums=(5,), selections=("pilot",)
):
    """Reuse a validated grid of count tables across all prediction diagnostics."""
    rows, examples = [], []
    for event in EVENTS:
        metrics = [measure(a, b, event, points) for a, b in blocks]
        for select in selections:
            for m in minimums:
                check(1 <= m <= 64, "Invalid block support")
                row, pick = summarize(metrics, indices, positions, event, select, m)
                rows.append(dict(points=points, **row))
                if pick is not None:
                    examples.append(pick)
    return rows, examples
