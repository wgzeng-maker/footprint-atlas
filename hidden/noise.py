"""Sign-reversal stress tests that preserve common simulation blocks across edits.

These are sensitivity exercises, not exact randomization tests.
"""

import numpy as np
from pairs import retained

REPS = 199
FIELDS = (
    "pair_edits",
    "two_edits",
    "whole_edits",
    "pairs",
    "two_pairs",
    "whole_pairs",
    "pair15_edits",
    "pair20_edits",
    "kept_by_sites",
    "kept_combined",
)


def eligible(d):
    """Can agreement move on at least 7 rows under ANY swap of version labels?"""
    x = d.astype(float)
    n = x.sum(0)
    return (n[:, None] + n[None, :] - 2 * (x.T @ x)) >= 7


def reversals(rng, reps):
    """Return the all-positive control, then row and block reversals."""
    rows = rng.choice([-1.0, 1.0], (reps, 128))
    blocks = np.repeat(rng.choice([-1.0, 1.0], (reps, 8)), 16, axis=1)
    return np.vstack((np.ones(128), rows, blocks)).astype(np.float32)


def counts(x, y, signs):
    if x.shape != y.shape or len(x) != 128 or signs.shape[1] != 128:
        raise ValueError("Use two full evaluation batches")
    switches = x != y
    i, j = np.nonzero(np.triu(eligible(switches[:64]) & eligible(switches[64:]), 1))
    m = len(signs)
    result = np.zeros((m, 7), dtype=int)
    if not len(i):
        return result
    raw = y.astype(np.float32) - x
    a = signs[:, :64] @ raw[:64]
    b = signs[:, 64:] @ raw[64:]
    quiet = (abs(a) <= 3) & (abs(b) <= 3)
    # Work in tiles to keep the temporary cross-products small even for dense pairs.
    for offset in range(0, len(i), 512):
        left, right = i[offset : offset + 512], j[offset : offset + 512]
        d = (y[:, left] == y[:, right]).astype(np.float32) - (x[:, left] == x[:, right])
        g, h = signs[:, :64] @ d[:64], signs[:, 64:] @ d[64:]
        score = np.where(g * h > 0, np.minimum(abs(g), abs(h)), 0)
        good = score >= 7
        two = good & quiet[:, left] & quiet[:, right]
        result[:, 3] += good.sum(1)
        result[:, 4] += two.sum(1)
        result[:, 5] += (two & quiet.all(1)[:, None]).sum(1)
        result[:, 6] = np.maximum(result[:, 6], score.max(1))
    result[:, 0:3] = result[:, 3:6] > 0
    return result


def stress(windows, base, reps=REPS):
    rng = np.random.default_rng(6874231)
    total = np.zeros((2 * reps + 1, len(FIELDS)), dtype=int)
    decisions = {r["edit"]: r["decision"] for r in base}
    shared = reversals(rng, reps)
    for key, (p, z) in sorted(windows.items()):
        signs = shared if key.startswith("R") else reversals(rng, reps)
        for v, alt in sorted(z.items()):
            if v == "WT":
                continue
            mask = retained(p, v, 5)
            stats = counts(z["WT"][64:, mask], alt[64:, mask], signs)
            level = decisions[key + "-" + v]
            total[:, :6] += stats[:, :6]
            total[:, 6] += stats[:, 6] >= 10
            total[:, 7] += stats[:, 6] >= 13
            total[:, 8] += stats[:, 0] * (level == "site")
            total[:, 9] += stats[:, 0] * (level != "defer")
    for j, values in enumerate(total):
        kind = "original" if j == 0 else "row" if j <= reps else "block"
        yield dict(
            unit=kind,
            trial=0 if not j else 1 + (j - 1) % reps,
            **dict(zip(FIELDS, values, strict=True)),
        )
