"""Hold both marginals fixed and control the number of training rows."""

import numpy as np

from .combination_forecast import pairs, fixed_models
from .core import check

BASE = "linked"
CONTROL = "matched_odds"


def margins(t):
    return t[..., 2] + t[..., 3], t[..., 1] + t[..., 3]


def variance(x, y):
    return x * (1 - x) * y * (1 - y)


def table(x, y, z):
    joint = np.clip(z, np.maximum(x + y - 1, 0.0), np.minimum(x, y))
    return np.stack([1 - x - y + joint, y - joint, x - joint, joint], axis=-1)


def paired_original(wt, edit, a, b):
    """Expected edited counts if changes at two positions are conditionally independent.

    Position i uses only paired WT_i, edited_i calls across the same seeds.
    E[edited_i | WT_i] is affine on binary support, constant for fixed WT_i.
    The expectation of its product can use the original WT_i, WT_j pairs.
    """
    n = len(wt)
    xo = wt.mean(axis=0)
    ye = edit.mean(axis=0)
    den = xo * (1 - xo)
    cov = (wt * edit).mean(0) - xo * ye
    slope = np.divide(cov, den, out=np.zeros_like(cov), where=den > 0)
    restored = (wt - xo) * slope + ye
    expected = (restored.T @ restored)[a, b] / n
    return (table(ye[a], ye[b], expected) * n + 0.5) / (n + 2)


def alternatives(edited, original, paired):
    """Inputs with shape (2, pairs, 4). Output tables agree on both site means."""
    linked = edited.mean(axis=0)
    ref = original.mean(axis=0)
    x, y = margins(edited)
    ox, oy = margins(original)
    cov = original[..., 3] - ox * oy
    scaled = cov * np.sqrt(variance(x, y) / variance(ox, oy))
    result = dict(linked=linked, paired=paired.mean(axis=0))
    result.update(
        {
            k + "_pooled": v
            for k, v in fixed_models(linked, ref).items()
            if k != "halfway"
        }
    )
    result.update(
        {
            CONTROL: fixed_models(edited, original)["original_odds"].mean(axis=0),
            "common_odds": fixed_models(edited, ref)["original_odds"].mean(axis=0),
            "independent_separate": table(x, y, x * y).mean(axis=0),
            "covariance": table(x, y, x * y + cov).mean(axis=0),
            "correlation": table(x, y, x * y + scaled).mean(axis=0),
        }
    )
    arms = np.stack(list(result.values()))
    check(
        arms.min() >= -1e-12
        and np.max(np.abs(arms.sum(-1) - 1)) < 1e-12
        and all(np.ptp(v, axis=0).max() < 1e-12 for v in margins(arms)),
        "One of the pairing controls changed a margin",
    )
    return result


def strata(sites, positions):
    left, right = np.triu_indices(len(sites), 1)
    distance = sites[right] - sites[left]
    near = (
        np.min(np.abs(sites[:, None].astype(np.int64) - np.asarray(positions)), axis=1)
        <= 100
    )
    return dict(
        all=distance > 0,
        adjacent=distance <= 25,
        medium=(distance > 25) & (distance <= 100),
        far=distance > 100,
        local=near[left] & near[right],
        one=near[left] != near[right],
        outside=~near[left] & ~near[right],
    )


def folds(x, sites, positions):
    """Rotate a held double batch and swap the other two for its singles."""
    check(
        x.ndim == 3
        and x.shape[0] == 4
        and x.shape[1] % 3 == 0
        and x.shape[1] > 0
        and x.shape[2] == len(sites) >= 2
        and np.isin(x, [0, 1]).all(),
        "Require three equal binary batches on a common grid",
    )
    sites = np.asarray(sites)
    check(
        np.all(sites[1:] > sites[:-1]) and len(positions) == 2,
        "Expected sorted sites and two edit positions",
    )
    halves = np.split(x, 3, axis=1)
    n = x.shape[1] // 3
    a, b = np.triu_indices(len(sites), 1)
    counts = np.stack([pairs(y) for y in halves])
    smooth = (counts + 0.5) / (n + 2)
    paired = np.stack(
        [[paired_original(y[0], y[j], a, b) for j in (1, 2)] for y in halves]
    )
    groups = strata(sites, positions)
    for held in range(3):
        target = counts[held, 3] / n
        for i, j in (
            [(held + 1) % 3, (held + 2) % 3],
            [(held + 2) % 3, (held + 1) % 3],
        ):
            forecasts = alternatives(
                smooth[[i, j], [1, 2]], smooth[[i, j], 0], paired[[i, j], [0, 1]]
            )
            loss = {k: np.square(v - target).sum(axis=-1) for k, v in forecasts.items()}
            for band, mask in groups.items():
                size = int(mask.sum())
                if not size:
                    continue
                yield dict(
                    held=held + 1,
                    first=i + 1,
                    second=j + 1,
                    band=band,
                    pairs=size,
                    **{k: float(v[mask].mean()) for k, v in loss.items()},
                )
