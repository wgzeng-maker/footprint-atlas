"""Spatial agreement away from natural variants with different labeling opportunities."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from benchmark import write
from forecast import D
from holdout import independent
from panel import panel
from sources import require, cache_root
import stability

N = 19999
CATEGORIES = ("neither", "one", "both")


def opportunity(seqs):
    x, y = seqs
    require(
        len(x) == len(y) == 2048
        and x[1024] != y[1024]
        and x[:1024] == y[:1024]
        and x[1025:] == y[1025:]
        and set(x + y) <= set("ACGT"),
        "One focal substitution required",
    )
    return CATEGORIES[int(x[1024] in "AT") + int(y[1024] in "AT")]


def direct(x, versions, orientations):
    """Calculate the cross-orientation covariance directly from two profiles."""
    a = []
    for ix in orientations:
        d = x[ix[versions[ix] == 0]].mean(axis=0) - x[ix[versions[ix] == 1]].mean(
            axis=0
        )
        a.append(d - d.mean())
    return np.mean(a[0] * a[1])


def values(item, rng, n):
    v, rev = item["version"], item["rev"]
    calls = item["calls"]
    require(
        np.isin(rev, [0, 1]).all()
        and np.isin(v, [0, 1]).all()
        and calls.shape == (len(v), 1024)
        and len(rev) == len(v)
        and np.isin(calls, [-1, 0, 1]).all(),
        "Invalid calls or labels",
    )
    x, y = item["seqs"]
    common = np.array(
        [a == b and a in "AT" for a, b in zip(x[512:1536], y[512:1536], strict=True)]
    )
    use = common & (D > 32) & (calls >= 0).all(axis=0)
    strata = [np.flatnonzero(rev == j) for j in (0, 1)]
    if use.sum() < 2 or any(np.bincount(v[ix], minlength=2).min() < 5 for ix in strata):
        return None
    matrix = calls[:, use].astype(float)
    chosen = stability.shuffled(v, strata, rng, n)
    score = stability.scores(matrix, chosen, strata)[
        stability.NAMES.index("cross_location")
    ]
    np.testing.assert_allclose(
        score[0], direct(matrix, v, strata), rtol=1e-10, atol=1e-13
    )
    return score


def omission(x):
    return (x.sum() - x) / (len(x) - 1)


def by_class(label, items, seen):
    row = dict(
        opportunity=label, regions=seen, used=len(items), decision="insufficient"
    )
    if len(items) < 5:
        return row
    scores = np.array(items)
    actual = scores[:, 0]
    avg = scores.mean(axis=0)
    low, high = omission(actual).min(), omission(actual).max()
    extreme = int((avg[1:] >= avg[0] - 1e-14).sum())
    p = (1 + extreme) / len(avg)
    return dict(
        row,
        positive=int((actual > 0).sum()),
        mean=avg[0],
        shuffle_mean=avg[1:].mean(),
        draws=len(avg) - 1,
        extreme=extreme,
        p=p,
        adjusted=min(1.0, 3 * p),
        omit_low=low,
        omit_high=high,
        decision="agreement" if p < 0.05 / 3 and low > 0 else "unclear",
    )


def difference(sets):
    x, y = [
        np.array([u[0] for u in data])
        for data in (sets["neither"], sets["one"] + sets["both"])
    ]
    row = dict(
        opportunity="neither_minus_any",
        left=len(x),
        right=len(y),
        decision="insufficient",
    )
    if min(len(x), len(y)) < 5:
        return row
    rng = np.random.default_rng(81293)

    def means(v):
        return v[rng.integers(len(v), size=(10000, len(v)))].mean(axis=1)

    lo, hi = np.quantile(means(x) - means(y), [0.025, 0.975])
    omit = np.r_[omission(x) - y.mean(), x.mean() - omission(y)]
    sign = (
        "positive"
        if min(lo, omit.min()) > 0
        else "negative"
        if max(hi, omit.max()) < 0
        else "unclear"
    )
    return dict(
        row,
        mean=x.mean() - y.mean(),
        lower=lo,
        upper=hi,
        omit_low=omit.min(),
        omit_high=omit.max(),
        decision=sign,
    )


def run(d, dest):
    seen = Counter()
    sets = defaultdict(list)
    rng = np.random.default_rng(19224)
    for _, stats, item in panel(d, False) + independent(d):
        if not stats["pass"]:
            continue
        label = opportunity(item["seqs"])
        seen[label] += 1
        s = values(item, rng, N)
        if s is not None:
            sets[label].append(s)
    require(seen.total() == 83, "Changed set of measured regions")
    rows = [by_class(k, sets[k], seen[k]) for k in CATEGORIES] + [difference(sets)]
    dest.mkdir(parents=True, exist_ok=True)
    write(dest / "targets.csv", rows)
    print("Summarized spatial agreement by labeling opportunity over 83 regions.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    run(cache_root(a.cache), a.out)
