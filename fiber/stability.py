"""Decompose the panel statistic and test agreement across alignment orientations."""

import argparse
from pathlib import Path

import numpy as np

from benchmark import write
from forecast import D
from panel import panel
from sources import cache_root, require

NAMES = ("total", "amount", "location", "cross_total", "cross_amount", "cross_location")
REPEATS = 19999


def null_mean(x, v, strands):
    """Exact permutation expectation of mean squared frequency difference.

    Inside each orientation, exchangeable weights have a fixed sum.
    Their off-diagonal covariance is -Var(weight)/(group size-1).
    """
    weights = np.where(v == 0, 1 / (v == 0).sum(), -1 / (v == 1).sum())
    mu = np.zeros(x.shape[1])
    noise = 0.0
    for positions in strands:
        a = x[positions]
        w = weights[positions]
        mu += w.mean() * a.sum(axis=0)
        if len(w) > 1:
            noise += (
                np.sum((w - w.mean()) ** 2)
                / (len(w) - 1)
                * np.sum((a - a.mean(axis=0)) ** 2)
            )
    return ((mu @ mu) + noise) / x.shape[1]


def shuffled(v, strands, rng, n):
    """Draw balanced subsets by random ranks, distinct from the main shuffler."""
    out = np.zeros((n + 1, len(v)), dtype=bool)
    out[0] = v == 0
    for ix in strands:
        k = int(np.sum(v[ix] == 0))
        require(0 < k < len(ix), "Missing orientation/allele combination")
        ranks = rng.random((n, len(ix)))
        keep = np.argpartition(ranks, k - 1, axis=1)[:, :k]
        out[1:][np.arange(n)[:, None], ix[keep]] = True
    return out


def scores(x, labels, strands):
    """One row per permutation, including the original. Each column uses the same rows."""
    p = int(labels[0].sum())
    w = np.where(labels, 1 / p, -1 / (len(x) - p))
    kernel = (x @ x.T) / x.shape[1]
    mu = x.mean(axis=1)
    overall = ((w @ kernel) * w).sum(axis=1)
    level = (w @ mu) ** 2
    f, r = strands

    def weights(j):
        tmp = labels[:, j]
        size = tmp[0].sum()
        return np.where(tmp, 1 / size, -1 / (len(j) - size))

    u = weights(f)
    v = weights(r)
    cross = ((u @ kernel[np.ix_(f, r)]) * v).sum(axis=1)
    amount = (u @ mu[f]) * (v @ mu[r])
    return np.array([overall, level, overall - level, cross, amount, cross - amount])


def region(item, rng, n):
    c = item["calls"]
    v = item["version"]
    strands = [np.flatnonzero(item["rev"] == r) for r in (0, 1)]
    valid = (c >= 0).all(axis=0)
    chosen = shuffled(v, strands, rng, n)
    output = []
    for guard in (10, 32):
        x = c[:, valid & (D > guard)].astype(float)
        require(x.shape[1] > 0, "No complete sites")
        analytic = null_mean(x, v, strands)
        values = scores(x, chosen, strands)
        output.append((values, analytic, x.shape[1]))
    return output


def summarize(name, x):
    panel = x.mean(axis=0)
    omitted = (x.sum(axis=0) - x) / (len(x) - 1)
    rows = []
    for j, key in enumerate(NAMES):
        y = panel[j]
        p = (1 + np.sum(y[1:] >= y[0] - 1e-14)) / len(y)
        deleted = omitted[:, j, 0] - omitted[:, j, 1:].mean(axis=1)
        rows.append(
            dict(
                setting=name,
                measure=key,
                regions=len(x),
                observed=y[0],
                shuffle_mean=y[1:].mean(),
                excess=y[0] - y[1:].mean(),
                p=p,
                omitted_min=deleted.min(),
                omitted_max=deleted.max(),
            )
        )
    return rows


def run(d, dest):
    dest.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(40387)
    detail = []
    results = []
    group = []
    for key, stats, item in panel(d, False):
        if not stats["pass"]:
            continue
        r = region(item, rng, REPEATS)
        group.append((key, stats["min_agreement"] == 1))
        results.append([e[0] for e in r])
        for guard, (y, analytic, n) in zip((10, 32), r, strict=True):
            detail.append(
                dict(
                    region=key,
                    guard=guard,
                    n=n,
                    null_mean=analytic,
                    **dict(zip(NAMES, y[:, 0], strict=True)),
                    **dict(
                        zip(
                            ["mean_" + s for s in NAMES],
                            y[:, 1:].mean(axis=1),
                            strict=True,
                        )
                    ),
                )
            )
    x = np.asarray(results)
    require(len(x) >= 24, "Insufficient data")
    true_mean = np.mean([r["null_mean"] for r in detail if r["guard"] == 10])
    simulated = x[:, 0, 0, 1:].mean(axis=0)
    require(
        abs(true_mean - simulated.mean()) < 6 * simulated.std() / np.sqrt(REPEATS),
        "Monte Carlo mean too far from the exact expectation",
    )
    summary = summarize("primary", x[:, 0])
    summary += summarize("far", x[:, 1])
    summary += summarize("omit_top", x[[k != "1-06" for k, _ in group], 0])
    summary += summarize("perfect_tags", x[[p for _, p in group], 0])
    for chrom in ("1", "3", "6"):
        summary += summarize(
            "omit_chr" + chrom, x[[not k.startswith(chrom + "-") for k, p in group], 0]
        )
    write(dest / "stability.csv", summary)
    write(dest / "stability_regions.csv", detail)
    print("Analytic null", true_mean, "permuted mean", simulated.mean())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
