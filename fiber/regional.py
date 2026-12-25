"""Search for spatial protection differences using one score per molecule.

A small Monte Carlo p at a locus has meaning only under the stated
exchangeability assumption. This is an exploratory reanalysis of both panels.
"""

import argparse
from pathlib import Path
import numpy as np

from benchmark import write
from forecast import D
from holdout import independent, profile
from panel import logits, panel
from sources import cache_root, require
import triage

NAMES = ("smfnet", "distance", "amount", "shape")
DRAWS = 199_999
FAMILY = 83 * len(NAMES)
BATCH = 2048


def normalize(w):
    """One weighted protection fraction minus another, or no usable contrast."""
    w = np.asarray(w, dtype=float)
    centered = w - w.mean()
    scale = centered[centered > 0].sum()
    if scale < 1e-12 or np.ptp(w) < 1e-12:
        return np.zeros(len(w))
    z = centered / scale
    require(abs(z.sum()) < 1e-8, "Inaccurate centering")
    return z


def contrasts(predicted, dist):
    return np.column_stack(
        (normalize(predicted), normalize(-dist), np.full(len(dist), 1 / len(dist)))
    )


def features(x, z):
    """Linear scores and a kernel for differences in centered site frequencies."""
    centered = x - x.mean(axis=1, keepdims=True)
    return x @ z, (centered @ centered.T) / x.shape[1]


def measures(weights, linear, gram):
    shape = np.einsum("ij,ij->i", weights @ gram, weights)
    return np.column_stack((weights @ linear, shape))


def direct(d, z):
    return np.r_[d @ z, np.var(d)]


def groups(rev):
    return [np.flatnonzero(rev == s) for s in (0, 1)]


def weights(v, strata):
    """Within each strand the two versions sum to +1/2 and -1/2."""
    w = np.zeros(len(v))
    for ix in strata:
        counts = np.bincount(v[ix], minlength=2)
        require(min(counts) > 0, "Unrepresented version on one strand")
        w[ix] = np.where(v[ix] == 0, 0.5 / counts[0], -0.5 / counts[1])
    return w


def expected_shape(x, v, strata):
    """Finite-population mean under the fixed-count, within-strand null."""
    centered = x - x.mean(axis=1, keepdims=True)
    result = 0.0
    for ix in strata:
        n0, n1 = np.bincount(v[ix], minlength=2)
        result += 0.25 * (1 / n0 + 1 / n1) * centered[ix].var(axis=0, ddof=1).mean()
    return result


def randomize(x, v, strata, z, rng, n):
    w = weights(v, strata)
    linear, gram = features(x, z)
    observed = measures(w[None, :], linear, gram)[0]
    np.testing.assert_allclose(observed, direct(w @ x, z), rtol=1e-9, atol=1e-13)
    require(n >= 2, "At least two permutations are required")
    tails = np.zeros(4, dtype=int)
    first = second = 0.0
    expected = expected_shape(x, v, strata)
    threshold = abs(observed) - 1e-12
    for start in range(0, n, BATCH):
        count = min(BATCH, n - start)
        u = np.empty((count, len(w)))
        for ix in strata:
            u[:, ix] = rng.permuted(np.broadcast_to(w[ix], (count, len(ix))), axis=1)
        out = measures(u, linear, gram)
        tails += np.sum(np.abs(out) >= threshold, axis=0)
        first += out[:, 3].sum()
        second += ((out[:, 3] - expected) ** 2).sum()
    err = np.sqrt(second) / n
    if n >= 10_000:
        require(
            abs(first / n - expected) <= 7 * err + 1e-12,
            "Shuffle expectation disagrees",
        )
    return observed, tails, dict(expected=expected, sampled=first / n, mc_se=err)


def one(key, item, forecast, rng, n, family=FAMILY):
    calls = item["calls"]
    v = item["version"]
    rev = item["rev"]
    a, b = item["seqs"]
    require(
        len(a) == len(b) == 2048
        and forecast.shape == (2, 1024)
        and np.isfinite(forecast).all(),
        "Bad input",
    )
    require(
        calls.shape == (len(v), 1024) and np.isin(calls, [-1, 0, 1]).all(),
        "Invalid calls",
    )
    require(
        len(v) == len(rev) and np.isin(v, [0, 1]).all() and np.isin(rev, [0, 1]).all(),
        "Missing labels",
    )
    grid = np.array(
        [i == j and i in "AT" for i, j in zip(a[512:1536], b[512:1536], strict=True)]
    )
    require((calls[:, ~grid] < 0).all(), "Unexpected position")
    eligible = grid & (D > 32)
    pos = np.flatnonzero(eligible & (calls >= 0).all(axis=0))
    strands = groups(rev)
    sizes = np.array([np.bincount(v[ix], minlength=2) for ix in strands])
    support = dict(
        region=key,
        reads=len(v),
        min_stratum=int(sizes.min()),
        targets=int(eligible.sum()),
        complete=len(pos),
        missing=int(eligible.sum()) - len(pos),
    )
    rows = [dict(**support, method=name, status="unresolved") for name in NAMES]
    blocks = []
    for k in range(16):
        use = slice(k * 64, (k + 1) * 64)
        i = pos // 64 == k
        blocks.append(
            dict(
                region=key,
                start=k * 64 - 512,
                stop=k * 64 - 448,
                shared=int(grid[use].sum()),
                targets=int(eligible[use].sum()),
                complete=int(i.sum()),
            )
        )
    if not len(pos) or sizes.min() < 5:
        return rows, blocks
    x = calls[:, pos].astype(float)
    p = np.exp(-np.logaddexp(0.0, -forecast[:, pos]))
    pred = p[0] - p[1]
    z = contrasts(pred, D[pos])
    actual, tails, null = randomize(x, v, strands, z, rng, n)
    delta = np.array(
        [
            x[ix[v[ix] == 0]].mean(axis=0) - x[ix[v[ix] == 1]].mean(axis=0)
            for ix in strands
        ]
    )
    d = delta.mean(axis=0)
    np.testing.assert_allclose(direct(d, z), actual, atol=1e-12)
    orient = [direct(y, z) for y in delta]
    omissions = [[] for _ in NAMES]
    for k, block in enumerate(blocks):
        i = pos // 64 == k
        if not i.any():
            continue
        block.update(
            predicted=pred[i].mean(),
            observed=d[i].mean(),
            forward=delta[0, i].mean(),
            reverse=delta[1, i].mean(),
            contribution=float(z[i, 0] @ d[i]) if z[:, 0].any() else "",
        )
        if i.all():
            continue
        zi = contrasts(pred[~i], D[pos[~i]])
        for j, val in enumerate(direct(d[~i], zi)):
            if (j < 3 and zi[:, j].any()) or (j == 3 and (~i).sum() >= 2):
                omissions[j].append(val)
    for j, r in enumerate(rows):
        if (j < 3 and not z[:, j].any()) or (j == 3 and len(pos) < 2):
            continue
        probability = (int(tails[j]) + 1) / (n + 1)
        passed = probability <= 0.05 / family
        r.update(
            status="flag" if passed else "inconclusive",
            observed=actual[j],
            forward=orient[0][j],
            reverse=orient[1][j],
            drops=len(omissions[j]),
            drop_min=min(omissions[j], default=""),
            drop_max=max(omissions[j], default=""),
            extreme=int(tails[j]),
            draws=n,
            p=probability,
            adjusted=min(1.0, probability * family),
        )
        if j == 3:
            r.update(null)
    return rows, blocks


def run(d, dest):
    dest.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(18217)
    all_rows, all_blocks, ranks = [], [], []
    for name, batch in (("initial", panel(d, False)), ("new", independent(d))):
        ranking = []
        for k, s, item in batch:
            if not s["pass"]:
                continue
            mask = logits(d, k, item)[0] if name == "initial" else profile(d, k, item)
            ranking.append(dict(region=k, **triage.endpoints(item, mask)))
            rows, blocks = one(k, item, mask, rng, DRAWS)
            all_rows.extend(dict(panel=name, **r) for r in rows)
            all_blocks.extend(dict(panel=name, **r) for r in blocks)
        _, ordered = triage.rank(ranking)
        for exclude in (0, 1):
            ranks.append(
                dict(
                    panel=name,
                    omit_rank_one=exclude,
                    first=ordered[0]["region"],
                    **triage.contrast(ordered[exclude:]),
                )
            )
    require(len(all_rows) == FAMILY, "Changed test count")
    write(dest / "regional.csv", all_rows)
    write(dest / "blocks.csv", all_blocks)
    write(dest / "remove_first.csv", ranks)
    print(
        "Exploratory regional screen",
        len(all_rows),
        "comparisons,",
        sum(r["status"] == "flag" for r in all_rows),
        "flags",
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
