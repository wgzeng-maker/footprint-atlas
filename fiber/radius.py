"""Two exploratory post hoc checks of DNA-free localization and asymmetry."""

import argparse
from pathlib import Path
import numpy as np

from benchmark import write
from forecast import D
from holdout import independent, profile
from panel import logits, panel
from precision import bound
from regional import BATCH, groups, weights
from sources import require, cache_root

N = 499_999
FAMILY = 83 * 6
CUT = 0.05 / FAMILY
RADII = np.arange(64, 449, 64)


def local(x, pos):
    """Rows are molecules. Columns are within-radius minus outside-radius."""
    inside = D[pos, None] <= RADII[None, :]
    n = inside.sum(axis=0)
    ok = (n >= 5) & (len(pos) - n >= 5)
    n = n[ok]
    z = np.where(inside[:, ok], 1 / n, -1 / (len(pos) - n))
    return x @ z, RADII[ok]


def opposite(x, pos, pred):
    """Exactly cancel the component taking the same value at +d and -d."""
    left, right = np.where((pos[:, None] + pos[None, :] == 1024) & (pos[:, None] < 512))
    delta = pred[left] - pred[right]
    norm = np.abs(delta).sum()
    if norm < 1e-12 or len(left) < 5:
        return np.zeros(len(x)), len(left)
    return (x[:, left] - x[:, right]) @ (delta / norm), len(left)


def standard_deviation(s, v, g):
    variance = np.zeros(s.shape[1])
    for ix in g:
        a, b = np.bincount(v[ix], minlength=2)
        variance += 0.25 * (1 / a + 1 / b) * s[ix].var(axis=0, ddof=1)
    return np.sqrt(variance)


def simulate(s, v, g, rng, n):
    """Re-select the most extreme radius on each permuted dataset."""
    w = weights(v, g)
    sd = standard_deviation(s, v, g)
    z = np.divide(s, sd, out=np.zeros_like(s), where=sd > 1e-12)

    def compute(u):
        a = np.abs(u @ z)
        return np.column_stack((np.max(a[:, :-1], axis=1, initial=0), a[:, -1]))

    obs = compute(w[None, :])[0]
    extreme = np.zeros(2, dtype=int)
    for start in range(0, n, BATCH):
        size = min(n - start, BATCH)
        u = np.empty((size, len(v)))
        for ix in g:
            u[:, ix] = rng.permuted(np.broadcast_to(w[ix], (size, len(ix))), axis=1)
        extreme += np.sum(compute(u) >= obs - 1e-11, axis=0)
    return w @ s, sd, obs, extreme


def one(k, item, forecast, rng, n):
    pos = np.flatnonzero((D > 32) & (item["calls"] >= 0).all(axis=0))
    v = item["version"]
    g = groups(item["rev"])
    x = item["calls"][:, pos].astype(float)
    p = np.exp(-np.logaddexp(0.0, -forecast[:, pos]))
    loc, radii = local(x, pos)
    side, count = opposite(x, pos, p[0] - p[1])
    rows = [
        dict(region=k, method=m, complete=len(pos), options=cnt, precision="unresolved")
        for m, cnt in (("local", len(radii)), ("asymmetry", count))
    ]
    if min(np.bincount(v[ix], minlength=2).min() for ix in g) < 5:
        return rows
    s = np.column_stack((loc, side))
    diff, sd, stat, extreme = simulate(s, v, g, rng, n)
    for j, row in enumerate(rows):
        if not j:
            if not np.any(sd[:-1] > 1e-12):
                continue
            column = np.argmax(
                np.divide(
                    abs(diff[:-1]),
                    sd[:-1],
                    out=np.zeros(len(radii)),
                    where=sd[:-1] > 1e-12,
                )
            )
            row["radius"] = radii[column]
        else:
            column = -1
            if sd[-1] <= 1e-12:
                continue
        strand = [
            s[ix[v[ix] == 0], column].mean() - s[ix[v[ix] == 1], column].mean()
            for ix in g
        ]
        require(abs(np.mean(strand) - diff[column]) < 1e-10, "Orientation aggregation")
        p = (int(extreme[j]) + 1) / (n + 1)
        a, b = bound(int(extreme[j]), n, tests=166)
        row.update(
            observed=diff[column],
            forward=strand[0],
            reverse=strand[1],
            sd=sd[column],
            stat=stat[j],
            extreme=int(extreme[j]),
            draws=n,
            p=p,
            adjusted=min(1.0, p * FAMILY),
            low=a,
            high=b,
            precision="below" if b < CUT else "above" if a > CUT else "uncertain",
        )
    return rows


def run(d, dest):
    rng = np.random.default_rng(11904)
    rows = []
    for name, batch in (("initial", panel(d, False)), ("new", independent(d))):
        for k, s, item in batch:
            if not s["pass"]:
                continue
            z = logits(d, k, item)[0] if name == "initial" else profile(d, k, item)
            rows.extend(dict(panel=name, **r) for r in one(k, item, z, rng, N))
        print(name, "distance controls complete", flush=True)
    require(len(rows) == 166, "Trial count changed")
    write(dest / "radius.csv", rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
