"""What allele differences can be seen without a neural network?"""

import argparse
from fractions import Fraction
from math import comb
from pathlib import Path
import sys

import numpy as np

from benchmark import write
from panel import panel
from sources import cache_root, require

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "replication"))
from conditional import condition  # noqa: E402

LEVEL = Fraction(1, 60)
REPEATS = 9999


def site_tests(row):
    """Fisher conditioning for two groups. Use doubled inclusive tails."""
    a, b, c, d = map(int, row)
    total = b + d
    lo = max(0, total - a - b)
    hi = min(c + d, total)
    pmf = [comb(c + d, i) * comb(a + b, total - i) for i in range(lo, hi + 1)]
    k = d - lo
    return [
        min(Fraction(1), Fraction(2 * min(z), sum(pmf)))
        for z in [(sum(pmf[: k + 1]), sum(pmf[k:])), (pmf[0], pmf[-1])]
    ]


def pair_tests(row):
    h = condition(tuple(map(int, row[:4])), tuple(map(int, row[4:])))
    return [
        min(Fraction(1), 2 * min(h.tail(-1, end), h.tail(1, end)))
        for end in (False, True)
    ]


def mass_side(up, down):
    """Move one observation at a time, multiplying ratios of table counts.

    For positive steps the 'up' cells each increase and the 'down' cells
    decrease. At step t, multiply by prod(down-t+1) / prod(up+t).
    All weights are relative to the observed table's unit weight.
    """
    limits = down.min(axis=0).astype(int)
    mass = np.zeros(up.shape[1])
    current = np.ones_like(mass)
    limit = int(limits.max(initial=0))
    for t in range(limit):
        # Narrow the remaining work once most tables reach their endpoint.
        if t == 0:
            idx = np.flatnonzero(limits > 0)
        else:
            idx = idx[limits[idx] > t]
        ratio = (down[0, idx] - t) / (up[0, idx] + t + 1)
        for i in range(1, len(up)):
            ratio *= (down[i, idx] - t) / (up[i, idx] + t + 1)
        current[idx] *= ratio
        mass[idx] += current[idx]
    return mass, current


def tails(cells):
    """Batched evaluation of fixed-margin laws, checked against integer weights."""
    x = np.asarray(cells)
    require(
        x.ndim == 2
        and x.shape[1] in (4, 8)
        and np.issubdtype(x.dtype, np.integer)
        and np.all(x >= 0)
        and np.all(x.sum(axis=1) <= 500),
        "Unsupported table",
    )
    take = (0, 3) if x.shape[1] == 4 else (1, 2, 4, 7)
    give = (1, 2) if x.shape[1] == 4 else (0, 3, 5, 6)
    up = x[:, take].T.astype(float)
    down = x[:, give].T.astype(float)
    positive, top = mass_side(up, down)
    negative, bottom = mass_side(down, up)
    total = positive + negative + 1
    p = np.minimum(1, 2 * (1 + np.minimum(positive, negative)) / total)
    possible = np.minimum(1, 2 * np.minimum(top, bottom) / total)
    require(
        np.all((possible > 0) & (possible <= p + 1e-12) & np.isfinite(p)),
        "Tail outside support",
    )
    return p, possible


def tables(item, kind):
    """Return positions and all co-observed cells for one region."""
    calls = item["calls"]
    observed = calls >= 0
    mask = observed.any(axis=0)
    pos = np.flatnonzero(mask)
    blocks = []
    for v in (0, 1):
        c = calls[item["version"] == v][:, mask]
        o = (c == 0).astype(float)
        p = (c == 1).astype(float)
        if kind == "site":
            blocks.extend((o.sum(axis=0), p.sum(axis=0)))
        else:
            op = o.T @ p
            blocks.extend([o.T @ o, op, op.T, p.T @ p])
    if kind == "site":
        pairs = pos[:, None]
        cells = np.column_stack(blocks)
    else:
        ix = np.triu_indices(len(pos), 1)
        pairs = np.column_stack((pos[ix[0]], pos[ix[1]]))
        cells = np.column_stack([x[ix] for x in blocks])
    keep = (
        cells.reshape(len(pairs), 2, 2 if kind == "site" else 4).sum(axis=2) >= 20
    ).all(axis=1)
    return pairs[keep], cells[keep].astype(np.int64)


def randomization(item, rng, repeats=REPEATS):
    """Molecule-wise label permutation. Only columns complete on every read."""
    calls = item["calls"]
    dense = calls[:, (calls >= 0).all(axis=0)].astype(float)
    require(dense.shape[1] > 0, "No complete positions")
    v = item["version"]
    weights = np.where(v == 0, 1 / (v == 0).sum(), -1 / (v == 1).sum())
    assignments = np.tile(weights, (repeats + 1, 1))
    for r in (0, 1):
        ix = np.flatnonzero(item["rev"] == r)
        assignments[1:, ix] = rng.permuted(assignments[1:, ix], axis=1)
    # Evaluate mean squared frequency differences by a small Gram matrix.
    kernel = dense @ dense.T / dense.shape[1]
    scores = ((assignments @ kernel) * assignments).sum(axis=1)
    expected = np.mean((dense[v == 0].mean(axis=0) - dense[v == 1].mean(axis=0)) ** 2)
    require(abs(scores[0] - expected) < 1e-12, "Wrong permutation statistic")
    return dense.shape[1], scores


def local(key, item, kind, cutoff):
    pos, cells = tables(item, kind)
    require(len(cells) > 0, "No qualified tables")
    exact = site_tests if kind == "site" else pair_tests
    p, bound = tails(cells)
    # Check minima, calls on either decision boundary and regularly spaced controls.
    ix = np.unique(
        np.r_[
            p.argmin(),
            bound.argmin(),
            np.arange(0, len(cells), 1024),
            np.flatnonzero(
                (p <= float(cutoff) * 1.0001) | (abs(bound / float(cutoff) - 1) < 1e-6)
            ),
        ]
    )
    hit = p <= float(cutoff)
    feasible = bound <= float(cutoff)
    for j in ix:
        x, y = exact(cells[j])
        require(
            np.allclose([float(x), float(y)], [p[j], bound[j]], atol=0, rtol=2e-11),
            "Recurrence and exact table counts disagree",
        )
        hit[j] = x <= cutoff
        feasible[j] = y <= cutoff
    summary = dict(
        region=key,
        level=kind,
        eligible=len(p),
        feasible=int(feasible.sum()),
        passed=int(hit.sum()),
        minimum=float(p.min()),
        floor=float(bound.min()),
        audited=len(ix),
    )
    # Publish offsets from the focal base, never genomic coordinates or read IDs.
    detail = []
    for j in np.unique(np.r_[p.argmin(), np.flatnonzero(hit)]):
        detail.append(
            dict(
                region=key,
                level=kind,
                left=int(pos[j, 0]) - 512,
                right="" if kind == "site" else int(pos[j, 1]) - 512,
                passed=int(hit[j]),
                p=float(p[j]),
                cell_counts="|".join(map(str, cells[j])),
            )
        )
    return summary, detail


def run(d, dest):
    dest.mkdir(parents=True, exist_ok=True)
    items = [(k, r) for k, s, r in panel(d, False) if s["pass"]]
    require(len(items) >= 24, "Insufficient regions")
    sizes = {
        kind: sum(len(tables(item, kind)[0]) for _, item in items)
        for kind in ("site", "pair")
    }
    rng = np.random.default_rng(5803)
    stats = []
    panel_scores = []
    summary = []
    detail = []
    for key, item in items:
        n, arr = randomization(item, rng)
        panel_scores.append(arr)
        stats.append(
            dict(
                region=key,
                complete_positions=n,
                score=arr[0],
                shuffle_mean=arr[1:].mean(),
            )
        )
        for kind in sizes:
            row, extremes = local(key, item, kind, LEVEL / sizes[kind])
            summary.append(row)
            detail.extend(extremes)
    result = np.mean(panel_scores, axis=0)
    rows = [
        dict(
            level="panel",
            tests=1,
            threshold=float(LEVEL),
            observed=result[0],
            shuffle_mean=result[1:].mean(),
            p=(1 + np.sum(result[1:] >= result[0] - 1e-14)) / (REPEATS + 1),
        )
    ]
    for kind, n in sizes.items():
        group = [r for r in summary if r["level"] == kind]
        require(n == sum(r["eligible"] for r in group), "Test denominator changed")
        rows.append(
            dict(
                level=kind,
                tests=n,
                threshold=float(LEVEL / n),
                p=min(r["minimum"] for r in group),
                feasible=sum(r["feasible"] for r in group),
                passed=sum(r["passed"] for r in group),
                regions_passing=sum(r["passed"] > 0 for r in group),
            )
        )
    write(dest / "observed.csv", rows)
    write(dest / "permutations.csv", stats)
    write(dest / "local.csv", summary)
    write(dest / "local_examples.csv", detail)
    print("Checked", sizes, "from", len(items), "regions")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
