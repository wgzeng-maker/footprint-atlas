"""Cross-chromosome shrinkage of group-specific spatial contrasts in the W collection."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from scan import HERE, ROOT, classify, eligibility, grid_at, load, output, require


def moments(changes):
    """Mean over distinct unordered pairs using centered group profiles.

    For k groups, sum_{i<j}(xi-xj)(yi-yj) = k sum_i (xi-xbar)(yi-ybar).
    Each input is a group by position table. Center along both axes first.
    """
    early, late = (np.asarray(v, dtype=float) for v in changes)
    require(
        early.shape == late.shape and early.ndim == 2 and len(early) >= 2,
        "Need paired profiles for two or more groups",
    )
    k = len(early)

    def center(a):
        a = a - a.mean(axis=1, keepdims=True)
        return a - a.mean(axis=0, keepdims=True)

    x, y = center(early), center(late)
    return (2 * k / (k - 1)) * np.array(
        [np.mean(x * y), np.mean(x * x), np.mean(y * y)]
    )


def edits(w, guard, reference):
    """Independently compute the three moments using all supported groups at once."""
    _, (left, right, outer, _) = grid_at(w.positions["WT"], w.changes, 192, guard)
    if min(left.sum(), right.sum(), outer.sum()) < 5:
        return

    def groups(a):
        code = classify(a, left, right, 50)
        mask = (np.arange(4)[:, None] == code).astype(float)
        counts = mask.sum(axis=1)
        return counts, (mask @ a[:, outer]) / np.maximum(1, counts)[:, None]

    stages = [slice(0, 64), slice(64, 192)]
    wt = [groups(w.draws["WT"][s]) for s in stages]
    for v, changes in w.edited.items():
        if len(changes) != 1:
            continue
        alt = [groups(w.draws[v][s]) for s in stages]
        good = np.minimum.reduce([n for n, _ in wt + alt]) >= 5
        if good.sum() < 2:
            continue
        z = moments([(b - a)[good] for (_, a), (_, b) in zip(wt, alt, strict=True)])
        row = reference.pop((guard, w.name + "-" + v))
        require(
            np.allclose(
                [z[0], 2 * z[0] - z[1]],
                [float(row["shape_alignment"]), float(row["shape_gain"])],
                rtol=1e-10,
                atol=1e-13,
            ),
            "Disagreement with pair enumeration",
        )
        yield z


def reduce_windows():
    with (ROOT / "support/provenance/recount.csv").open(newline="") as f:
        chrom = {r["window"]: r["region"].split(":")[0] for r in csv.DictReader(f)}
    with (HERE / "results/detail.csv").open(newline="") as f:
        reference = {
            (int(r["guard"]), r["region"]): r
            for r in csv.DictReader(f)
            if r["changes"] == "1"
            and r["window"].startswith("W")
            and r["support"] == "usable"
        }
    for w in eligibility.archived(load()):
        if not w.name.startswith("W"):
            continue
        for guard in (5, -1):
            z = list(edits(w, guard, reference))
            if z:
                a, e, later = np.mean(z, axis=0)
                yield dict(
                    window=w.name,
                    chromosome=chrom[w.name],
                    guard=guard,
                    edits=len(z),
                    alignment=a,
                    early=e,
                    later=later,
                )
    require(not reference, "Missing edit from spatial comparison")


def multiplier(training):
    a, e, _ = np.moveaxis(training, -1, 0)
    return np.clip(np.divide(a, e, out=np.zeros_like(a), where=e > 0), 0.0, 1.0)


def gain(test, scale):
    a, e, _ = np.moveaxis(test, -1, 0)
    return 2 * scale * a - scale**2 * e


def joint(means, n):
    """Return the two directional gains and their window-weighted mean."""
    x, y = means
    a, b = n
    gx, gy = gain(x, multiplier(y)), gain(y, multiplier(x))
    return np.array([gx, gy, (a * gx + b * gy) / (a + b)])


def summarize(rows):
    rng = np.random.default_rng(78041)
    names = ("chr8", "chr16")
    for guard in (5, -1):
        z = [
            np.array(
                [
                    [r[k] for k in ("alignment", "early", "later")]
                    for r in rows
                    if r["guard"] == guard and r["chromosome"] == name
                ]
            )
            for name in names
        ]
        n = [len(a) for a in z]
        require(min(n) >= 15, "Too few windows for the two training directions")
        require(
            sum(n) == sum(r["guard"] == guard for r in rows), "Unexpected chromosome"
        )
        mu = [a.mean(axis=0) for a in z]
        slopes = [multiplier(mu[1]), multiplier(mu[0]), ""]
        base = [m[2] for m in mu]
        raw = [gain(m, 1) for m in mu]
        base.append(np.average(base, weights=n))
        raw.append(np.average(raw, weights=n))
        g = joint(mu, n)
        boot = [
            a[rng.integers(m, size=(10000, m))].mean(axis=1)
            for a, m in zip(z, n, strict=True)
        ]
        lo, hi = np.quantile(joint(boot, n), [0.025, 0.975], axis=1)
        leave = []
        for i in range(2):
            for item in z[i]:
                sizes = list(n)
                means = list(mu)
                sizes[i] -= 1
                means[i] = (mu[i] * n[i] - item) / sizes[i]
                leave.append(joint(means, sizes))
        leave = np.array(leave)
        supported = np.all(g[:2] > 0) and lo[2] > 0 and min(leave[:, 2]) > 0
        for j, key in enumerate([*names, "combined"]):
            decision = "descriptive"
            if j == 2 and guard == 5:
                decision = "supported" if supported else "unclear"
            yield dict(
                guard=guard,
                test=key,
                windows=n[j] if j < 2 else sum(n),
                multiplier=slopes[j],
                baseline=base[j],
                raw_gain=raw[j],
                gain=g[j],
                relative=g[j] / base[j],
                lower=lo[j],
                upper=hi[j],
                omit_low=leave[:, j].min(),
                omit_high=leave[:, j].max(),
                decision=decision,
            )


def run(dest):
    rows = list(reduce_windows())
    output(dest / "shrink_windows.csv", rows)
    output(dest / "shrink.csv", list(summarize(rows)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        run(args.out)
    else:
        with TemporaryDirectory() as d:
            run(Path(d))
            for path in Path(d).glob("*.csv"):
                if path.read_bytes() != (HERE / "results" / path.name).read_bytes():
                    raise ValueError("Different result in " + path.name)
        print(
            "Recomputed held-chromosome calibration and all spatial contrast moments."
        )
