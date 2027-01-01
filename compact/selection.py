"""Freeze alternative readouts without access to measured rates or the evaluation draws."""

import argparse
from collections import defaultdict
import numpy as np
from scipy.optimize import linear_sum_assignment

from footprint_atlas.data import files
from triage.flags import emit, require, data
from .study import OUT
from .terminal import read
from . import control


def stable(z):
    a, b = z
    return np.where(a * b > 0, np.minimum(abs(a), abs(b)), 0)


def rates(x, ij):
    """Both statistics are in units of 1/4096. Use only two 64-row search batches."""
    require(x.shape[0] == 128 and np.isin(x, [0, 1]).all(), "Search rows")
    x = x.astype(np.int64).reshape((2, 64, -1))
    ones = x.sum(1)
    i, j = ij
    a, b = ones[:, i], ones[:, j]
    both = (x.transpose(0, 2, 1) @ x)[:, i, j]
    return ((64 - a - b + 2 * both) * 64, a * b + (64 - a) * (64 - b), ones.sum(0))


def choose(positions, readable, versions, reference_list):
    """One list per method. Input masks are boolean. No original values are used."""
    require(
        readable.dtype == bool and readable.shape[1] == len(positions),
        "Need a readability mask",
    )
    k = len(reference_list)
    i, j = ij = np.triu_indices(len(positions), 1)
    x, y = positions[i], positions[j]
    known = readable.astype(np.int64)
    count = (known.T @ known)[ij]
    all_pairs = list(zip(x.tolist(), y.tolist(), strict=True))
    base, ind, frequency = rates(versions["WT"], ij)
    original = stable(base - ind)
    peaks = np.full(len(i), -1)
    totals = peaks.copy()
    for t, calls in sorted(versions.items()):
        if t == "WT":
            continue
        p = int(t[1:-1])
        valid = (abs(x - p) > 5) & (abs(y - p) > 5)
        q, u, _ = rates(calls, ij)
        peaks[valid] = np.maximum(peaks, stable(q - base))[valid]
        totals[valid] = np.maximum(totals, stable(u - ind))[valid]
    valid = (count >= 20) & (peaks >= 0)
    eligible = np.flatnonzero(valid)
    lookup = {all_pairs[t]: int(t) for t in eligible}
    display = np.array([lookup[p] for p in reference_list])
    require(len(set(display)) == k and len(eligible) >= 2 * k, "Could not match")

    def order(v):
        return eligible[
            np.lexsort((y[eligible], x[eligible], -count[eligible], -v[eligible]))[:k]
        ]

    features = np.column_stack(
        [
            np.log2(y - x),
            count / len(known) * 10,
            np.minimum(frequency[i], frequency[j]) / 128 * 10,
            np.maximum(frequency[i], frequency[j]) / 128 * 10,
        ]
    )
    pool = np.setdiff1d(eligible, display, assume_unique=True)
    costs = ((features[display][:, None, :] - features[pool][None, :, :]) ** 2).sum(-1)
    left, right = linear_sum_assignment(costs)
    require(np.array_equal(left, np.arange(k)), "Matching failed")
    lists = dict(
        display=display,
        coverage=order(count),
        original=order(original),
        totals=order(totals),
        peak=order(peaks),
        matched=pool[right],
    )
    for key, ids in lists.items():
        require(len(set(ids)) == k, "Invalid list")
        for rank, z in enumerate(ids, 1):
            a, b = all_pairs[z]
            yield dict(
                method=key,
                rank=rank,
                left=a,
                right=b,
                eligible=len(eligible),
                readable=int(count[z]),
                n=len(known),
                lower=int(min(frequency[i[z]], frequency[j[z]])),
                higher=int(max(frequency[i[z]], frequency[j[z]])),
                original=int(original[z]),
                totals=int(totals[z]),
                peak=int(peaks[z]),
            )


def nominees():
    shown = {
        w["name"]: [tuple(p) for p in w["selected"]]
        for w in read()["windows"]
        if w["selected"]
    }
    for w in files("archive"):
        if w.name not in shown:
            continue
        tags = ["WT"] + [t for t, z in w.edits.items() if len(z) == 1]
        require(
            all(np.array_equal(w.positions[t], w.positions["WT"]) for t in tags),
            "Grid changed",
        )
        calls = {t: w.predictions[t][64:192] for t in tags}
        for v in choose(w.positions["WT"], w.measured["WT"] >= 0, calls, shown[w.name]):
            yield dict(window=w.name, **v)


def fit(name, runner, write):
    sample = defaultdict(dict)
    for r in data(OUT / "nominees.csv"):
        sample[r["window"]][int(r["left"]), int(r["right"])] = int(r["readable"])
    blocks = list(files("archive"))
    chrom = {
        r["window"]: r["region"].split(":")[0]
        for r in data(OUT.parents[1] / "support/provenance/recount.csv")
    }
    targets = defaultdict(dict)
    for w in blocks:
        for (i, j), n in sample[w.name].items():
            a, b = np.searchsorted(w.positions["WT"], [i, j])
            x = w.measured["WT"][:, [a, b]]
            z = x[(x >= 0).all(1)]
            require(len(z) == n and n >= 20, "Pair depth differs")
            q = w.predictions["WT"][:64, [a, b]]
            u, v = map(int, q.sum(0))
            targets[w.name][i, j] = dict(
                readable=n,
                agree=int((z[:, 0] == z[:, 1]).sum()),
                product=u * v + (64 - u) * (64 - v),
                direct=int((q[:, 0] == q[:, 1]).sum()),
            )
    known = {
        (r["window"], int(r["left"]), int(r["right"])): r
        for r in data(OUT / (name + "_pairs.csv"))
    }
    scores = []
    for kind, r in runner(blocks, chrom, targets):
        if kind != "forecast":
            continue
        w, i, j = r["window"], r["left"], r["right"]
        if (w, i, j) in known:
            require(
                {k: str(v) for k, v in r.items()} == known.pop((w, i, j)),
                "Original display changed",
            )
        scores.append(dict(**r, chrom=chrom[w], **targets[w][i, j]))
    require(
        not known and len(scores) == sum(map(len, sample.values())), "Incomplete scores"
    )
    emit("nominees_" + name + ".csv", scores, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--trees", action="store_true")
    args = p.parse_args()
    if args.trees:
        from .trees import by_window, threadpool_limits

        with threadpool_limits(limits=1):
            fit("tree", by_window, args.write)
    else:
        emit("nominees.csv", list(nominees()), args.write, OUT)
        fit("control", control.by_window, args.write)
