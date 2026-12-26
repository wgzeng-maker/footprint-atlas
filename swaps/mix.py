"""Does stratifying by other marks explain the selected readout contrasts?"""

import argparse
from itertools import product
from collections import Counter
import numpy as np

from footprint_atlas.mark_links import overlap
from patches.tables import data, emit, require
from . import links, neighbors, neighbor_counts, pairs, baseline

METHODS = ("unmatched", "two", "four", "eight", "complete", "internal", "combined")
LEVELS = ("0", "480")
GROUPS = ("base_wt", "base_alt", "later_wt", "later_alt")


def decode(r):
    slots = (int(r["slot"]), int(r["target"]))
    outer = tuple(p for j in pairs.STEPS if j not in slots for p in pairs.edge(j))
    require(pairs.words(outer) == r["outside"], "Wrong context")
    flat = Counter()
    prior = -1
    for entry in r["cells"].split("|"):
        index, w = map(int, entry.split("."))
        score, word = divmod(index, 81)
        n, u = divmod(score, 15)
        require(prior < index and 0 <= u <= n <= 14 and w > 0, "Bad context code")
        prior = index
        flat[n, u, word] = w
    require(sum(flat.values()) == int(r["total"]), "Wrong depth")
    return flat


def stored():
    def key(r):
        return tuple(
            r[k] for k in ("level", "rep", "view", "background", "sites", "target")
        )

    old = {key(r): r for r in data(neighbor_counts.WIDE)}
    found = {}
    for r in data(neighbor_counts.OUTSIDE):
        before = old[key(r)]
        require(
            all(r[k] == before[k] for k in before if k != "cells"), "Different sample"
        )
        h = decode(r)
        z = [0] * 81
        for (_, _, word), n in h.items():
            z[word] += n
        require(
            pairs.words(z) == before["cells"], "Other edges changed four-probe counts"
        )
        k = (int(r["slot"]), *key(r))
        require(k not in found, "Duplicate context")
        found[k] = h
    require(len(found) == 32, "Wrong number of contexts")
    return found


def group(method, n, u, b, c):
    if method == "unmatched":
        return 0
    if method == "complete":
        return u if n == 14 else None
    if method == "internal":
        return b * 3 + c
    size = {"combined": 4, "two": 2, "four": 4, "eight": 8}[method]
    g = min(size - 1, u * size // n) if n >= 7 else size
    return g if method != "combined" else 9 * g + b * 3 + c


def panel(sets, method):
    # Each column of this tensor refers to the same stratum in all four tables.
    bins = Counter()
    for i, h in enumerate(sets):
        for (n, u, j), count in h.items():
            a, b, c, d = neighbors.WORDS[j]
            if a == 2 or d == 2:
                continue
            v = group(method, n, u, b, c)
            if v is not None:
                bins[i, v, 2 * a + d] += count
    keys = sorted({v for i, v, j in bins})
    return np.array(
        [[[bins[i, v, j] for j in range(4)] for v in keys] for i in range(4)]
    )


def within(t):
    n = t.sum(-1)
    q = t / np.maximum(1, n[..., None])
    x = q[..., 2] + q[..., 3]
    y = q[..., 1] + q[..., 3]
    return n, x, y


def fit(t):
    """One common strength on the *other* replicate, with each context's own margins."""
    n, x, y = within(t)
    joint = t[..., 3].sum()
    lo, hi = -40.0, 40.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if (n * overlap(x, y, mid)).sum() < joint:
            lo = mid
        else:
            hi = mid
    require(
        abs((n * overlap(x, y, mid)).sum() - joint) < 1e-7 and abs(mid) < 39.99,
        "Unidentified common odds",
    )
    return mid


def predict(t, strength):
    n, x, y = within(t)
    z = overlap(x, y, strength)
    cells = np.stack((1 - x - y + z, y - z, x - z, z), axis=-1)
    h = (cells * n[..., None]).sum(1)
    expected = t.sum(1)
    require(
        h.min() > -1e-7
        and np.allclose(
            h[:, [1, 2]] + h[:, 3, None], expected[:, [1, 2]] + expected[:, 3, None]
        ),
        "Forecast changed margins",
    )
    return h


def match(t):
    n = t.sum(-1)
    depth = n.sum(1, keepdims=True)
    require(depth.min() > 0, "A group has no jointly readable reads")
    common = (n / depth).min(0)
    mass = common.sum()
    require(0 < mass <= 1 + 1e-12, "No shared context")
    q = t / np.maximum(1, n[..., None])
    return (q * (common / mass)[None, :, None]).sum(1) * depth, mass


def effects(h):
    require(
        h.shape == (4, 4) and h.min() > -1e-7 and h.sum(-1).min() > 0,
        "Invalid target tables",
    )
    a, b, c, d = (h + 0.5).T
    values = np.log(a * d / (b * c))
    z = h[:, 3] / h.sum(1)
    return values, z


def net(v):
    return (v[3] - v[2]) - (v[1] - v[0])


def diagnostics(train, test):
    shared = fit(train)
    raw = test.sum(1)
    reweighted, mass = match(test)
    outcomes = dict(
        raw=raw,
        matched=reweighted,
        product=predict(test, 0),
        shared=predict(test, shared),
    )
    summary = dict(common=links.fmt(mass), pooled_log=links.fmt(shared))
    rows = [dict(group=k, n=int(raw[i].sum())) for i, k in enumerate(GROUPS)]
    z = effects(raw)[1]
    for label, h in outcomes.items():
        logs, joints = effects(h)
        summary[label + "_log"] = links.fmt(net(logs))
        summary[label + "_joint"] = links.fmt(net(joints))
        summary[label + "_mae"] = links.fmt(np.abs(joints - z).mean())
        for i, q in enumerate(rows):
            q[label + "_joint"] = links.fmt(joints[i])
            q[label + "_log"] = links.fmt(logs[i])
    return summary, rows


def scan(samples):
    rows = []
    details = []
    for (b, k, t), view in product(neighbors.HITS, baseline.VIEWS):
        for method in METHODS:
            groups = []
            for r in baseline.REPS:
                groups.append(
                    panel(
                        [
                            samples[k, time, r, view, str(b), str(count), str(t)]
                            for time, count in product(LEVELS, (k - 1, k))
                        ],
                        method,
                    )
                )
            for j, r in enumerate(baseline.REPS):
                spec = dict(
                    background=b, slot=k, target=t, view=view, method=method, rep=r
                )
                q, aux = diagnostics(groups[1 - j], groups[j])
                rows.append(dict(**spec, **q))
                details.extend(dict(**spec, **a) for a in aux)
    return rows, details


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows, details = scan(stored())
    emit("context_check.csv", rows, args.write, pairs.OUT)
    emit("context_forecasts.csv", details, args.write, pairs.OUT)


if __name__ == "__main__":
    main()
