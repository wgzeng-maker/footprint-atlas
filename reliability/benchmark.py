"""Challenge long-run links by hiding measured values. Stream one region at a time."""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import numpy as np

import decisions
from logic import APART, GATES, TOGETHER, Analysis, bounds
from project import OUT, panel, pinned, seed
from records import DATA, FILES_BY_GROUP, read

MODES = ("native", "donor", "context")
EPS = 1e-12
FIELDS = ("group", "region", "chrom", "source_split")
POP = (
    "evaluated",
    "min_empty",
    "ref_double",
    "ref_join",
    "parent_min",
    "parent_max",
    "ordered_width",
    "gap_width",
    "width",
    "gain_ordered",
    "gain_gap",
    "positive_ordered",
    "positive_gap",
    "large_ordered",
    "large_gap",
    "resolved",
    "majority_ordered",
    "majority_gap",
    "unsafe_two",
    "two_miss",
    "global_defined",
    "global_miss",
    "exact_miss",
    "local_extra_split",
    "gap_extra_split",
    "extrema_outside",
    "stable_population",
)
SAFES = ("two_flanks", "twice", "sharp")
UNKNOWN_NATIVE = {
    "reference",
    "original_double",
    "correct_lost",
    "reads_correct_lost",
    "reads_reference",
    "switched",
    "missed_separator",
    "lost_double",
    "two_miss",
    "exact_miss",
    "global_miss",
    "reads_wrong",
    "ref_double",
    "ref_join",
    *(k + "_wrong" for k in GATES),
}


def report(row):
    if row["mode"] != "native":
        return row
    if any(row[k] not in (0, "0", None, "") for k in UNKNOWN_NATIVE):
        raise AssertionError("Attempted to score unknown native outcomes")
    return row | dict.fromkeys(UNKNOWN_NATIVE)


def pairs(p):
    i, j = np.triu_indices(len(p), k=2)
    distance = p[j] - p[i]
    ok = (distance >= 20) & (distance <= 250)
    return i[ok], j[ok]


def cycle(w):
    order = np.random.default_rng(seed(w.key)).permutation(len(w.x))
    other = np.empty_like(order)
    other[order] = np.roll(order, -1)
    if (other == np.arange(len(other))).any():
        raise ValueError("Self donor")
    return other


def hidden(w, mode):
    if mode == "native":
        return w.x
    if mode == "donor":
        observed = w.x[cycle(w)] >= 0
    elif mode == "context":
        observed = w.gc[None, :]
    else:
        raise ValueError(mode)
    return np.where(observed, w.x, -1)


def chunks(w, mode, capacity=100000):
    i, j = pairs(w.p)
    if mode == "context":
        ok = w.gc[i] & w.gc[j]
        i, j = i[ok], j[ok]
    size = max(1, capacity // len(w.x))
    for u in range(0, len(i), size):
        yield i[u : u + size], j[u : u + size]


def population(z, ref, use, n):
    """One entry per candidate pair. Do not reselect the cohort after erasure."""
    f = bounds(z, use)
    if use is None:
        full = np.full_like(f["parent_min"], n)
        count = f["parent_min"]
        joint = np.zeros_like(count)
    else:
        full = use.sum(0)
        count = (use & (ref > 0)).sum(0)
        joint = (use & (ref == TOGETHER)).sum(0)
    ok = (full >= 20) & (count >= 10)
    g = {k: a[ok] for k, a in f.items()}
    g.update(n=full[ok], b=count[ok], s=joint[ok])
    y = g["s"] / g["b"] if use is not None else None
    if use is not None and ((g["b"] < g["parent_min"]) | (g["b"] > g["parent_max"])).any():
        raise AssertionError("Original membership outside possible group sizes")
    if (g["parent_max"] < 10).any() or not np.isfinite(g["lo"] + g["hi"]).all():
        raise AssertionError("Undefined selected target")
    return ok, g, y


def metrics(g, y):
    lower, upper = g["lo"], g["hi"]
    first, last = g["ext_low"], g["ext_high"]
    finite = np.isfinite(first) & np.isfinite(last)
    if y is not None:
        outside = (y < lower - EPS) | (y > upper + EPS)
        if outside.any():
            raise AssertionError("An observed proportion escaped the exact interval")
        two_miss = int((y < g["two"] - EPS).sum())
        global_miss = int((finite & ((y < first - EPS) | (y > last + EPS))).sum())
    else:
        two_miss = global_miss = 0
    v = dict(
        evaluated=len(lower),
        min_empty=(g["parent_min"] == 0).sum(),
        ref_double=g["b"].sum() if y is not None else 0,
        ref_join=g["s"].sum() if y is not None else 0,
        parent_min=g["parent_min"].sum(),
        parent_max=g["parent_max"].sum(),
        width=(upper - lower).sum(),
        resolved=((upper < 0.5) | (lower > 0.5)).sum(),
        unsafe_two=(g["two"] > lower + EPS).sum(),
        two_miss=two_miss,
        global_defined=finite.sum(),
        global_miss=global_miss,
        exact_miss=0,
        local_extra_split=(g["split_max"] - g["end_split_max"]).sum(),
        gap_extra_split=(g["gap_split_max"] - g["split_max"]).sum(),
        extrema_outside=(finite & ((lower < first - EPS) | (upper > last + EPS))).sum(),
        stable_population=(upper - lower <= EPS).sum(),
    )
    for key in ("ordered", "gap"):
        gain = lower - g[key]
        v[key + "_width"] = (upper - g[key]).sum()
        v["gain_" + key] = gain.sum()
        v["positive_" + key] = (gain > EPS).sum()
        v["large_" + key] = (gain >= 0.05 - EPS).sum()
        v["majority_" + key] = ((lower > 0.5) & (g[key] <= 0.5)).sum()
    if v.keys() != set(POP):
        raise AssertionError("Unexpected fields")
    return v


def examples(best, w, i, j, g, y):
    if not len(i):
        return
    scores = {"gain_gap": g["lo"] - g["gap"]}
    if y is not None:
        scores["global_miss"] = np.maximum(y - g["ext_high"], g["ext_low"] - y)
        scores["two_miss"] = g["two"] - y
    for k, a in scores.items():
        idx = int(np.argmax(np.where(np.isfinite(a), a, -np.inf)))
        val = a[idx]
        if not np.isfinite(val) or val <= best.get(k, {}).get("value", EPS):
            continue
        record = dict(reason=k, value=val, left=int(w.p[i[idx]]), right=int(w.p[j[idx]]))
        for key, values in g.items():
            name = key if key not in ("s", "b") else "ref_" + key
            record[name] = (
                values[idx]
                if np.isfinite(values[idx]) and (key not in ("s", "b") or y is not None)
                else None
            )
        record["reference"] = None if y is None else y[idx]
        best[k] = record


def flags(w, mode):
    return {k: w.info[k] for k in FIELDS} | {"mode": mode}


def score(w, mode, base, capacity=100000, secondary=None):
    if secondary is not None:
        extra = decisions.RegionCheck()
    raw = hidden(w, mode)
    obj = base if mode == "native" else Analysis(raw, w.p)
    n = len(raw)
    touched = {
        key: np.zeros(n, bool)
        for key in ("reference", "offers", "wrong", "certain", "ambiguous", "correct_lost")
    }
    tot = Counter(
        dict(
            reads=n,
            sites=len(w.p),
            observed=(raw >= 0).sum(),
            removed=(raw != w.x).sum(),
            pairs=0,
            reference=0,
            original_double=0,
            correct_lost=0,
            switched=0,
            joined_proposals=0,
            split_proposals=0,
            missed_separator=0,
            lost_double=0,
        )
    )
    for k in GATES:
        tot[k] = tot[k + "_wrong"] = 0
    for key in POP:
        tot[key] = 0
    best = {}
    for i, j in chunks(w, mode, capacity):
        z, q = obj.evidence(i, j)
        pred, masks = obj.claims(i, j, z, q)
        tot["pairs"] += len(i)
        offer = masks["paper"]
        ref = use = None
        if mode != "native":
            use = base.label.complete(i, j)
            ref = base.label.classes(i, j)
            if (use & ((ref < z.low) | (ref > z.high) | ((ref == APART) & ~z.split_real))).any():
                raise AssertionError("Recorded category is not supported")
            tot["reference"] += use.sum()
            tot["original_double"] += (use & (ref > 0)).sum()
            touched["reference"] |= use.any(1)
            offer = offer & use
            bad = offer & (ref != pred)
            wrong_split = bad & (ref == TOGETHER)
            if wrong_split.any():
                raise AssertionError("Hiding a mark created a known zero")
            lost = offer & ~masks["sharp"] & ~bad
            tot["correct_lost"] += lost.sum()
            tot["switched"] += (bad & (ref > 0)).sum()
            tot["missed_separator"] += (bad & (ref == APART)).sum()
            tot["lost_double"] += (bad & (ref == 0)).sum()
            touched["wrong"] |= bad.any(1)
            touched["correct_lost"] |= lost.any(1)
        touched["offers"] |= offer.any(1)
        touched["certain"] |= (offer & masks["sharp"]).any(1)
        touched["ambiguous"] |= (offer & ~masks["sharp"]).any(1)
        tot["joined_proposals"] += (offer & (pred == TOGETHER)).sum()
        tot["split_proposals"] += (offer & (pred == APART)).sum()
        for k, accept in masks.items():
            tot[k] += (accept & offer).sum()
            if use is not None:
                tot[k + "_wrong"] += (accept & bad).sum()

        ok, g, y = population(z, ref, use, n)
        tot.update(metrics(g, y))
        examples(best, w, i[ok], j[ok], g, y)
        if secondary is not None:
            extra.update(w, i, j, z, use, ok, g, y, pred, masks)
    if secondary is not None:
        extra.collect(w, secondary, flags(w, mode))
    if any(tot[k + "_wrong"] for k in SAFES):
        raise AssertionError("A guaranteed claim failed")
    if mode != "native" and tot["paper"] - tot["sharp"] != tot["paper_wrong"] + tot["correct_lost"]:
        raise AssertionError("Incorrect rejection ledger")
    for key, u in touched.items():
        tot["reads_" + key] = u.sum()
    return flags(w, mode) | dict(tot), [flags(w, mode) | eg for eg in best.values()]


def evaluate(w, capacity=100000, secondary=None):
    base = Analysis(w.x, w.p)
    for mode in MODES:
        yield score(w, mode, base, capacity, secondary)


def scan(group, inputs=DATA, out=OUT, limit=None):
    pinned()
    rows = []
    cases = []
    secondary = decisions.ledger()
    for n, w in enumerate(read(inputs / (group + ".bin.gz"))):
        if limit is not None and n >= limit:
            break
        if w.info["group"] != group:
            raise ValueError("Wrong data file")
        for row, detail in evaluate(w, secondary=secondary):
            rows.append(row)
            cases.extend(detail)
        if n % 100 == 99:
            print(group, n + 1, "regions complete", flush=True)
    print(group, len(rows) // 3, "regions", len(cases), "examples", flush=True)
    panel.save(out / (group + ".csv.gz"), map(report, rows))
    panel.save(out / (group + "_cases.csv.gz"), cases)
    decisions.save(group, secondary, out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--inputs", type=Path, default=DATA)
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--limit", type=int, help="Smoke test in an alternate output directory")
    args = cli.parse_args()
    if args.limit is not None and (args.limit < 1 or args.out.resolve() == OUT.resolve()):
        cli.error("Use a positive limit and a separate --out for a smoke test")
    scan(**vars(args))
