"""Thin previously recorded grids, using measurements only to score the lost data."""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import numpy as np

from benchmark import EPS, flags, pairs
from decisions import half
from logic import APART, TOGETHER, Label, divide
from project import OUT, Grid, Rules, panel, pinned, seed
from readout import Links
from records import DATA, FILES_BY_GROUP, read

TESTS = ("context", "random")
STRATA = (
    "all",
    "removed_inside",
    "none_removed_inside",
    "adjacent",
    "nonadjacent",
    "gap_0_14",
    "gap_15_29",
    "gap_30_59",
    "gap_60_plus",
)
CUTOFFS = (60, 70, 80)
BREAKS = (5, 10, 15, 20, 30)


def retained(w, mode):
    if mode == "context":
        return w.gc.copy()
    if mode != "random":
        raise ValueError("Unknown mask")
    rng = np.random.default_rng(seed("thinning/" + w.key))
    out = np.zeros(len(w.p), bool)
    out[rng.permutation(len(out))[: int(w.gc.sum())]] = True
    return out


def frequency(q, use):
    def n(a):
        return (a & use).sum(0)

    join = n(q.same_must)
    split = n(q.split_can)
    max_join = n(q.same_can)
    min_split = n(q.split_must)
    least = n(q.both_must)
    most = n(q.both_can)
    lo = np.where(most > 0, divide(join, join + split, 1), np.nan)
    hi = np.where(most > 0, divide(max_join, max_join + min_split, 0), np.nan)
    return lo, hi, least, most


def repeats(w, chosen):
    if chosen is None:
        return None
    left, right = int(chosen["left"]), int(chosen["right"])
    i, j = np.searchsorted(w.p, [left, right])
    if w.p[i] != left or w.p[j] != right:
        raise AssertionError("Unknown selected coordinate")
    gap = np.diff(w.p[i : j + 1]) - 1
    row = flags(w, "native") | dict(
        left=left,
        right=right,
        status=chosen["status"],
        gap=int(gap.max()),
        span=right - left,
        interior=j - i - 1,
    )
    test = ~half(w)
    for cut in CUTOFFS:
        q = Grid(w.x, w.p, Rules(cut, 50)).at([i], [j])
        lo, hi, mn, mx = [v.item() for v in frequency(q, test)]
        valid = mn >= 10 and test.sum() >= 20
        outcome = (
            "too_few"
            if not valid
            else ("joined" if lo > 0.5 else ("separate" if hi < 0.5 else "uncertain"))
        )
        row.update(
            {
                f"low_{cut}": lo if mx else None,
                f"high_{cut}": hi if mx else None,
                f"min_{cut}": mn,
                f"max_{cut}": mx,
                f"status_{cut}": outcome,
            }
        )
    expected = dict(
        both="joined",
        exact_only="joined",
        reversed="separate",
        undecided="uncertain",
        too_few="too_few",
    )
    if row["status_70"] != expected[chosen["status"]]:
        raise AssertionError("Did not reproduce 70 bp decision on fixed rows")
    return row


def groups(gap, i, j, si, sj):
    any_lost = j - i > sj - si
    return (
        np.ones(len(gap), bool),
        any_lost,
        ~any_lost,
        sj - si == 1,
        sj - si > 1,
        gap < 15,
        (gap >= 15) & (gap < 30),
        (gap >= 30) & (gap < 60),
        gap >= 60,
    )


def largest(p, i, j):
    # Pairs are ordered by increasing left then right column.
    spans = np.diff(p) - 1
    lengths = np.maximum.accumulate(
        np.where(np.arange(len(p))[:, None] <= np.arange(len(spans)), spans, -1), axis=1
    )
    return lengths[i, j - 1]


def find_example(best, w, mode, hold, i, j, si, sj, gaps, miss):
    any_missed = miss.any(0)
    if not any_missed.any():
        return best
    options = np.flatnonzero(any_missed)
    # Favor an example with at least one other observed internal protection mark.
    chosen = min(
        options, key=lambda k: (sj[k] - si[k] == 1, gaps[k], w.p[j[k]] - w.p[i[k]], i[k], j[k])
    )
    r = int(np.flatnonzero(miss[:, chosen])[0])
    a, b = int(i[chosen]), int(j[chosen])
    rank = (bool(sj[chosen] - si[chosen] == 1), int(gaps[chosen]), int(w.p[b] - w.p[a]), a, b, r)
    if best and rank >= best[0]:
        return best
    x = w.x[r, a : b + 1]
    keep = hold[a : b + 1]
    if np.any(x < 0) or (x[keep] != 1).any() or not (x[~keep] == 0).any():
        raise AssertionError("Example does not exhibit a lost zero")
    result = flags(w, mode) | dict(
        row=int(w.index[r]),
        left=w.p[a],
        right=w.p[b],
        interior_remaining=sj[chosen] - si[chosen] - 1,
        gap=gaps[chosen],
        positions=panel.pack(w.p[a : b + 1]),
        full="".join("oP"[v] for v in x),
        sparse="".join("oP"[v] if retain else "-" for v, retain in zip(x, keep)),
    )
    return rank, result


def count_columns(use, ref, proposed, cert, sparse, padded, pad_label, pi, pj):
    a = use & (proposed > 0)
    safe = use & cert
    mistake = safe & (ref != proposed)
    missed = mistake & (ref == APART)
    if (mistake & (ref == TOGETHER)).any():
        raise AssertionError("Lost calls cannot create a known zero")
    lifted = (padded.same_must & (proposed == TOGETHER)) | (padded.split_must & (proposed == APART))
    supported = safe & lifted
    pad_prediction = pad_label.classes(pi, pj)
    pad_claim = use & (pad_prediction > 0) & ((pad_label.x >= 0).sum(1)[:, None] >= 3)
    pad_safe = pad_claim & (
        ((pad_prediction == TOGETHER) & padded.same_must)
        | ((pad_prediction == APART) & padded.split_must)
    )
    if (mistake & lifted).any() or (pad_safe & (pad_prediction != ref)).any():
        raise AssertionError("Full-list support failed")
    exact = (sparse.same_must & (proposed == TOGETHER)) | (sparse.split_must & (proposed == APART))
    if (a & (exact != cert)).any():
        raise AssertionError("One-pass support differs on sparse grid")
    n = use.sum(0)
    b = (use & (ref > 0)).sum(0)
    y = divide((use & (ref == TOGETHER)).sum(0), b, np.nan)
    test = (n >= 20) & (b >= 10)
    lo, hi, mn, mx = frequency(sparse, use)
    lab, uab, _, _ = frequency(padded, use)
    if (test & (~np.isfinite(lab + uab) | (y < lab - EPS) | (y > uab + EPS))).any():
        raise AssertionError("Reference escaped the full-grid bounds")
    defined = test & (mx > 0)
    sure = defined & (mn > 0)
    outside = defined & ((y < lo - EPS) | (y > hi + EPS))
    reverse = defined & (((y < 0.5) & (lo > 0.5)) | ((y > 0.5) & (hi < 0.5)))
    pop_up = defined & (lo > 0.5)
    pop_down = defined & (hi < 0.5)
    cols = dict(
        pairs=np.ones(len(n), int),
        reference=n,
        offers=a.sum(0),
        claims=safe.sum(0),
        wrong=mistake.sum(0),
        hidden_split=missed.sum(0),
        changed_size=(mistake & (ref == 0)).sum(0),
        survives=supported.sum(0),
        padded_offers=pad_claim.sum(0),
        padded_claims=pad_safe.sum(0),
        evaluated=test,
        defined=defined,
        guaranteed_parent=sure,
        miss=outside,
        miss_sure=outside & sure,
        majority=pop_up | pop_down,
        reverse=reverse,
        reverse_sure=reverse & sure,
        pad_miss=np.zeros(len(n), int),
    )
    return cols, missed


def analyze(w, base, mode, capacity=120000):
    hold = retained(w, mode)
    if hold.sum() < 3:
        return [], None
    p = w.p[hold]
    index = np.cumsum(hold) - 1
    padded = np.where(hold[None, :], w.x, -1)
    small = w.x[:, hold]
    links = Links(small, p)
    sparse_grid = Grid(small, p)
    pad_grid = Grid(padded, w.p)
    pad_label = Label.prepare(padded, w.p)
    i, j = pairs(w.p)
    endpoints = hold[i] & hold[j]
    i, j = i[endpoints], j[endpoints]
    gaps = largest(p, index[i], index[j])
    counts = {k: Counter() for k in STRATA}
    best = None
    chunk = max(1, capacity // len(w.x))
    for start in range(0, len(i), chunk):
        idx = slice(start, start + chunk)
        a, b = i[idx], j[idx]
        u, v = index[a], index[b]
        use = base.complete(a, b)
        ref = base.classes(a, b)
        claims = links.at(u, v)
        sparse = sparse_grid.at(u, v)
        pad = pad_grid.at(a, b)
        cols, miss = count_columns(
            use, ref, claims.proposed, claims.confirmed, sparse, pad, pad_label, a, b
        )
        for name, take in zip(STRATA, groups(gaps[idx], a, b, u, v), strict=True):
            if take.any():
                counts[name].update({k: int(values[take].sum()) for k, values in cols.items()})
        best = find_example(best, w, mode, hold, a, b, u, v, gaps[idx], miss)
    for k, n in counts["all"].items():
        if (
            n != counts["adjacent"][k] + counts["nonadjacent"][k]
            or n != counts["removed_inside"][k] + counts["none_removed_inside"][k]
            or n != sum(counts[g][k] for g in STRATA[-4:])
        ):
            raise AssertionError("Band totals disagree")
    if (
        counts["none_removed_inside"]["hidden_split"]
        or counts["all"]["wrong"] != counts["all"]["hidden_split"] + counts["all"]["changed_size"]
    ):
        raise AssertionError("Error mechanism mismatch")
    rows = [
        flags(w, mode) | dict(stratum=key, retained=int(hold.sum())) | dict(c)
        for key, c in counts.items()
        if c["pairs"]
    ]
    return rows, best[1] if best else None


def scan(group, inputs=DATA, out=OUT, limit=None):
    pinned()
    chosen = {r["region"]: r for r in panel.read(out / (group + "_repeat.csv.gz"))}
    per = []
    examples = []
    half_rows = []
    skipped = []
    for n, w in enumerate(read(inputs / (group + ".bin.gz"))):
        if limit is not None and n >= limit:
            break
        if w.info["group"] != group:
            raise AssertionError("Wrong file")
        base = Label.prepare(w.x, w.p)
        if w.key in chosen:
            half_rows.append(repeats(w, chosen[w.key]))
        for mode in TESTS:
            rows, case = analyze(w, base, mode)
            per.extend(rows)
            if not rows:
                skipped.append(flags(w, mode) | dict(retained=int(w.gc.sum())))
            if case:
                examples.append(case)
        if n % 200 == 199:
            print(group, n + 1, "regions complete", flush=True)
    if limit is None and len(half_rows) != len(chosen):
        raise AssertionError("Half-sample record missing")
    print(
        group,
        len(examples),
        "examples",
        len(half_rows),
        "replication checks",
        len(skipped),
        "region masks without pairs",
        flush=True,
    )
    panel.save(out / (group + "_thinned.csv.gz"), per)
    panel.save(out / (group + "_gaps.csv.gz"), half_rows)
    panel.save(out / (group + "_lost.csv.gz"), examples)
    panel.save(
        out / (group + "_skipped.csv"),
        skipped,
        ["group", "region", "chrom", "source_split", "mode", "retained"],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--inputs", type=Path, default=DATA)
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--limit", type=int)
    opts = cli.parse_args()
    if opts.limit is not None and (opts.limit < 1 or opts.out.resolve() == OUT.resolve()):
        cli.error("Smoke tests require a positive limit and separate output")
    scan(**vars(opts))
