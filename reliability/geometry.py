"""Spacing-only predictions when losing one of two candidate columns would erase a break."""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import numpy as np

from benchmark import chunks, flags
from deletion_controls import feasible, flanks
from logic import Label
from one_site import SETS, design
from project import OUT, panel, pinned
from records import DATA, FILES_BY_GROUP, read
from summaries import sample_stats

COHORTS = ("raw", "both_possible")
MODELS = ("equal", "cell", "segment", "constant")


def weights(p, index):
    a = p[index] - p[index - 1]
    b = p[index + 1] - p[index]
    return a + b, a * b


def probabilities(p, high, low):
    a, b = weights(p, high)
    c, d = weights(p, low)
    return dict(equal=np.full(len(high), 0.5), cell=a / (a + c), segment=b / (b + d))


def score(w, constants):
    label = Label.prepare(w.x, w.p)
    brackets = flanks(w.x, w.p)
    fields = ["n", "wide", "narrow"] + [
        k + t for k in MODELS for t in ("_expect", "_loss", "_residual", "_vs_constant")
    ]
    totals = {(m, k): Counter(dict.fromkeys(fields, 0)) for m in SETS for k in COHORTS}
    for i, j in chunks(w, "native", capacity=140000):
        ok = j - i >= 3
        if not ok.any():
            continue
        i, j = i[ok], j[ok]
        high, low, big, small = design(w.p, i, j)
        keep = big - small >= 15
        if not keep.any():
            continue
        i, j, high, low = [x[keep] for x in (i, j, high, low)]
        same = w.gc[high] == w.gc[low]
        equal_rank = np.minimum(high - i, j - high) == np.minimum(low - i, j - low)
        strategies = probabilities(w.p, high, low)
        zero = label.zeros[:, j] - label.zeros[:, i] == 1
        raw = label.direct(i, j) & (label.missing[:, i] == label.missing[:, j]) & zero
        both = (
            label.complete(i, j)
            & zero
            & feasible(brackets, i, j, high)
            & feasible(brackets, i, j, low)
        )
        for cohort, base in zip(COHORTS, (raw, both), strict=True):
            a = (base & (w.x[:, high] == 0)).sum(0)
            b = (base & (w.x[:, low] == 0)).sum(0)
            for m, mask in zip(SETS, (np.ones(len(i), bool), same, same & equal_rank), strict=True):
                t = totals[m, cohort]
                x, y = a[mask], b[mask]
                n = x + y
                t["n"] += n.sum()
                t["wide"] += x.sum()
                t["narrow"] += y.sum()
                c = constants[m, cohort]
                losses = {}
                for model in MODELS:
                    prob = c if model == "constant" else strategies[model][mask]
                    t[model + "_expect"] += (n * prob).sum()
                    t[model + "_residual"] += (x - n * prob).sum()
                    losses[model] = (x * (1 - prob) ** 2 + y * prob**2).sum()
                    t[model + "_loss"] += losses[model]
                for model in MODELS:
                    t[model + "_vs_constant"] += losses[model] - losses["constant"]
    return [flags(w, m) | dict(cohort=k) | dict(c) for (m, k), c in totals.items()]


def scan(group, inputs=DATA, out=OUT):
    pinned()
    active = panel.read(out / "active_control_rates.csv")
    constants = {
        (r["mode"], r["cohort"]): float(r["mean"])
        for r in active
        if r["metric"] == "wide_of_one_of_two"
    }
    prev = {
        (r["mode"], r["cohort"], r["region"]): r
        for r in panel.read(out / (group + "_controls.csv.gz"))
    }
    rows = []
    for w in read(inputs / (group + ".bin.gz")):
        if w.info["group"] != group:
            raise ValueError("Wrong file")
        for r in score(w, constants):
            before = prev[r["mode"], r["cohort"], r["region"]]
            if int(before["wide"]) != r["wide"] or int(before["narrow"]) != r["narrow"]:
                raise AssertionError("Changed opportunity set")
            rows.append(r)
    fields = [
        (key, key)
        for key in rows[0]
        if key in ("wide", "narrow")
        or key.endswith(("_expect", "_loss", "_residual", "_vs_constant"))
    ]
    output = []
    for m in SETS:
        for cohort in COHORTS:
            part = [r for r in rows if r["mode"] == m and r["cohort"] == cohort]
            chrom = [r["chrom"] for r in part]
            for r in sample_stats(group, m + "_" + cohort, "n", part, chrom, fields):
                output.append(r | dict(cohort=cohort, mode=m))
    panel.save(out / (group + "_geometry_rates.csv"), output)
    print(group, len(rows) // 6, "geometry controls complete", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--inputs", type=Path, default=DATA)
    cli.add_argument("--out", type=Path, default=OUT)
    scan(**vars(cli.parse_args()))
