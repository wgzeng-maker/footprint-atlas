"""Check if the size threshold or repeated pairs produce the single-deletion contrast."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from benchmark import chunks, flags
from logic import APART, Label, divide
from one_site import SETS, design
from project import OUT, panel, pinned, seed
from records import DATA, FILES_BY_GROUP, read
from summaries import sample_stats

CONDITIONS = ("raw", "called", "both_possible")


class Totals:
    """Track both pair counts and a uniform one-per-read comparison."""

    def __init__(self, name, n):
        self.hits = np.zeros(n, int)
        self.wide = np.zeros(n, int)
        self.narrow = np.zeros(n, int)
        self.sample = np.zeros(n, np.int8)
        self.value = np.full(n, -1.0)
        self.rng = np.random.default_rng(seed(name))

    def add(self, subset, wide, narrow):
        # Pair-major draws keep the selection invariant to batch size.
        k, r = np.nonzero(subset.T)
        if not len(r):
            return
        self.hits += np.bincount(r, minlength=len(self.hits))
        w = wide[r, k]
        s = narrow[r, k]
        self.wide += np.bincount(r[w], minlength=len(self.hits))
        self.narrow += np.bincount(r[s], minlength=len(self.hits))
        key = self.rng.random(len(r))
        np.maximum.at(self.value, r, key)
        selected = key == self.value[r]
        self.sample[r[selected]] = w[selected].astype(np.int8) - s[selected].astype(np.int8)

    def finish(self):
        out = dict(
            n=self.hits.sum(),
            reads=(self.hits > 0).sum(),
            wide=self.wide.sum(),
            narrow=self.narrow.sum(),
            avg_wide=divide(self.wide, self.hits, 0).sum(),
            avg_narrow=divide(self.narrow, self.hits, 0).sum(),
            picked_wide=(self.sample == 1).sum(),
            picked_narrow=(self.sample == -1).sum(),
        )
        out["one_of_two"] = out["wide"] + out["narrow"]
        for prefix in ("", "avg_", "picked_"):
            out[prefix + "diff"] = out[prefix + "wide"] - out[prefix + "narrow"]
        return out


def flanks(x, p):
    """Midpoint edges of the outer zeros. Only use on fully bracketed events."""
    pos = np.arange(len(p))
    mid = (p[1:] + p[:-1]) / 2
    lft = np.maximum.accumulate(np.where(x == 0, pos, -1), axis=1)
    rgt = np.minimum.accumulate(np.where(x == 0, pos, len(p))[:, ::-1], axis=1)[:, ::-1]
    return mid, mid[np.clip(lft, 0, len(mid) - 1)], mid[np.clip(rgt - 1, 0, len(mid) - 1)]


def feasible(brackets, i, j, k, cutoff=70):
    # Hypothetical zero at k. The two protected runs occupy all
    # intervening columns up to the nearest known outside zeros.
    mid, left, right = brackets
    return (mid[k - 1] - left[:, i] + 1 >= cutoff) & (right[:, j] - mid[k] + 1 >= cutoff)


def witness(w, selected, i, j, wide, narrow):
    if not selected.any():
        return False
    r, t = np.unravel_index(selected.argmax(), selected.shape)
    a, b = i[t], j[t]
    trial = np.tile(w.x[r], (2, 1))
    trial[:, a : b + 1] = 1
    trial[0, wide[t]] = 0
    trial[1, narrow[t]] = 0
    result = Label.prepare(trial, w.p).classes([a], [b])
    if not (result == APART).all():
        raise AssertionError("Geometry test failed for an actual relocation")
    return True


def score(w, capacity=140000):
    label = Label.prepare(w.x, w.p)
    brackets = flanks(w.x, w.p)
    totals = {
        (m, cond): Totals(f"one_per_read/{w.key}/{m}/{cond}", len(w.x))
        for m in SETS
        for cond in CONDITIONS
    }
    verified = False
    for i, j in chunks(w, "native", capacity):
        many = j - i >= 3
        if not many.any():
            continue
        i, j = i[many], j[many]
        high, low, big, small = design(w.p, i, j)
        ok = big - small >= 15
        if not ok.any():
            continue
        i, j, high, low = [k[ok] for k in (i, j, high, low)]
        ctx = w.gc[high] == w.gc[low]
        rank = np.minimum(high - i, j - high) == np.minimum(low - i, j - low)
        zeros = label.zeros[:, j] - label.zeros[:, i]
        raw = label.direct(i, j) & (label.missing[:, i] == label.missing[:, j]) & (zeros >= 1)
        called = label.complete(i, j) & (label.classes(i, j) == APART)
        if (called & ~raw).any():
            raise AssertionError("Non-nested eligibility")
        both = (
            called & (zeros == 1) & feasible(brackets, i, j, high) & feasible(brackets, i, j, low)
        )
        if not verified:
            verified = witness(w, both, i, j, high, low)
        wide = (zeros == 1) & (w.x[:, high] == 0)
        narrow = (zeros == 1) & (w.x[:, low] == 0)
        for m, subset in zip(SETS, (np.ones(len(i), bool), ctx, ctx & rank), strict=True):
            for cond, base in zip(CONDITIONS, (raw, called, both), strict=True):
                totals[m, cond].add(base & subset, wide, narrow)
    result = []
    for (m, cond), v in totals.items():
        result.append(flags(w, m) | dict(cohort=cond) | v.finish())
    return result


def scan(group, inputs=DATA, out=OUT, limit=None):
    pinned()
    original = {(r["region"], r["mode"]): r for r in panel.read(out / (group + "_one.csv.gz"))}
    results = []
    for n, w in enumerate(read(inputs / (group + ".bin.gz"))):
        if limit is not None and n >= limit:
            break
        if w.info["group"] != group:
            raise AssertionError("Wrong file")
        results.extend(score(w))
        if n % 300 == 299:
            print(group, n + 1, "regions complete", flush=True)
    for r in results:
        if r["cohort"] != "called":
            continue
        src = original[r["region"], r["mode"]]
        if any(int(src[k]) != r[k] for k in ("wide", "narrow")) or int(src["separate"]) != r["n"]:
            raise AssertionError("New scoring changed matched comparison")
    rates = []
    for m in SETS:
        for cond in CONDITIONS:
            part = [r for r in results if r["mode"] == m and r["cohort"] == cond]
            c = [r["chrom"] for r in part]
            for den, names in (
                ("n", ["wide", "narrow", "diff"]),
                ("one_of_two", ["wide", "narrow"]),
                (
                    "reads",
                    [
                        "avg_wide",
                        "avg_narrow",
                        "avg_diff",
                        "picked_wide",
                        "picked_narrow",
                        "picked_diff",
                    ],
                ),
            ):
                fields = [(k + "_of_" + den, k) for k in names]
                for r in sample_stats(group, m + "_" + cond, den, part, c, fields):
                    rates.append(r | dict(mode=m, cohort=cond))
    panel.save(out / (group + "_controls.csv.gz"), results)
    panel.save(out / (group + "_control_rates.csv"), rates)
    print(group, "matched opportunities tallied", len(results) // 9, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--inputs", type=Path, default=DATA)
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--limit", type=int)
    args = cli.parse_args()
    if args.limit is not None and (args.limit < 1 or args.out.resolve() == OUT.resolve()):
        cli.error("Use separate output")
    scan(**vars(args))
