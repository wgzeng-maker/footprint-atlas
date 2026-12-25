"""Matched removal of a single interior measurement column. See ONE_SITE.md."""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import numpy as np

from benchmark import chunks, flags
from gaps import largest
from logic import APART, TOGETHER, Label
from project import OUT, panel, pinned
from readout import Links
from records import DATA, FILES_BY_GROUP, read
from summaries import sample_stats

SETS = ("all", "same_context", "also_same_rank")


def design(p, i, j):
    if (j - i < 3).any():
        raise ValueError("Require two or more internal positions")
    gap = largest(p, i, j)
    width = p[2:] - p[:-2] - 1
    k = np.arange(1, len(p) - 1)
    inside = (i[:, None] < k[None, :]) & (k[None, :] < j[:, None])
    hi = np.argmax(np.where(inside, width[None, :], -1), axis=1)
    lo = np.argmin(np.where(inside, width[None, :], int(width.max()) + 1), axis=1)
    return hi + 1, lo + 1, np.maximum(gap, width[hi]), np.maximum(gap, width[lo])


def verify_case(w, r, i, j, wide, narrow):
    a = w.x[r : r + 1]
    outcomes = []
    for target in (wide, narrow):
        keep = np.arange(len(w.p)) != target
        result = Links(a[:, keep], w.p[keep]).at(i, j - 1)
        joined = bool(result.confirmed[0, 0] and result.proposed[0, 0] == TOGETHER)
        expected = bool(a[0, target] == 0 and (a[0, i : j + 1] == 0).sum() == 1)
        if joined != expected:
            raise AssertionError("Lost-break shortcut disagrees with the paper caller")
        outcomes.append(joined)
    return outcomes


def score(w):
    label = Label.prepare(w.x, w.p)
    tally = {
        k: Counter(
            dict.fromkeys(
                ("pairs", "complete", "both", "separate", "one", "wide", "narrow", "uniform"), 0
            )
        )
        for k in SETS
    }
    examples = {}
    for i, j in chunks(w, "native", capacity=140000):
        enough = j - i >= 3
        if not enough.any():
            continue
        i, j = i[enough], j[enough]
        high, low, large, small = design(w.p, i, j)
        keep = large - small >= 15
        if not keep.any():
            continue
        i, j, high, low, large, small = [v[keep] for v in (i, j, high, low, large, small)]
        identical = w.gc[high] == w.gc[low]
        symmetric = np.minimum(high - i, j - high) == np.minimum(low - i, j - low)
        good = label.complete(i, j)
        cls = label.classes(i, j)
        separate = good & (cls == APART)
        unique = separate & (label.zeros[:, j] - label.zeros[:, i] == 1)
        wide = unique & (w.x[:, high] == 0)
        narrow = unique & (w.x[:, low] == 0)
        if (wide & narrow).any():
            raise AssertionError(
                "Deleting either of two distinct sites cannot erase the same break"
            )
        bypair = dict(
            pairs=np.ones(len(i), int),
            complete=good.sum(0),
            both=(good & (cls > 0)).sum(0),
            separate=separate.sum(0),
            one=unique.sum(0),
            wide=wide.sum(0),
            narrow=narrow.sum(0),
            uniform=unique.sum(0) / (j - i - 1),
        )
        for which, subset in zip(
            SETS, [np.ones(len(i), bool), identical, identical & symmetric], strict=True
        ):
            tally[which].update({k: v[subset].sum() for k, v in bypair.items()})
        for name, events in (
            ("wide", wide),
            ("narrow", narrow),
            ("neither", separate & ~(wide | narrow)),
        ):
            if name in examples or not events.any():
                continue
            r, t = map(int, np.unravel_index(events.argmax(), events.shape))
            lft, rgt = int(i[t]), int(j[t])
            h, u = int(high[t]), int(low[t])
            check = verify_case(w, r, lft, rgt, h, u)
            if check != [name == "wide", name == "narrow"]:
                raise AssertionError("Wrong matched outcome")
            examples[name] = flags(w, name) | dict(
                row=w.index[r],
                left=w.p[lft],
                right=w.p[rgt],
                high=w.p[h],
                low=w.p[u],
                wide_gap=large[t],
                narrow_gap=small[t],
                matched=identical[t],
                same_rank=symmetric[t],
                positions=panel.pack(w.p[lft : rgt + 1]),
                marks="".join("oP"[int(x)] for x in w.x[r, lft : rgt + 1]),
            )
    rows = []
    for k, c in tally.items():
        if not c["wide"] + c["narrow"] <= c["one"] <= c["separate"] <= c["both"] <= c["complete"]:
            raise AssertionError("Inconsistent nested counts")
        rows.append(
            flags(w, k)
            | dict(c)
            | dict(difference=c["wide"] - c["narrow"], vs_uniform=c["wide"] - c["uniform"])
        )
    return rows, list(examples.values())


def scan(group, inputs=DATA, out=OUT, limit=None):
    pinned()
    results = []
    cases = []
    for n, w in enumerate(read(inputs / (group + ".bin.gz"))):
        if limit is not None and n >= limit:
            break
        if w.info["group"] != group:
            raise AssertionError("Wrong file")
        rows, checks = score(w)
        results.extend(rows)
        cases.extend(checks)
        if n % 300 == 299:
            print(group, n + 1, "regions complete", flush=True)
    rates = []
    for k in SETS:
        part = [r for r in results if r["mode"] == k]
        chrom = [r["chrom"] for r in part]
        for den in ("both", "separate"):
            metrics = [
                (a + "_of_" + den, a)
                for a in (
                    "wide",
                    "narrow",
                    "uniform",
                    "difference",
                    "vs_uniform",
                    "one",
                    "separate",
                )
            ]
            rates.extend(sample_stats(group, k, den, part, chrom, metrics))
    print(group, len(results) // len(SETS), "regions", len(cases), "examples replayed")
    panel.save(out / (group + "_one.csv.gz"), results)
    panel.save(out / (group + "_one_cases.csv.gz"), cases)
    panel.save(out / (group + "_one_rates.csv"), rates)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--inputs", type=Path, default=DATA)
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--limit", type=int)
    args = cli.parse_args()
    if args.limit is not None and (args.limit < 1 or args.out.resolve() == OUT.resolve()):
        cli.error("Smoke tests need a separate directory and positive limit")
    scan(**vars(args))
