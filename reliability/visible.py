"""Population sensitivity for visible endpoints and donors with many calls."""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

from benchmark import (
    POP,
    Analysis,
    chunks,
    cycle,
    examples,
    flags,
    hidden,
    metrics,
    population,
)
from logic import bounds
from project import OUT, panel, pinned
from records import DATA, FILES_BY_GROUP, read
from summaries import sample_stats, specs

TAGS = ("native_visible", "donor_visible", "donor_half")


def restricted(z, use):
    f = bounds(z, use)
    cohort = use.sum(0)
    ok = (cohort >= 20) & (f["parent_min"] >= 10)
    g = {k: a[ok] for k, a in f.items()}
    g.update(n=cohort[ok], b=f["parent_min"][ok], s=f["same_min"][ok])
    return ok, g, None


def score(w, capacity=100000):
    native = Analysis(w.x, w.p)
    masked = Analysis(hidden(w, "donor"), w.p)
    donor_ok = ((w.x[cycle(w)] >= 0).sum(1) * 2 >= len(w.p))[:, None]
    counts = {
        k: Counter(dict.fromkeys(("pairs", "cells", "reference", "eligible_rows", *POP), 0))
        for k in TAGS
    }
    best = {k: {} for k in TAGS}
    for i, j in chunks(w, "donor", capacity):
        # No cell-level outcome is inferred from an eligibility decision.
        eligible = native.label.complete(i, j) & masked.label.direct(i, j)
        direct = native.label.direct(i, j)
        a = native.evidence(i, j)[0]
        m = masked.evidence(i, j)[0]
        ref = native.label.classes(i, j)
        for tag, use in zip(TAGS, (direct, eligible, eligible & donor_ok), strict=True):
            t = counts[tag]
            t["pairs"] += len(i)
            t["cells"] += len(i) * len(w.x)
            t["reference"] += use.sum()
            if tag == TAGS[0]:
                ok, g, y = restricted(a, use)
            else:
                ok, g, y = population(m, ref, use, len(w.x))
            t["eligible_rows"] += g["n"].sum()
            t.update(metrics(g, y))
            examples(best[tag], w, i[ok], j[ok], g, y)
    if not counts[TAGS[2]]["evaluated"] <= counts[TAGS[1]]["evaluated"]:
        raise AssertionError("Passing cohorts must nest")
    for tag in TAGS:
        if tag == TAGS[0]:
            for key in ("global_miss", "two_miss", "exact_miss", "ref_join", "ref_double"):
                counts[tag][key] = None
        yield (
            flags(w, tag) | dict(counts[tag]),
            [flags(w, tag) | record for record in best[tag].values()],
        )


def scan(group, inputs=DATA, out=OUT, limit=None):
    pinned()
    records = []
    details = []
    rates = []
    for n, w in enumerate(read(inputs / (group + ".bin.gz"))):
        if limit is not None and n >= limit:
            break
        if w.info["group"] != group:
            raise ValueError("Wrong group")
        for record, cases in score(w):
            records.append(record)
            details.extend(cases)
        if n % 200 == 199:
            print(group, n + 1, "regions complete", flush=True)
    for tag in TAGS:
        mode = "native" if tag == TAGS[0] else "donor"
        rows = [r for r in records if r["mode"] == tag]
        chrom = [r["chrom"] for r in rows]
        for r in rows:
            r["global_undefined"] = r["evaluated"] - r["global_defined"]
        for den in ("pairs", "evaluated", "global_defined", "ref_double", "cells"):
            names = [(name, num) for name, num, k in specs(mode) if k == den]
            if names:
                rates.extend(sample_stats(group, tag, den, rows, chrom, names))
    print(group, len(records) // 3, "regions", len(details), "examples")
    panel.save(out / (group + "_visible.csv.gz"), records)
    panel.save(out / (group + "_visible_cases.csv.gz"), details)
    panel.save(out / (group + "_visible_rates.csv"), rates)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--inputs", type=Path, default=DATA)
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--limit", type=int)
    args = cli.parse_args()
    if args.limit is not None and (args.limit < 1 or args.out.resolve() == OUT.resolve()):
        cli.error("Use a positive limit and a separate --out")
    scan(**vars(args))
