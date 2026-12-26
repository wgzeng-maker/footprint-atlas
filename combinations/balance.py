"""Compare forecasts controlling both edited site percentages and training depth."""

import argparse
import csv
from collections import defaultdict
from statistics import fmean
import numpy as np

from footprint_atlas import combination_balance as balance, data, shapes
from footprint_atlas.within_scan import supplements
from footprint_atlas.combination_summary import records, average
from .tables import ROOT, read, number, emit

HEAD = (
    "window",
    "chromosome",
    "combination",
    "batch",
    "depth",
    "held",
    "first",
    "second",
    "band",
    "pairs",
)
BANDS = ("all", "adjacent", "medium", "far", "local", "one", "outside")


def chromosomes():
    with (ROOT / "support/provenance/recount.csv").open(
        encoding="ascii", newline=""
    ) as f:
        return {q["window"]: q["region"].split(":")[0] for q in csv.DictReader(f)}


def recount(blocks, doc):
    chrom = chromosomes()
    by_name = {b.name: b for b in blocks}
    extra = supplements(blocks)
    for name, c in records(doc):
        if "check" not in c:
            continue
        w = by_name[name]
        g = shapes.prepare(w, doc["guard"])
        tags = ("WT", c["first"], c["second"], c["double"])
        for period in ("check", "extra"):
            if period not in c:
                continue
            raw = w.predictions if period == "check" else extra[name]
            n = 64 if period == "check" else 272
            x = np.stack(
                [
                    raw[tag][: 3 * n, np.searchsorted(w.positions[tag], g.sites)]
                    for tag in tags
                ]
            )
            for row in balance.folds(x, g.sites, c["changes"]):
                yield dict(
                    window=name,
                    chromosome=chrom[name],
                    combination=c["key"],
                    batch=period,
                    depth=n,
                    **row,
                )


def group(rows):
    per_case = defaultdict(list)
    for item in rows:
        per_case[item["combination"]].append(item)
    return per_case


def report_one(grouped, ref):
    gain = []
    loss = []
    costs = []
    for obs in grouped.values():
        name = obs[0]["window"]
        base = fmean(v[ref] for v in obs)
        actual = fmean(v[balance.BASE] for v in obs)
        loss.append((name, actual))
        costs.append((name, base))
        gain.append((name, base - actual))
    linked, reference, delta = map(average, [loss, costs, gain])
    windows = {w for w, v in gain}
    loo = (
        [average([(a, v) for a, v in gain if a != w]) for w in windows]
        if len(windows) > 1
        else []
    )
    return dict(
        cases=len(gain),
        windows=len(windows),
        pairs=sum(rows[0]["pairs"] for rows in grouped.values()),
        linked=linked,
        reference=reference,
        gain=delta,
        fraction=delta / reference if reference else None,
        equal_linked=average(loss, True),
        equal_reference=average(costs, True),
        equal_gain=average(gain, True),
        omit_low=min(loo) if loo else None,
        omit_high=max(loo) if loo else None,
        wins=sum(v > 0 for w, v in gain),
        ties=sum(v == 0 for w, v in gain),
    )


def subsets(data):
    yield "full", data
    for chrom in sorted(set(r["chromosome"] for r in data)):
        yield chrom, [r for r in data if r["chromosome"] == chrom]
    for held in range(1, 4):
        q = [r for r in data if r["held"] == held]
        yield "held" + str(held), q
        for first in sorted(set(v["first"] for v in q)):
            yield f"held{held}-A{first}", [r for r in q if r["first"] == first]


def summary(rows):
    methods = [k for k in rows[0] if k not in HEAD and k != balance.BASE]
    for panel in ("WR", "R", "W", "extra"):
        items = [
            r
            for r in rows
            if (
                r["batch"] == "extra"
                if panel == "extra"
                else r["window"][0] in panel and r["batch"] == "check"
            )
        ]
        for band in BANDS:
            subset = [r for r in items if r["band"] == band]
            for key, part in subsets(subset):
                if (band != "all" or panel == "extra") and key != "full":
                    continue
                if not part:
                    continue
                groups = group(part)
                for ref in methods:
                    out = report_one(groups, ref)
                    yield dict(panel=panel, subset=key, band=band, method=ref, **out)


def run(write=False):
    rows = list(recount(list(data.files("archive")), read()))

    def fmt(records):
        return ({k: number(v) for k, v in q.items()} for q in records)

    emit("folds.csv.gz", fmt(rows), write)
    emit("equal.csv", fmt(summary(rows)), write)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
