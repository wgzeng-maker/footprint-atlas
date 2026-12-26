"""Test transfer across mouse chromosomes and bound errors outside readable pairs."""

import argparse
from collections import defaultdict
from itertools import product
from statistics import median, fmean
from footprint_atlas.pair_evidence import ranges
from patches.tables import data, require, emit
from . import audit, reference


def mapping(rows):
    out = {}
    by = defaultdict(list)
    for r in rows:
        chrom, interval = r["region"].split(":")
        a, b = map(int, interval.split("-"))
        require(a < b and r["window"] not in out, "Ambiguous mapping")
        out[r["window"]] = chrom
        by[chrom].append((a, b))
    for spans in by.values():
        spans.sort()
        require(
            all(b <= c for (_, b), (c, _) in zip(spans, spans[1:])),
            "Overlapping source windows",
        )
    return out


def possible(model, control, h):
    """Absolute loss gain is monotone (in one direction) in the true probability."""
    interval = ranges(h)[1][1]
    if not interval:
        return None
    x, y = map(float, interval)
    u, v = sorted(abs(control - q) - abs(model - q) for q in (x, y))
    return y - x, u, v


def cases(rows, folds):
    controls = {(r["window"], r["left"], r["right"]): r for r in rows}
    for z in data(audit.OUT / "calibrated.csv.gz"):
        r = controls[z["window"], z["left"], z["right"]]
        a, b = float(z["paired"]), float(z["margins"])
        x = possible(a, b, tuple(map(int, r["cells"].split("|"))))
        require(x is not None, "No left group")
        width, low, high = x
        gain = abs(b - float(z["target"])) - abs(a - float(z["target"]))
        yield dict(
            window=r["window"],
            left=r["left"],
            right=r["right"],
            test=folds[r["window"]],
            n=int(r["n"]),
            draws=int(z["draws"]),
            width=100 * width,
            readable=100 * int(r["both"]) / int(r["rows"]),
            observed=100 * gain,
            low=100 * low,
            high=100 * high,
        )


def sensitivity(values):
    for n, m, width, fold in product(
        (192, 128), audit.MINIMUM, (100, 10, 5), ("all", "chr8", "chr16")
    ):
        z = [
            r
            for r in values
            if r["n"] >= m
            and r["draws"] == n
            and r["width"] <= width + 1e-10
            and (fold == "all" or r["test"] == fold)
        ]
        if not z:
            continue
        yield dict(
            draws=n,
            minimum=m,
            maximum=width,
            chrom=fold,
            pairs=len(z),
            windows=len({r["window"] for r in z}),
            read=median(r["readable"] for r in z),
            width=median(r["width"] for r in z),
            observed=fmean(r["observed"] for r in z),
            low=fmean(r["low"] for r in z),
            high=fmean(r["high"] for r in z),
            always=sum(r["low"] > 0 for r in z),
            never=sum(r["high"] < 0 for r in z),
        )


def scores(vals):
    for n, m, c in product((192, 128), audit.MINIMUM, ("chr8", "chr16")):
        cases = [
            r for r in vals if r["test"] == c and r["draws"] == n and int(r["n"]) >= m
        ]
        for model in reference.NAMES:
            for rec in reference.metric(cases, model, [r["window"] for r in cases]):
                yield dict(draws=n, minimum=m, test=c, **rec)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    folds = mapping(data(audit.OUT.parent.parent / "support/provenance/recount.csv"))
    draws = audit.decode()
    require(
        folds.keys() == draws.keys() and set(folds.values()) == {"chr8", "chr16"},
        "Unexpected chromosomes",
    )
    rows = [r for r in data(audit.OUT / "reference.csv") if int(r["n"]) >= 5]
    vals = [
        dict(test=folds[r["window"]], **r)
        for n in (192, 128)
        for r in reference.held_out(rows, draws, n, folds)
    ]
    bounds = list(cases(rows, folds))
    for name, z in (
        ("chromosome.csv.gz", vals),
        ("chromosome_scores.csv", scores(vals)),
        ("coverage.csv.gz", bounds),
        ("coverage.csv", sensitivity(bounds)),
    ):
        emit(name, reference.packed(z), args.write, audit.OUT)


if __name__ == "__main__":
    main()
