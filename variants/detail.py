"""Reproduce the archived test of group-dependent profile changes."""

import argparse
from collections import defaultdict
import csv
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from scan import HERE, ROOT, eligibility, grid_at, load, output, panels, require
from contrast import assess, measure, SCORES


def screen(windows):
    for guard in (5, -1):
        for w, group in panels(windows, guard=guard):
            _, masks = grid_at(w.positions["WT"], w.changes, 192, guard)
            for row, _ in group:
                yield assess(w, row, masks)


def additional(w):
    p = w.positions["WT"]
    with gzip.open(ROOT / "reliability/inputs/additional.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            v = r["version"]
            require(
                r["window"] == w.name and r["positions"] == "|".join(map(str, p)),
                "Different reference or mask",
            )
            extra = tuple(
                np.unpackbits(
                    np.frombuffer(bytes.fromhex(r[t]), np.uint8), bitorder="little"
                ).reshape(int(r["n"]), len(p))
                for t in ("original", "edited")
            )
            for guard in (5, -1):
                _, masks = grid_at(p, w.changes, 192, guard)
                require(
                    min(m.sum() for m in masks) >= 5, "Insufficient positions at R01"
                )
                name = f"{w.name}-{v}"
                first = (w.draws["WT"], w.draws[v])
                yield dict(
                    region=name,
                    guard=guard,
                    early=192,
                    later=r["n"],
                    **measure(name, p, masks, 50, (first, extra)),
                )


def aggregate(rows):
    rng = np.random.default_rng(12872)
    for guard in (5, -1):
        for panel in "RW":
            per_window = defaultdict(list)
            subset = [
                r
                for r in rows
                if r["guard"] == guard
                and r["changes"] == 1
                and r["window"].startswith(panel)
            ]
            for r in subset:
                if r["support"] == "usable":
                    per_window[r["window"]].append([r[k] for k in SCORES])
            n = len(per_window)
            require(n > 0, "No window supports this comparison")
            z = np.asarray([np.mean(v, axis=0) for v in per_window.values()])
            if n >= 2:
                boot = rng.integers(n, size=(10000, n))
            for k, y in zip(SCORES, z.T, strict=True):
                row = dict(
                    guard=guard,
                    panel=panel,
                    metric=k,
                    singles=len(subset),
                    mapped=sum(r["support"] != "unresolved_map" for r in subset),
                    usable=sum(map(len, per_window.values())),
                    windows=n,
                    positive=int((y > 0).sum()),
                    mean=y.mean(),
                )
                if n >= 2:
                    lo, hi = np.quantile(y[boot].mean(axis=1), [0.025, 0.975])
                    omit = (y.sum() - y) / (n - 1)
                    row.update(
                        lower=lo, upper=hi, omit_low=omit.min(), omit_high=omit.max()
                    )
                yield row


def run(dest):
    windows = list(eligibility.archived(load()))
    rows = list(screen(windows))
    output(dest / "detail.csv", rows)
    output(dest / "detail_summary.csv", list(aggregate(rows)))
    r01 = next(w for w in windows if w.name == "R01")
    output(dest / "detail_additional.csv", list(additional(r01)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        run(args.out)
    else:
        with TemporaryDirectory() as d:
            run(Path(d))
            for path in Path(d).glob("*.csv"):
                if path.read_bytes() != (HERE / "results" / path.name).read_bytes():
                    raise ValueError("Different result in " + path.name)
        print("Reproduced the conditional profile comparison and later batches.")
