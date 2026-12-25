"""Descriptive follow-up on the baseline ranking and later model draws."""

import csv
import gzip
from pathlib import Path
import numpy as np
from tempfile import TemporaryDirectory
import argparse

from scan import HERE, ROOT, grid, load, output, require, classify


def priority():
    """Ask how the plain first-stage profile performs against the average edit."""
    rows = []
    for guard, folder in [(5, "default"), (-1, "full")]:
        with (HERE / "results" / folder / "choices.csv").open(newline="") as f:
            all_choices = list(csv.DictReader(f))
        for group in "RW":
            for metric in ("pattern", "within"):
                selected = [
                    r
                    for r in all_choices
                    if r["target"] == metric and r["window"].startswith(group)
                ]
                diff = np.array(
                    [float(r["profile_score"]) - float(r["average"]) for r in selected]
                )
                n = len(diff)
                boot = np.random.default_rng(67124).integers(n, size=(10000, n))
                lo, hi = np.quantile(diff[boot].mean(axis=1), [0.025, 0.975])
                single = sum(int(r["choices"]) for r in selected)
                rows.append(
                    dict(
                        guard=guard,
                        panel=group,
                        target=metric,
                        windows=n,
                        single=single,
                        full_budget=192 * (single + n),
                        screen_budget=64 * (single + n) + 128 * 2 * n,
                        wins=int((diff > 0).sum()),
                        later_first=sum(
                            r["profile_choice"] == r["later_choice"] for r in selected
                        ),
                        mean=diff.mean(),
                        lower=lo,
                        upper=hi,
                    )
                )
    return rows


def extras():
    p, z = load()["R01"]
    rows = []
    with gzip.open(ROOT / "reliability/inputs/additional.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            k = r["version"]
            require(
                r["window"] == "R01" and r["positions"] == "|".join(map(str, p)),
                "Changed grid",
            )
            ref, alt = [
                np.unpackbits(
                    np.frombuffer(bytes.fromhex(r[t]), dtype=np.uint8),
                    bitorder="little",
                ).reshape(int(r["n"]), len(p))
                for t in ("original", "edited")
            ]
            for guard in (5, -1):
                for radius in (128, 192, 256):
                    meta, (left, right, outer, keep) = grid(p, z, radius, guard)
                    for threshold in (35, 50, 65):
                        masks = dict(
                            region="R01-" + k,
                            threshold=threshold,
                            radius=radius,
                            guard=guard,
                            left=meta["left"],
                            right=meta["right"],
                            outer=int(outer.sum()),
                        )
                        if min(left.sum(), right.sum(), outer.sum()) < 5:
                            rows.append(dict(**masks, status="unresolved"))
                            continue
                        for batch, a, b in [
                            ("evaluation", z["WT"][64:], z[k][64:]),
                            ("additional", ref, alt),
                        ]:
                            first, second = [
                                np.bincount(
                                    classify(x, left, right, threshold), minlength=4
                                )
                                for x in (a, b)
                            ]
                            require(first.sum() == second.sum() == len(a), "Lost draws")
                            rows.append(
                                dict(
                                    **masks,
                                    status="usable",
                                    batch=batch,
                                    n=len(a),
                                    ref_hh=int(first[3]),
                                    alt_hh=int(second[3]),
                                    hh_change=(second[3] - first[3]) / len(a),
                                    moved=abs(first - second).sum() / (2 * len(a)),
                                )
                            )
    return rows


def run(dest):
    output(dest / "priority.csv", priority())
    output(dest / "additional.csv", extras())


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
            for p in Path(d).glob("*.csv"):
                if p.read_bytes() != (HERE / "results" / p.name).read_bytes():
                    raise ValueError("Different result in " + p.name)
        print("Reproduced profile screening and five later comparisons.")
