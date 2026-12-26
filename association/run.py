"""Report shared and changing association without reusing pilot noise for evaluation."""

import argparse
from collections import defaultdict
from statistics import mean

import numpy as np

from activation.tables import table
from footprint_atlas.core import check
from pairing.study import CHROMS, stratified
from . import compare as c

KEYS = ("signal", "weight", *c.MODELS)
TESTS = [
    ("signal", "zero"),
    *((k, "zero") for k in c.MODELS),
    ("combined", "sites"),
    ("combined", "original"),
    ("combined", "scaled"),
    ("scaled", "direct"),
    ("original", "sites"),
]


def by_window(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["view"], row["window"]].append(row)
    for (view, name), items in sorted(groups.items()):
        yield dict(
            view=view,
            window=name,
            chrom=items[0]["chrom"],
            edits=len(items),
            pairs=sum(t["pairs"] for t in items),
            positive=sum(t["positive"] for t in items),
            **{k: mean(t[k] for t in items) for k in KEYS},
        )


def assess(group):
    view = group[0]["view"]
    chrom = np.array([r["chrom"] for r in group])
    labels = {k: np.array([r[k] for r in group]) for k in KEYS}
    labels["zero"] = np.zeros(len(group))
    weight = labels["weight"]
    indices = None if view.startswith("extra") else stratified(chrom)
    total = weight.sum()
    check(total > 0 and min(weight) >= 0, "No weighted comparisons")
    for test, ref in TESTS:
        change = (labels[test] - labels[ref]) * 1e4
        value = float(change.sum() / total)
        omit = (change.sum() - change) / (total - weight)
        parts = {}
        for name in CHROMS:
            subset = chrom == name
            base = weight[subset].sum()
            parts[name] = float(change[subset].sum() / base) if base else None
        lo = hi = passed = None
        if indices is not None:
            sample = change[indices].sum(1) / weight[indices].sum(1)
            lo, hi = map(float, np.quantile(sample, [0.025, 0.975]))
            passed = int(
                lo > 0
                and min(omit) > 0
                and all(v is not None and v > 0 for v in parts.values())
            )
        yield dict(
            view=view,
            name=test,
            against=ref,
            windows=len(group),
            edits=sum(r["edits"] for r in group),
            pairs=sum(r["pairs"] for r in group),
            positive=sum(r["positive"] for r in group),
            squared_points=value,
            low=lo,
            high=hi,
            **parts,
            leave_low=float(min(omit)),
            leave_high=float(max(omit)),
            wins=int((change > 0).sum()),
            passes=passed,
        )


def leaders(nominations):
    for role in ("primary", "double", "extra"):
        group = [r for r in nominations if r["role"] == role]
        selected = [r for r in group if r["initial"] is not None]
        follow = [r for r in selected if r["weight"] > 0]

        def ratio(key):
            cells = defaultdict(list)
            for record in follow:
                cells[record["window"]].append(record)
            num = den = 0
            for records in cells.values():
                # Keep the number of initial edits in each window as the weight.
                count = sum(r["window"] == records[0]["window"] for r in group)
                den += sum(r["weight"] for r in records) / count
                if key == "initial":
                    num += sum(abs(r[key]) * r["weight"] for r in records) / count
                else:
                    num += sum(r["aligned"] for r in records) / count
            return num / den if den else None

        yield dict(
            role=role,
            attempted=len(group),
            selected=len(selected),
            supported=len(follow),
            observed=sum(r["coverage"] for r in selected),
            same=sum(r["aligned"] > 0 for r in follow),
            opposite=sum(r["aligned"] < 0 for r in follow),
            tied=sum(r["aligned"] == 0 for r in follow),
            pilot=ratio("initial"),
            retained=ratio("later"),
        )


def scaled(entries):
    """Table exports scale small quantities to avoid losing digits on output."""
    for r in entries:
        yield {k: v * 1e8 if k in KEYS and v is not None else v for k, v in r.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    cases = [c.make(*source) for source in c.sources()]
    print(len(cases), "comparisons loaded", flush=True)
    trained = {held: c.fit(cases, held) for held in CHROMS}
    params = [
        dict(held=held, model=m, idx=i, value=float(v))
        for held, d in trained.items()
        for m, coef in d.items()
        for i, v in enumerate(np.atleast_1d(coef))
    ]
    rows = []
    nominations = []
    for case in cases:
        f = c.predict(case, trained[case.chrom])
        rows.extend(c.measure(case, f))
        nominations.append(c.candidates(case, f))
    windows = list(by_window(rows))
    summary = []
    for view in sorted({x["view"] for x in windows}):
        summary.extend(assess([r for r in windows if r["view"] == view]))
    chosen = list(leaders(nominations))
    for key, payload in (
        ("fits", params),
        ("edits", list(scaled(rows))),
        ("windows", list(scaled(windows))),
        ("outcome", summary),
        ("choices", nominations),
        ("leaders", chosen),
    ):
        table(key, payload, args.write, directory=c.OUT)
    for r in summary:
        if r["view"] == "primary" or r["name"] == "signal":
            print(
                r["view"],
                r["name"],
                r["against"],
                "%.4f" % r["squared_points"],
                r["passes"],
                r["wins"],
                r["windows"],
            )


if __name__ == "__main__":
    main()
