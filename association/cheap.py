"""Challenge selection with tie averages, lower pilot depth and repeated splits."""

import argparse
from collections import defaultdict
import numpy as np
from footprint_atlas import data, effects
from footprint_atlas.core import check
from footprint_atlas.design import Settings, grid
from activation.tables import table
from pairing import study
from . import compare, concentration, design

RANKS = (
    "sites",
    "sites32",
    "sites16",
    "motif",
    "loss",
    "product",
    "original",
    "historical",
    "uniform",
)


def mae(x, y):
    """Absolute differences in site frequencies, including decreases on uint8 input."""
    delta = y.sum(0, dtype=np.int32) - x.sum(0, dtype=np.int32)
    result = float(abs(delta).mean() / len(x))
    check(0 <= result <= 1, "Invalid absolute frequency change")
    return result


def evaluate(w, tag, ann, focal):
    g = grid(w, tag, Settings())
    x, y = g.rows(w, tag)
    i, j = np.triu_indices(len(g.retained), 1)
    mask = g.retained[j] - g.retained[i] >= 50
    ij = i[mask], j[mask]
    parts = [
        effects.section(a, b, ij)
        for a, b in zip(np.split(x, 3), np.split(y, 3), strict=True)
    ]
    loss = float(ann["wt_bits"] or 0) - float(ann["edit_bits"] or 0)
    original = float(ann["wt_bits"] or "-inf")
    product = max(0, original) * max(0, loss) if ann["prior"] else -1
    for rot in range(3):
        signal = effects.separate(parts[(rot + 1) % 3], parts[(rot + 2) % 3])

        def pilot(k):
            a = 64 * rot
            return mae(x[a : a + k], y[a : a + k])

        yield dict(
            window=w.name,
            edit=w.key(tag),
            rotation=rot,
            sites=pilot(64),
            sites32=pilot(32),
            sites16=pilot(16),
            motif=int(ann["prior"] or 0),
            loss=loss,
            product=product,
            original=original,
            historical=int(focal),
            uniform=0,
            num=float(signal.squared.mean() * 1e8),
            den=float(signal.weight.mean() * 1e8),
        )


def projected(rows, method):
    best = max(row[method] for row in rows)
    tied = [row for row in rows if row[method] == best]
    n = np.array([r["num"] for r in tied])
    d = np.array([r["den"] for r in tied])
    return dict(
        choices="|".join(sorted(r["edit"] for r in tied)),
        ties=len(tied),
        smallest=float(n.min()),
        largest=float(n.max()),
        num=float(n.mean()),
        den=float(d.mean()),
    )


def choices():
    ann = concentration.annotations()
    focal = {
        r["window"] + "-" + r[k] for r in design.load() for k in ("A", "B") if r[k]
    }
    mapping = {r["window"]: r["region"].split(":")[0] for r in design.assignments()}
    for w in sorted(data.files("archive"), key=lambda w: w.name):
        if not w.name.startswith("W"):
            continue
        doubles = [t for t, d in w.edits.items() if len(d) > 1]
        focal.update(w.key(component) for d in doubles for component in d.split("+"))
        rows = defaultdict(list)
        for t, d in w.edits.items():
            if len(d) != 1:
                continue
            key = w.key(t)
            for r in evaluate(w, t, ann[key], key in focal):
                rows[r["rotation"]].append(r)
        for rot, group in sorted(rows.items()):
            check(any(r["historical"] for r in group), "No prioritized edit")
            for k in RANKS:
                yield dict(
                    window=w.name,
                    chrom=mapping[w.name],
                    pilot=int(bool(doubles)),
                    rotation=rot,
                    method=k,
                    edits=len(group),
                    **projected(group, k),
                )


def aggregate(rows):
    for view in ("all", "no_pilot"):
        use = [r for r in rows if view == "all" or not r["pilot"]]
        first = [
            r["choices"] for r in use if r["method"] == "sites" and r["rotation"] == 0
        ]
        for rot in range(3):
            stack = {
                k: [r for r in use if r["method"] == k and r["rotation"] == rot]
                for k in RANKS
            }
            chrom = np.array([r["chrom"] for r in stack["sites"]])
            index = study.stratified(chrom)

            def assess(records):
                n, d = np.array([[r[k] for r in records] for k in ("num", "den")])
                return n, d, n[index].sum(1) / d[index].sum(1) * 1e4

            target = assess(stack["sites"])
            size = np.array([r["edits"] for r in stack["sites"]])
            total = sum(r["num"] for r in stack["uniform"])
            for k in RANKS:
                group = stack[k]
                n, d, boot = assess(group)
                lo, hi = np.quantile(target[2] - boot, [0.025, 0.975])

                def advantage(idx):
                    return (
                        target[0][idx].sum() / target[1][idx].sum()
                        - n[idx].sum() / d[idx].sum()
                    ) * 1e4

                delta = advantage(np.ones(len(n), dtype=bool))
                omit = (target[0].sum() - target[0]) / (target[1].sum() - target[1]) - (
                    n.sum() - n
                ) / (d.sum() - d)
                parts = {c: float(advantage(chrom == c)) for c in study.CHROMS}
                yield dict(
                    view=view,
                    rotation=rot,
                    method=k,
                    windows=len(n),
                    tied=sum(r["ties"] > 1 for r in group),
                    initial_picked=sum(
                        base in r["choices"].split("|")
                        for base, r in zip(first, group, strict=True)
                    ),
                    numerator=float(n.mean()),
                    smallest=float(np.mean([r["smallest"] for r in group])),
                    largest=float(np.mean([r["largest"] for r in group])),
                    weight=float(d.mean()),
                    share=float(np.sum(n / size) / total),
                    squared=float(n.sum() / d.sum() * 1e4),
                    sites_gain=float(delta),
                    low=float(lo),
                    high=float(hi),
                    **parts,
                    leave_low=float(omit.min() * 1e4),
                    leave_high=float(omit.max() * 1e4),
                )


def cost(windows, edits):
    for label, pilot, later, kept in (
        ("all_192", 0, 192, edits),
        ("all_128", 0, 128, edits),
        ("sequence", 0, 128, windows),
        ("sites", 64, 128, windows),
        ("sites32", 32, 128, windows),
        ("sites16", 16, 128, windows),
    ):
        yield dict(
            method=label,
            initial=pilot,
            reviewed=kept,
            later=later,
            pilot_draws=pilot * (windows + edits),
            later_draws=later * (windows + kept),
            draws=pilot * (windows + edits) + later * (windows + kept),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = list(choices())
    summaries = list(aggregate(rows))
    for stem, out in (
        ("tie_choices", rows),
        ("challenge", summaries),
        ("cost", list(cost(100, 303))),
    ):
        table(stem, out, args.write, directory=compare.OUT)
    for r in summaries:
        if r["view"] == "all" or r["rotation"] == 0:
            print(
                r["view"],
                r["rotation"],
                r["method"],
                r["tied"],
                r["initial_picked"],
                " ".join(
                    "%.2f" % r[k]
                    for k in (
                        "numerator",
                        "largest",
                        "squared",
                        "share",
                        "sites_gain",
                        "low",
                        "high",
                    )
                ),
            )


if __name__ == "__main__":
    main()
