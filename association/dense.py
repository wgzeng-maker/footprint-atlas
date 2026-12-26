"""Screen larger lists of single substitutions on an identical grid and a local guard."""

import argparse
from collections import defaultdict
from math import ceil
import numpy as np
from activation.tables import table
from footprint_atlas import data, effects
from footprint_atlas.core import check, scan, distance
from . import cheap, compare, design

DEPTH = {
    "sites": 64,
    "sites16": 16,
    "mean_d": 64,
    "agreement": 64,
    "original": 0,
    "product": 0,
    "loss": 0,
    "uniform": 0,
}


def profile(w, tag, mask, ann):
    pos = w.positions["WT"][mask]
    check(
        np.array_equal(w.positions[tag], w.positions["WT"]) and not w.uncertain,
        "Different grids",
    )
    x, y = (w.predictions[k][:, mask] for k in ("WT", tag))
    i, j = np.triu_indices(len(pos), 1)
    keep = pos[j] - pos[i] >= compare.NEAR
    ij = i[keep], j[keep]
    check(np.any(keep) and x.shape == y.shape and len(x) == 192, "Depth or coverage")
    first, later = effects.split(x, y, ij)
    pilot = scan(x[:64], y[:64], ij)
    original = float(ann["wt_bits"] or "-inf")
    loss = original - float(ann["edit_bits"] or "0")
    return dict(
        window=w.name,
        edit=w.key(tag),
        positions=len(pos),
        pairs=int(keep.sum()),
        sites=cheap.mae(x[:64], y[:64]),
        sites16=cheap.mae(x[:16], y[:16]),
        mean_d=float(abs(first.d).mean()),
        agreement=float(abs(pilot.same).max() / 64),
        original=original,
        loss=loss,
        product=max(0, original) * max(0, loss) if ann["wt_bits"] else -1,
        uniform=0,
        num=float(later.squared.mean() * 1e8),
        den=float(later.weight.mean() * 1e8),
    )


def selection(scores, k):
    """Inclusion probability for a uniform draw at the boundary."""
    check(0 < k <= len(scores), "Selection size")
    cutoff = np.sort(scores)[-k]
    a = scores > cutoff
    tie = scores == cutoff
    return a + tie * ((k - a.sum()) / tie.sum())


def measure(items, guard):
    name = items[0]["window"]
    n = len(items)

    def col(key):
        return np.array([r[key] for r in items])

    a, b = col("num"), col("den")
    for budget in ("one", "tenth", "quarter") if name.startswith("R") else ("one",):
        k = {"one": 1, "tenth": ceil(n / 10), "quarter": ceil(n / 4)}[budget]
        ref = selection(col("sites"), k)
        for m, depth in DEPTH.items():
            p = selection(col(m), k)
            check(np.isclose(p.sum(), k), "Review weights")
            # Draw the same randomized order inside ties for comparison with
            # itself. Otherwise the two sets of tie choices are independent.
            overlap = k if m == "sites" else float(ref @ p)
            yield dict(
                window=name,
                guard=guard,
                budget=budget,
                method=m,
                edits=n,
                k=k,
                ties=int(np.count_nonzero((p > 0) & (p < 1))),
                overlap=float(overlap),
                positions=float(p @ col("positions") / k),
                pairs=float(p @ col("pairs") / k),
                draws=depth * (n + 1) + 128 * (k + 1),
                numerator=float(p @ a / k),
                weight=float(p @ b / k),
                retained=float(p @ a / n),
                total=float(a.mean()),
                random_weight=float(b.mean()),
                kept="|".join(
                    r["edit"] for r, v in zip(items, p, strict=True) if v == 1
                )
                if m != "uniform"
                else "",
                boundary="|".join(
                    r["edit"] for r, v in zip(items, p, strict=True) if 0 < v < 1
                )
                if m != "uniform"
                else "*",
            )


def scores():
    ann = {
        r["edit"]: r
        for r in design.read(
            design.HERE.parent / "hidden/results/primary.csv",
            "98f863b25177dc22e32141e4259e189e806fac453746ddf523978664678fcbd0",
        )
    }
    for w in data.files("archive"):
        tags = [t for t in sorted(w.edits) if len(w.edits[t]) == 1]
        pos = w.positions["WT"]
        shared = distance(pos, [w.edits[t][0] for t in tags]) > 5
        for guard in ("common", "local"):
            rows = []
            for t in tags:
                mask = shared if guard == "common" else distance(pos, w.edits[t]) > 5
                rows.append(profile(w, t, mask, ann[w.key(t)]))
            yield from measure(rows, guard)


def summary(rows):
    groups = defaultdict(list)
    for r in rows:
        for group in (
            [r["window"][0], "R02_on"]
            if r["window"].startswith("R") and r["window"] not in ("R00", "R01")
            else [r["window"][0]]
        ):
            groups[group, r["guard"], r["budget"], r["method"]].append(r)
    for (panel, g, budget, m), batch in sorted(groups.items()):

        def col(key):
            return np.array([r[key] for r in batch])

        n, d, t = col("numerator"), col("weight"), col("total")
        check(min(d) > 0, "Undefined denominator")
        scaled = 1e4 * n.sum() / d.sum()
        omitted = 1e4 * (n.sum() - n) / (d.sum() - d)
        share = col("retained").sum() / t.sum() if t.sum() > 0 else None
        yield dict(
            panel=panel,
            guard=g,
            budget=budget,
            method=m,
            windows=len(n),
            edits=int(col("edits").sum()),
            selected=int(col("k").sum()),
            ties=int((col("ties") > 0).sum()),
            same=float(col("overlap").sum()),
            draws=int(col("draws").sum()),
            numerator=float(n.mean()),
            weight=float(d.mean()),
            squared=float(scaled),
            share=float(share) if share is not None else None,
            wins=int((n > t + 1e-12).sum()),
            leave_low=float(min(omitted)),
            leave_high=float(max(omitted)),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = list(scores())
    result = list(summary(rows))
    table("dense_regions", rows, args.write, directory=compare.OUT)
    table("dense", result, args.write, directory=compare.OUT)
    for r in result:
        if r["guard"] == "common" and (
            r["panel"] != "R02_on" or r["budget"] == "tenth"
        ):
            print(
                r["panel"],
                r["budget"],
                r["method"],
                r["selected"],
                r["wins"],
                round(r["squared"], 3),
                "undefined" if r["share"] is None else round(r["share"], 3),
                round(r["same"], 2),
                r["draws"],
            )


if __name__ == "__main__":
    main()
