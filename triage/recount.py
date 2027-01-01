"""Check locked pilot choices and every held target with the main matrix pipeline."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from decimal import Decimal

import numpy as np

from footprint_atlas import data, pairs, pair_repeat

from .flags import OUT, data as read, require


def held(x, y, sites, row, edges):
    ij = np.triu_indices(len(sites), 1)
    endpoints = np.stack([sites[ij[0]], sites[ij[1]]], axis=1)
    require(
        len(endpoints) == int(row["pairs"]) and len(sites) == int(row["sites"]),
        "Wrong search support",
    )
    cells = [[pairs.counts(v[k : k + 64], ij) for v in (x, y)] for k in [64, 128]]
    changes = [(b - a)[:, [0, 3]].sum(1) for a, b in cells]
    order = np.sign(changes[0]) == np.sign(changes[1])
    mag = np.minimum(*map(np.abs, changes))
    for t in [10, 15, 20]:
        mask = order & (100 * mag >= 64 * t)
        require(int(row["pair" + str(t)]) == int(mask.sum()), "Pair flag disagrees")
        if t == 10:
            actual = [
                (*p, b, c)
                for p, b, c in zip(
                    endpoints[mask], changes[0][mask], changes[1][mask], strict=True
                )
            ]
            require(actual == edges, "The pair coordinates or effect sizes differ")
    result = [pair_repeat.measure(a, b, "within", 10) for a, b in cells]
    for direction, one, two in [("bc", *result), ("cb", *reversed(result))]:
        i = one.choose(16)
        recorded = row[direction + "_left"]
        require((recorded != "") == (i is not None), "Missing within-group choice")
        if i is None:
            require(
                row["within_" + direction] == "0", "Unchosen pair marked as repeated"
            )
            continue
        require(
            list(endpoints[i]) == [int(recorded), int(row[direction + "_right"])],
            "Wrong within pair",
        )
        require(
            abs(
                one.delta[i]
                - int(row[direction + "_num"]) / int(row[direction + "_den"])
            )
            < 1e-12,
            "Chosen change",
        )
        compare = two.delta[i] if two.stage[i] >= 2 and two.support[i] >= 16 else 0
        require(
            abs(
                compare
                - int(row[direction + "_check_num"])
                / int(row[direction + "_check_den"])
            )
            < 1e-12,
            "Within check",
        )
        require(
            (one.delta[i] * compare > 0) == bool(int(row["within_" + direction])),
            "Within flag",
        )


def independent():
    blocks = data.checked(data.files("archive"), "predicted")
    outcomes = {r["edit"]: r for r in read(OUT / "flags.csv.gz")}
    scores = {r["edit"]: r for r in read(OUT / "pilots.csv")}
    by_edit = defaultdict(list)
    for r in read(OUT / "pairs.csv.gz"):
        by_edit[r["edit"]].append(tuple(int(r[k]) for k in ("left", "right", "b", "c")))
    groups = defaultdict(list)
    count = 0
    for w in blocks:
        for tag, p in w.edits.items():
            if len(p) != 1:
                continue
            key = w.key(tag)
            s = scores[key]
            mask = np.abs(w.positions["WT"] - p[0]) > 5
            require(
                np.array_equal(w.positions["WT"], w.positions[tag]), "Mismatched grids"
            )
            x, y = [w.predictions[k][:, mask] for k in ("WT", tag)]
            for label, start, n in [
                ("first16", 0, 16),
                ("first64", 0, 64),
                ("last16", 48, 16),
            ]:
                z = np.abs(
                    x[start : start + n].sum(0, dtype=np.int64)
                    - y[start : start + n].sum(0, dtype=np.int64)
                )
                require(
                    F(int(z.sum()), n * x.shape[1]) == F(s[label]),
                    "Pilot score differs",
                )
                if label == "first64":
                    require(
                        (20 * int(z.max()) <= n) == bool(int(s["quiet"])),
                        "Quiet status differs",
                    )
            held(x, y, w.positions["WT"][mask], outcomes[key], by_edit[key])
            count += int(outcomes[key]["pairs"])
            if w.name.startswith("R"):
                groups[w.name, p[0]].append(s)
    require(count == 2610262, "Unexpected panel")
    independent_budget(groups, outcomes)
    print(
        f"Matrix engine agrees on all {count:,} edit and pair comparisons, conditional choices and pilot budgets."
    )


def independent_budget(groups, outcomes):
    """Rank within each dense region from the raw pilot effect and reproduce the budget."""
    originals = defaultdict(list)
    for (w, site), rows in groups.items():
        first = sorted(
            rows, key=lambda r: (r["loss"] == "", -Decimal(r["loss"] or "0"), r["edit"])
        )[0]
        require(
            first["first"] == "1" and sum(int(r["first"]) for r in rows) == 1,
            "Wrong trial substitution",
        )
        originals[w].append((-F(first["first16"]), site, rows))
    totals = Counter()
    for choices in originals.values():
        n = len(choices)
        totals["pilot"] += (1 + n) * 16
        totals["follow"] += 128
        totals["baseline"] += 128
        for i, (effect, p, rows) in enumerate(sorted(choices)):
            selected = 2 * i < n
            totals["keep_positions"] += selected
            totals["baseline"] += 128 * len(rows)
            if selected:
                totals["follow"] += 128 * len(rows)
            for s in rows:
                q = outcomes[s["edit"]]
                for name in ("pair10", "pair15", "pair20", "within_bc", "within_cb"):
                    hit = int(q[name]) > 0
                    totals[name] += hit
                    totals["keep_" + name] += hit and selected
                    totals["sib_" + name] += hit and s["first"] == "0"
                    totals["keep_sib_" + name] += hit and selected and s["first"] == "0"
    ref = next(
        r
        for r in read(OUT / "budget.csv")
        if (r["group"], r["method"], r["quarter"], r["omitted"])
        == ("R", "loss_first16", "2", "")
    )
    require(all(int(ref[k]) == n for k, n in totals.items()), "Primary budget differs")
    return totals


if __name__ == "__main__":
    independent()
