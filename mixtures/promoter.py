"""Lower bounds on the error of any fixed promoter response to observed states."""

import argparse
from collections import defaultdict
import csv
from itertools import combinations, product
from math import log, sqrt
from statistics import fmean

import numpy as np

from activation.extract import SCHEDULE, require
from activation.tables import table
from footprint_atlas import mixture, response
from . import alternate, availability, geometry, select, source

VIEWS = ("counts", "layout", "flank", "middle")
DURATION = (120, 480, 1440)
SAMPLES = {
    "main": SCHEDULE,
    "three": DURATION,
    "later": (120, 480, 2880),
    "dose": source.DOSES[1:],
    "control": DURATION,
}
SCHEDULES = tuple(s for s in SAMPLES if s != "control")
DESIGNS = tuple(f"b{g}_{n}sites" for g in range(3) for n in range(5, 9))


def panel():
    d = {}
    for path in (
        select.ROOT.parent / "activation/panel.csv",
        select.ROOT / "additional.csv",
    ):
        with path.open(encoding="ascii", newline="") as f:
            for r in csv.DictReader(f):
                sites = int(r["sites"])
                if not 5 <= sites <= 8:
                    continue
                name = f"b{r['background']}_{sites}sites"
                s = r["series"]
                rep = int(r.get("name_rep", r.get("rep")))
                level = int(r["minute"] if s != "dose" else r["dose"])
                key = (s, name, rep, level)
                value = int(r["molecules"]), int(r["active"]), r["patterns"]
                require(
                    0 <= value[1] <= value[0] and d.setdefault(key, value) == value,
                    "Sample disagreement",
                )
    require(len(d) == 456, "Expected distinct samples across both input files")
    joint = availability.load()
    require(joint.keys() == d.keys(), "Different joint sample list")
    out = {}
    for key, data in d.items():
        n, active, patterns = data
        row = np.array(patterns.split("|"), int)
        require(row.sum() == n and row.min() >= 0, "Published total")
        views = {"counts": alternate.by_count(row), "layout": row}
        for mode in VIEWS[2:]:
            views[mode] = availability.histogram(joint[key], mode)
        out[key] = n, active, views
    return out


def design(data, name, s, rep, view):
    series = s if s in ("control", "dose") else "main"
    rows = [data[series, name, rep, t] for t in SAMPLES[s]]
    n = np.array([r[0] for r in rows])
    y = np.array([r[1] for r in rows]) / n
    return geometry.probabilities([r[2][view] for r in rows]), y, n


def select_weights(data, train):
    records = []
    for name, s, v in product(DESIGNS, SCHEDULES, VIEWS):
        p, y, n = design(data, name, s, train, v)
        gap, c = response.solve(p, y)
        records.append(
            dict(
                design=name,
                series=s,
                view=v,
                train=train,
                optimum=gap,
                **{f"c{i}": float(c[i]) if i < len(c) else None for i in range(7)},
            )
        )
    return records


def fixed():
    with (select.RESULTS / "response_weights.csv").open(
        encoding="ascii", newline=""
    ) as f:
        rows = list(csv.DictReader(f))
    require(
        len(rows) == len(DESIGNS) * len(VIEWS) * len(SCHEDULES)
        and all(r["train"] == "1" for r in rows),
        "Frozen calibration",
    )
    return rows


def evaluate(data, rows):
    out = []
    for r in rows:
        name, v, train, s = r["design"], r["view"], int(r["train"]), r["series"]
        c = np.array([float(r[f"c{k}"]) for k in range(len(SAMPLES[s]))])
        # The public coefficient table has ten decimal places.
        require(abs(c).sum() <= 1 + 1e-8, "Weights exceed budget")
        c /= max(1.0, abs(c).sum())
        p, y, _ = design(data, name, s, train, v)
        require(
            abs(response.witness(p, y, c)["signed_lower"] - float(r["optimum"])) < 1e-7,
            "Training witness changed",
        )
        targets = [(s, 3 - train)]
        if s == "three" and train == 1:
            targets.extend([("control", 1), ("control", 2)])
        for target, test in targets:
            p, y, n = design(data, name, target, test, v)
            result = response.witness(p, y, c)
            best, _ = response.solve(p, y)
            require(result["signed_lower"] <= best + 2e-7, "Invalid held bound")
            out.append(
                dict(
                    design=name,
                    series=target,
                    view=v,
                    train=train,
                    test=test,
                    **result,
                    retrospective=best,
                    noise_sum=float((c * c / n).sum()),
                )
            )
    return out


def summarize(records):
    groups = defaultdict(list)
    for r in records:
        groups[r["series"], r["view"], r["train"], r["test"]].append(r)
    summary = []
    for (s, v, train, test), rows in sorted(groups.items()):
        m = len(rows)
        require(
            m == 12 and {x["design"] for x in rows} == set(DESIGNS),
            "All designs required",
        )
        avg = fmean(r["signed_lower"] for r in rows)
        primary = s == "main" and train == 1
        lower = avg - sqrt(2 * log(4 / 0.05) * sum(r["noise_sum"] for r in rows)) / m
        dependent = avg - fmean(sqrt(2 * log(48 / 0.05) * r["noise_sum"]) for r in rows)
        summary.append(
            dict(
                series=s,
                view=v,
                train=train,
                test=test,
                n=m,
                positive=sum(r["signed_lower"] > 1e-8 for r in rows),
                held=avg,
                read_lower=lower if primary else None,
                dependent_lower=dependent if primary else None,
                retrospective=fmean(r["retrospective"] for r in rows),
            )
        )
    return summary


def decision(summary):
    rows = []
    for view in VIEWS:
        scores = {(r["series"], r["test"]): r for r in summary if r["view"] == view}
        a = scores["main", 2]
        reverse = scores["main", 1]["held"]
        smaller = scores["three", 2]["held"]
        later = scores["later", 2]["held"]
        controls = min(scores["control", i]["held"] for i in (1, 2))
        passed = a["held"] > 0.01 and a["read_lower"] > 0 and reverse > 0.01
        rows.append(
            dict(
                view=view,
                held=a["held"],
                read_lower=a["read_lower"],
                dependent_lower=a["dependent_lower"],
                reverse=reverse,
                three=smaller,
                later=later,
                minimum_control=controls,
                dose=scores["dose", 2]["held"],
                primary=int(passed),
                survives=int(passed and min(smaller, later, controls) > 0),
            )
        )
    return rows


def pairs(data):
    for name, rep, view in product(DESIGNS, (1, 2), VIEWS):
        p, y, n = design(data, name, "main", rep, view)
        for j, k in combinations(range(len(SCHEDULE)), 2):
            a, b = p[[k, j]]
            keep = (a + b) > 0
            lo, hi = (
                mixture._limit(a[keep], b[keep], y[j], upper) for upper in (False, True)
            )
            yield dict(
                design=name,
                rep=rep,
                view=view,
                early=SCHEDULE[j],
                late=SCHEDULE[k],
                first=float(y[j]),
                second=float(y[k]),
                lo=float(lo),
                hi=float(hi),
                above=float(y[k] - hi),
                below=float(lo - y[k]),
            )


def example(data, rep):
    rows = []
    for t in SCHEDULE:
        n, y, d = data["main", "b2_8sites", rep, t]
        rows.append(
            dict(
                sample=f"{t}min",
                mean=y / n,
                **{f"k{i}": int(v) for i, v in enumerate(d["counts"])},
            )
        )
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument(
        "--select",
        action="store_true",
        help="Compute the first-replicate comparisons only",
    )
    args = p.parse_args()
    data = panel()
    initial = select_weights(data, 1)
    table("response_weights", initial, args.write, select.RESULTS)
    if args.select:
        print(len(initial), "first-replicate choices")
        return
    second = select_weights(data, 2)
    held = evaluate(data, fixed()) + evaluate(data, second)
    means = summarize(held)
    verdict = decision(means)
    for k, d in (
        ("response_reverse", second),
        ("response_held", held),
        ("response_means", means),
        ("response_decision", verdict),
        ("response_pairs", list(pairs(data))),
        ("first", example(data, 1)),
        ("second", example(data, 2)),
    ):
        table(k, d, args.write, directory=select.RESULTS)
    for r in verdict:
        print(
            f"{r['view']:9}   held {r['held']:+.3%}   read lower {r['read_lower']:+.3%}   reverse {r['reverse']:+.3%}   reduced schedules {bool(r['survives'])}"
        )


if __name__ == "__main__":
    main()
