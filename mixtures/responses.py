"""Compare a fixed-activity model, empirical dose references and matched times."""

import argparse
from collections import defaultdict
from itertools import product
from statistics import fmean

import numpy as np

from activation.extract import SCHEDULE, require
from activation.tables import table
from . import field, select
from .alternate import by_count, extra
from .source import DOSES

PRIMARY = (120, 480)
STRENGTHS = (0.25, 1.0, 4.0)
MODELS = ("field", "interpolate", "matched")


def inputs(name, rep, other, main):
    """Build one fold with references entirely on the opposite replicate."""
    require(rep in (1, 2), "Unknown fold")

    def series(lib):
        return np.array([other["dose", name, lib, t] for t in DOSES])

    train = 3 - rep
    training = series(train)
    targets = []
    for tag, times, rows, references in (
        ("dose", DOSES, series(rep), training),
        ("main", SCHEDULE, main[rep][name], main[train][name]),
        (
            "control",
            PRIMARY,
            [other["control", name, rep, t] for t in PRIMARY],
            [main[train][name][SCHEDULE.index(t)] for t in PRIMARY],
        ),
    ):
        for t, h, ref in zip(times, rows, references, strict=True):
            key = dict(series=tag, design=name, test=rep, train=train, level=t)
            targets.append((key, h, ref))
    return training, targets


def fit_model(training, design, train, levels=DOSES):
    dose = by_count(training)
    weights, activity, error = field.fit(field.smooth(dose))
    row = dict(design=design, train=train, max_gradient=error)
    row.update(
        {f"w{i}": float(weights[i]) if i < len(weights) else None for i in range(9)}
    )
    row.update({f"theta_{d}": float(v) for d, v in zip(levels, activity, strict=True)})
    return dose, weights, row


def reconstruction(key, h, ref, dose, weights):
    counts = by_count(h)
    p = counts / counts.sum()
    k = np.arange(len(counts))
    mean = float(p @ k)
    q, lo, hi = field.interpolate(dose, mean)
    row = dict(
        **key,
        molecules=int(h.sum()),
        mean=mean,
        low=lo,
        high=hi,
        inside=int(lo <= mean <= hi),
        variance=float(p @ (k - mean) ** 2),
    )
    alternatives = (
        field.tilt(weights, mean),
        q,
        field.tilt(np.log(field.smooth(by_count(ref))), mean),
    )
    for model, a in zip(MODELS, alternatives, strict=True):
        require(abs((p - a) @ k) < 1e-9, "Target means differ")
        tv, bits = field.evaluate(p, a)
        row[model + "_tv"] = tv
        row[model + "_bits"] = bits
        row[model + "_variance"] = float(a @ (k - mean) ** 2)
    return row


def conditional(key, h, ref, pooled, strength):
    row = dict(**key, strength=strength)
    for model, x in (("pooled", pooled), ("matched", ref)):
        stats = field.condition(h, x, strength)
        row.update({model + "_" + k: v for k, v in stats.items()})
    row.update(
        observed=row["matched_adjacent"] + row["matched_residual"],
        gain_bits=row["pooled_bits"] - row["matched_bits"],
    )
    return row


def summarize(rows, locations):
    """Equal weight per reporter. Never promote a design into a replicate."""
    groups = defaultdict(list)
    for r in rows:
        groups[(r["series"], r["level"], r["test"])].append(r)
    report = []
    for (series, t, rep), d in sorted(groups.items()):
        require(len({r["design"] for r in d}) == len(d) == 12, "Incomplete summary")
        for subset in ("all", "inside"):
            chosen = [r for r in d if r["inside"] or subset == "all"]
            summary = dict(
                series=series, level=t, test=rep, subset=subset, n=len(chosen)
            )
            for model, quantity in product(MODELS, ("tv", "bits", "variance")):
                k = model + "_" + quantity
                summary[k] = fmean(r[k] for r in chosen) if chosen else None
            for k in ("variance", "mean"):
                summary[k] = fmean(r[k] for r in chosen) if chosen else None
            for model, quantity in product(MODELS[:2], ("tv", "bits")):
                summary[model + "_gain_" + quantity] = (
                    fmean(
                        r[model + "_" + quantity] - r["matched_" + quantity]
                        for r in chosen
                    )
                    if chosen
                    else None
                )
            report.append(summary)
    groups = defaultdict(list)
    for r in locations:
        groups[(r["series"], r["level"], r["test"], r["strength"])].append(r)
    layout = []
    for (series, t, rep, s), d in sorted(groups.items()):
        require(
            len({r["design"] for r in d}) == len(d) == 12, "Incomplete layout summary"
        )
        summary = dict(series=series, level=t, test=rep, strength=s, n=len(d))
        summary.update(
            {
                k: fmean(r[k] for r in d)
                for k in d[0]
                if k.startswith(("pooled_", "matched_"))
                or k in ("observed", "gain_bits")
            }
        )
        layout.append(summary)
    return report, layout


def decision(report, layout):
    results = []
    for t in PRIMARY:
        row = dict(minute=t)
        for series in ("main", "control"):
            d = [
                r
                for r in report
                if r["series"] == series and r["level"] == t and r["subset"] == "inside"
            ]
            require({r["test"] for r in d} == {1, 2}, "Missing fold")
            row[series + "_min_n"] = min(r["n"] for r in d)
            for metric in ("tv", "bits"):
                row[series + "_min_" + metric] = (
                    min(r[m + "_gain_" + metric] for m in MODELS[:2] for r in d)
                    if all(r["n"] for r in d)
                    else None
                )
            conditional = [
                r
                for r in layout
                if r["series"] == series and r["level"] == t and r["strength"] == 1.0
            ]
            require(
                {r["test"] for r in conditional} == {1, 2}, "Missing conditional fold"
            )
            row[series + "_min_layout_bits"] = min(r["gain_bits"] for r in conditional)
        row["mean_pass"] = int(
            row["main_min_n"] >= 8
            and row["control_min_n"] >= 8
            and row["main_min_tv"] >= 0.02
            and row["main_min_bits"] > 0
            and row["control_min_tv"] > 0
            and row["control_min_bits"] > 0
        )
        row["layout_pass"] = int(
            row["main_min_layout_bits"] >= 0.01 and row["control_min_layout_bits"] > 0
        )
        results.append(row)
    return results


def run():
    other = extra()
    main = {i: select.timecourse(i) for i in (1, 2)}
    weights, rows, locations = [], [], []
    for name, rep in product(main[1], (1, 2)):
        training, targets = inputs(name, rep, other, main)
        dose, w, metadata = fit_model(training, name, 3 - rep)
        weights.append(metadata)
        pooled = training.sum(0)
        for key, h, ref in targets:
            rows.append(reconstruction(key, h, ref, dose, w))
            for s in STRENGTHS:
                locations.append(conditional(key, h, ref, pooled, s))
    report, layout = summarize(rows, locations)
    return {
        "fits": weights,
        "reconstruction": rows,
        "layout": locations,
        "reference_means": report,
        "layout_means": layout,
        "reference_decision": decision(report, layout),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run()
    for k, d in data.items():
        table(k, d, args.write, directory=select.RESULTS)
    print("Same mean. Average TV over designs in the dose range")
    for r in data["reference_means"]:
        if r["level"] in PRIMARY and r["subset"] == "inside":
            values = "  ".join(
                f"{r[m + '_tv']:6.2%}" if r["n"] else "   n/a" for m in MODELS
            )
            print(
                f"{r['series']:7} {r['level']:3} min  replicate {r['test']}  {r['n']:2} designs   {values}"
            )
    for r in data["reference_decision"]:
        print(
            f"{r['minute']:3} min  count criterion {bool(r['mean_pass'])}  site layout criterion {bool(r['layout_pass'])}"
        )


if __name__ == "__main__":
    main()
