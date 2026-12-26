"""Check calibration, rank the paired libraries and evaluate the recorded screen."""

import argparse
import csv
import gzip
from itertools import product
from statistics import mean

import numpy as np

from activation.extract import require
from activation.tables import table
from expression import source as costa
from .model import (
    ORDER,
    CONTRASTS,
    GROUPS,
    array,
    score,
    bounds,
    unpack,
    freeze,
    sorted_scores,
)
from .reads import METHODS, PROBES, GROUPS as MASK, OFFSET
from .recount import MODES, stored
from .source import library_table, ROOT

OUT = ROOT / "results"


def keyed(rows, keys):
    data = {tuple(x[k] for k in keys): x for x in rows}
    require(len(data) == len(rows), "Repeated condition")
    return data


def calibrate(libraries, histograms):
    source = {}
    with gzip.open(
        costa.ROOT / "positions.csv.gz", "rt", encoding="ascii", newline=""
    ) as f:
        for x in csv.DictReader(f):
            if x["assay"] == "reporter":
                source.setdefault((x["gsm"], x["mode"]), []).append(x)
    results = []
    for label, m, k in product(("off", "on"), METHODS, MODES):
        r = libraries[label, "1"]
        ref = source[r["sample"], "full" if k == "full" else "dedup"]
        require(
            [int(x["position"]) + OFFSET for x in ref] == list(PROBES),
            "Read grid mismatch",
        )
        row = histograms[r["run"], m, k]
        truth = np.array([1 - int(x["protected"]) / int(x["called"]) for x in ref])
        errors = array(row["marks"], len(ref)) / int(row["rows"]) - truth
        group = {s + "_bias": float(errors[v].mean()) for s, v in MASK.items()}
        mae = float(abs(errors).mean())
        ok = (
            mae < 0.03 and max(abs(group[s + "_bias"]) for s in ("down", "gap")) <= 0.04
        )
        results.append(
            dict(
                group=label,
                method=m,
                mode=k,
                run=r["run"],
                reported_rows=int(ref[0]["rows"]),
                kept=int(row["rows"]),
                mae=mae,
                largest=float(abs(errors).max()),
                **group,
                meets=int(ok),
            )
        )
    return results


def coverage(libraries, quality, histograms):
    rows = []
    for source in libraries.values():
        run = source["run"]
        for method in METHODS:
            q = quality[run, method]
            full = histograms[run, method, "full"]
            unique = histograms[run, method, "unique"]
            n = int(q["complete"])
            require(
                int(source["pairs"]) == int(q["pairs"])
                and n == int(full["rows"])
                and int(q["pairs"])
                >= int(q["assigned"])
                >= int(q["converted"])
                >= int(q["joint"])
                >= n
                >= int(unique["rows"])
                > 1,
                "Read ledger",
            )
            row = dict(
                run=run, group=source["group"], rep=int(source["rep"]), method=method
            )
            row.update(
                {
                    key: int(q[key])
                    for key in ("pairs", "assigned", "converted", "joint", "complete")
                }
            )
            row["distinct"] = int(unique["rows"])
            row["eligible"] = int(min(n, row["distinct"]) >= 500)
            row["fraction_complete"] = n / row["converted"]
            for end, width in [("short", 235), ("long", 374)]:
                row[end + "_residual"] = int(q["unexpected_" + end]) / int(
                    q["control_" + end]
                )
                row[end + "_error"] = int(q["dist_" + end]) / (n * width)
            for counts in (full, unique):
                _, h = unpack(counts)
                marks = array(counts["marks"], 53)
                require(
                    all(
                        int(marks[MASK[name]].sum()) == int(np.arange(len(b)) @ b)
                        for name, b in h.items()
                    ),
                    "Region total",
                )
            rows.append(row)
    return rows


def compare(libraries, quality, histograms, models):
    comparisons = []
    missing = []
    for name, rep, method in product(ORDER, ("1", "2"), METHODS):
        left, right = [libraries[label, rep]["run"] for label in CONTRASTS[name]]
        key = dict(contrast=name, rep=int(rep), method=method, left=left, right=right)
        a, b = [quality[v, method] for v in (left, right)]
        missing.append(
            dict(
                **key,
                joint_left=int(a["joint"]),
                joint_right=int(b["joint"]),
                **bounds(a, b),
            )
        )
        for mode in MODES:
            x, y = [histograms[v, method, mode] for v in (left, right)]
            comparisons.append(
                dict(
                    **key,
                    mode=mode,
                    n_left=int(x["rows"]),
                    n_right=int(y["rows"]),
                    **score(x, y, models[mode]),
                )
            )
    return comparisons, missing


def decision(rows, missing, calibration):
    out = []
    for c, m, k in product(ORDER, METHODS, MODES):
        selected = [
            x for x in rows if (x["contrast"], x["method"], x["mode"]) == (c, m, k)
        ]
        b = [x for x in missing if (x["contrast"], x["method"]) == (c, m)]
        require(
            {x["rep"] for x in selected} == {1, 2} and len(selected) == len(b) == 2,
            "Replicates",
        )
        intended = "gap" if c == "dose" else "down"
        sign = -1 if c == "dose" else 1
        ok = all(
            x["meets"] for x in calibration if x["method"] == m and x["mode"] == "full"
        )
        enough = min(min(r["n_left"], r["n_right"]) for r in selected) >= 500
        effects = {
            v: mean(x[v] for x in selected)
            for v in [*(g + "_rank" for g in GROUPS), "score_rank", "down_minus_gap"]
        }
        rule = c in ORDER[:3]
        direction = all(
            x[intended + "_rank"] > 0.5 and sign * x["down_minus_gap"] > 0
            for x in selected
        )
        gap = sign * effects["down_minus_gap"] >= 0.02
        if k == "full":
            consistent = all(
                x[intended + "_min"] > 0.5
                and (x["diff_min"] > 0 if sign == 1 else x["diff_max"] < 0)
                for x in b
            )
        else:
            consistent = None
        out.append(
            dict(
                contrast=c,
                method=m,
                mode=k,
                **effects,
                calibration=int(ok),
                support=int(enough),
                both_directions=int(direction) if rule else None,
                two_points=int(gap) if rule else None,
                passes=int(ok and enough and direction and gap) if rule else None,
                signs_guaranteed=int(consistent)
                if rule and consistent is not None
                else None,
            )
        )
    return out


def panels():
    with (ROOT / "anchors.csv").open(encoding="ascii", newline="") as f:
        data = keyed(list(csv.DictReader(f)), ("group", "rep", "background", "sites"))
    out = []
    for name, rep, bg, n in product(ORDER, "12", "012", "5678"):
        if name.startswith("alpha") and bg != "0":
            continue
        x, y = (data[tag, rep, bg, n] for tag in CONTRASTS[name])

        def summarize(v):
            hist = array(v["binding"], int(n) + 1)
            size = int(v["rows"])
            require(hist.sum() == size > 0, "Binding histogram")
            return float(hist @ np.arange(len(hist)) / size), int(v["active"]) / size

        x0, x1 = summarize(x)
        y0, y1 = summarize(y)
        out.append(
            dict(
                contrast=name,
                rep=int(rep),
                background=int(bg),
                sites=int(n),
                left=x["run"],
                right=y["run"],
                tf_left=x0,
                tf_right=y0,
                tf_difference=x0 - y0,
                active_left=x1,
                active_right=y1,
                active_difference=x1 - y1,
            )
        )
    return out


def analysis():
    libraries = keyed(library_table(), ("group", "rep"))
    q = keyed(stored("quality"), ("run", "method"))
    hist = keyed(stored("histograms"), ("run", "method", "mode"))
    require(len(q) == 96 and len(hist) == 192, "Raw count ledger")
    models = freeze()
    calibration = calibrate(libraries, hist)
    checks = coverage(libraries, q, hist)
    pairs, missing = compare(libraries, q, hist, models)
    result = decision(pairs, missing, calibration)
    return dict(
        calibration=calibration,
        coverage=checks,
        paired=pairs,
        missing=missing,
        decision=result,
        reference=panels(),
        sorted=sorted_scores(),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    outputs = analysis()
    for stem, rows in outputs.items():
        table(stem, rows, args.write, directory=OUT)
    main = [r for r in outputs["decision"] if r["method"] == "gapped"]
    print("Average rank on the first sample, 50% is even. The screen uses both modes.")
    print("Comparison  mode         D       G   three counts")
    for r in main:
        print(
            f"{r['contrast']:<11} {r['mode']:<6} {r['down_rank']:7.2%} {r['gap_rank']:7.2%} {r['score_rank']:11.2%}"
        )
    print(
        "Main screen passed"
        if all(x["passes"] for x in main if x["contrast"] in ORDER[:3])
        else "Main screen did not pass"
    )


if __name__ == "__main__":
    main()
