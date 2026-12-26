"""Apply the three fixed scores in a second replicate, with explicit controls."""

import argparse
import csv
import gzip
import io
from math import log, sqrt
import numpy as np

from activation.extract import require
from activation.tables import table
from exposure import costa, spike_raw
from . import select, geometry

FAMILY = (3 + 5 * 2 * 2) * 6
ALPHA = 0.05
CUTOFF = 0.02


def saved():
    with (select.RESULTS / "selected.csv").open(encoding="ascii", newline="") as f:
        choices = list(csv.DictReader(f))
    # The longest contiguous score table has 16,384 cells.
    with gzip.open(select.FILE, "rt", encoding="ascii", newline="") as f:
        payload = f.read()
    old = csv.field_size_limit()
    try:
        csv.field_size_limit(400000)
        scores = list(csv.DictReader(io.StringIO(payload)))
    finally:
        csv.field_size_limit(old)
    require(len(scores) == 3 * len(choices) == 24, "Training choices")
    return choices, scores


def raw_panels(rep):
    inputs = {x["run"]: x for x in costa.libraries()}
    data = []
    for r in spike_raw.stored():
        lib = inputs[r["run"]]
        if int(lib["rep"]) == rep:
            data.append(
                dict(
                    dose=lib["dose"],
                    sort=lib["group"].upper(),
                    short_complete=r["kept"],
                    **r,
                )
            )
    return {
        m: tuple(
            select.matrix([r for r in data if r["method"] == m and r["assay"] == assay])
            for assay in ("reporter", "spike")
        )
        for m in spike_raw.METHODS
    }


def scores_for(x, weights):
    a = [w for w in weights if (w["study"], w["view"]) == (x["study"], x["view"])]
    require(
        [int(w["middle"]) for w in a] == [0, 1, 2]
        and all(
            w["design"] == x["design"] and int(w["train"]) == int(x["train"]) for w in a
        ),
        "Missing frozen scores",
    )
    scores = np.array([v["score"].split("|") for v in a], dtype=float)
    require(
        np.isfinite(scores).all() and scores.min() >= 0 and scores.max() <= 1,
        "Unbounded scores",
    )
    return scores


def pairwise(x, mode, h, control, scores, formal):
    study = x["study"]
    labels = [x[k] for k in ("a", "b", "c")]
    j = [select.COLUMNS[study].index(v) for v in labels]
    a = h[j]
    means = geometry.probabilities(a) @ scores.T
    gaps = geometry.margins(means)
    marginal, _ = select.view_of(a, "sites")
    site_best = float(geometry.triangle(marginal, linear=True)[0].min())
    count, _ = select.view_of(a, "counts")
    count_best = float(geometry.triangle(count)[0].min())
    sizes = a.sum(1)
    modes = {"measured": (gaps, 1 / sizes)}
    if control is not None:
        b = control[j]
        base = geometry.probabilities(b) @ scores.T
        modes["subtract"] = (gaps - geometry.margins(base), 1 / sizes + 1 / b.sum(1))
    out = []
    report = []
    for field, (ds, inverse) in modes.items():
        tag = dict(
            study=study,
            train=int(x["train"]),
            test=3 - int(x["train"]),
            view=x["view"],
            design=x["design"],
            mode=mode,
            estimate=field,
        )
        lower = []
        for i, (m, v) in enumerate(
            (m, v) for m, a0, b0 in geometry.ORIENT for v in (a0, b0)
        ):
            bound = None
            if formal:
                penalty = sqrt(0.5 * log(FAMILY / ALPHA) * (inverse[m] + inverse[v]))
                bound = float(ds[i] - penalty)
                lower.append(bound)
            out.append(
                dict(
                    **tag,
                    high=labels[m],
                    against=labels[v],
                    n_high=int(sizes[m]),
                    n_other=int(sizes[v]),
                    n_control_high=int(b[m].sum()) if control is not None else None,
                    n_control_other=int(b[v].sum()) if control is not None else None,
                    first=float(means[m, m]),
                    second=float(means[v, m]),
                    first_control=float(base[m, m]) if control is not None else None,
                    second_control=float(base[v, m]) if control is not None else None,
                    gap=float(ds[i]),
                    iid_lower=bound,
                )
            )
        raw = field == "measured"
        report.append(
            dict(
                **tag,
                minimum=float(ds.min()),
                lower=min(lower) if formal else None,
                read_pass=int(min(lower) > 0) if formal else None,
                size_pass=int(ds.min() > CUTOFF),
                optimized_sites=site_best if raw else None,
                optimized_count=count_best if raw else None,
                beyond_sites=float(ds.min() - site_best) if raw else None,
                beyond_count=float(ds.min() - count_best) if raw else None,
            )
        )
    return out, report


def evaluate(choices, weights, rep, raw=False):
    time = select.timecourse(rep)
    modes = {
        m: tuple(select.sorted_hist(rep, m, a) for a in ("reporter", "spike"))
        for m in ("dedup", "full")
    }
    if raw:
        modes.update(raw_panels(rep))
    out, report = [], []
    for x in choices:
        require(int(x["train"]) != rep and rep in (1, 2), "Same replicate")
        scores = scores_for(x, weights)
        tables = {"calls": (time[x["design"]], None)} if x["study"] == "time" else modes
        for key, (h, c) in tables.items():
            record, summary = pairwise(
                x, key, h, c, scores, rep == 2 and key in ("dedup", "full", "calls")
            )
            out.extend(record)
            report.extend(summary)
    if rep == 2:
        require(sum(r["iid_lower"] is not None for r in out) == FAMILY, "Multiplicity")
    return out, report


def decision(data):
    rows = []
    for study, view in [(k, v) for k, vs in select.VIEWS.items() for v in vs]:
        current = [v for v in data if v["study"] == study and v["view"] == view]
        main = [v for v in current if v["train"] == 1 and v["lower"] is not None]
        reverse = [v for v in current if v["train"] == 2]
        sensitivity = [
            v for v in current if v["train"] == 1 and v["mode"] in spike_raw.METHODS
        ]
        sizes = [v["beyond_sites"] for v in main if v["estimate"] == "measured"]
        counts = [v["beyond_count"] for v in main if v["estimate"] == "measured"]
        require(len(main) == (1 if study == "time" else 4), "Incomplete decision")
        rows.append(
            dict(
                study=study,
                view=view,
                selected=main[0]["design"],
                min_gap=min(v["minimum"] for v in main),
                lower=min(v["lower"] for v in main),
                above_two=int(all(v["size_pass"] for v in main)),
                lower_positive=int(all(v["read_pass"] for v in main)),
                min_site_gain=min(sizes),
                min_count_gain=min(counts),
                beyond_sites=int(min(sizes) > CUTOFF),
                beyond_count=int(min(counts) > CUTOFF),
                reverse=min((v["minimum"] for v in reverse), default=None),
                processing=min((v["minimum"] for v in sensitivity), default=None),
            )
        )
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    given, weights = saved()
    edges, summary = evaluate(given, weights, 2, raw=True)
    choice2, weights2 = select.select(2)
    other, reverse = evaluate(choice2, weights2, 1)
    rows = decision(summary + reverse)
    for k, x in (
        ("reverse_choices", choice2),
        ("gaps", edges + other),
        ("held", summary + reverse),
        ("decision", rows),
    ):
        table(k, x, args.write, directory=select.RESULTS)
    for x in rows:
        print(
            f"{x['study']:5}  {x['view']:<8}  held minimum {x['min_gap']:+7.2%}  read-only lower check {x['lower']:+7.2%}"
        )


if __name__ == "__main__":
    main()
