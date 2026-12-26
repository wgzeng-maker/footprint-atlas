"""Aggregate signed warnings and evaluate the 48 saved prediction checks."""

import argparse
from collections import Counter
from .tables import read, emit, number
from footprint_atlas.combination_summary import (
    benchmarks,
    compare,
    inventory,
    rank,
    records,
    metrics,
)


def role(w, c):
    return (
        "R"
        if w["window"].startswith("R")
        else "W pilot"
        if any("double" in other for other in w["combinations"])
        else "W other",
        "unknown" if c["motif"] is None else "same CTCF" if c["motif"] else "other",
    )


def by_role(doc):
    hist = {}
    for w in doc["windows"]:
        for c in w["combinations"]:
            for window in ("all", w["window"]):
                tag = (window, *role(w, c))
                n = hist.setdefault(tag, Counter())
                n["cases"] += 1
                n["five"] += int(abs(c["changes"][0] - c["changes"][1]) == 5)
                n["doubles"] += int("double" in c)
                for r in c["rules"][:2]:
                    n[r["family"] + "_warning"] += int(bool(r["event"]))
                    n[r["family"] + "_repeated"] += int(
                        r["status"] in ("repeated", "passed")
                    )
                    n[r["family"] + "_passed"] += int(r["status"] == "passed")
    for (window, panel, motif), x in sorted(hist.items()):
        yield dict(window=window, panel=panel, match=motif, **x)


def case_rows(items):
    for w, c in items:
        rule = c["rules"][1]
        for period in ("check", "extra"):
            if period not in c:
                continue
            b = c[period]
            row = dict(
                window=w,
                combination=c["key"],
                archived_double=c["double"],
                batch=period,
                draws=2 * b["half"],
                readouts=b["pair_count"],
                left=rule["sites"][0],
                right=rule["sites"][1],
                shortfall=metrics(c)["shortfall"],
                single_deficit=metrics(c)["site"],
                largest_single_distance=metrics(c)["movement"],
                event=" ".join(map(str, rule["event"])),
                realized=number(b["realized"]),
                selected=number(b["selected"]),
                whole=number(b["global_mean"]),
                sites=number(b["components"]["sites"]),
                disagreement=number(b["components"]["disagreement"]),
            )
            for measure in ("loss", "bits", "all_loss"):
                for name in sorted(b[measure]):
                    row[measure + "_" + name] = number(b[measure][name])
            yield row


def panel_scores(items, fn):
    for panel in ["WR", "R", "W"]:
        for row in benchmarks([(w, c) for w, c in items if w[0] in panel], fn):
            yield dict(panel=panel, **{k: number(v) for k, v in row.items()})


def report(doc, write=False):
    items = [(w, c) for w, c in records(doc) if "check" in c]
    assert len(items) == 48 and len({w for w, c in items}) == 18
    emit(
        "warnings.csv", (dict(family=f, **x) for f, x in inventory(doc).items()), write
    )
    emit("context.csv", by_role(doc), write)
    emit("doubles.csv", case_rows(items), write)
    emit("ranking.csv", panel_scores(items, rank), write)
    emit("performance.csv", panel_scores(items, compare), write)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    report(read(), opts.write)
