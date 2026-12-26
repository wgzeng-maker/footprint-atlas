"""Export the measured eight-hour family and check it with the ordinary reader."""

import argparse
from fractions import Fraction as F
from pathlib import Path
from . import audit, links
from patches.tables import data, emit, require
from footprint_atlas import coupling, store, web
from footprint_atlas.coupling_cli import graph


def name(bg, slot):
    return f"B{bg}-{int(slot) - 1}to{slot}"


def export(tables, groups=links.PRIMARY):
    for item in links.ALL:
        b, k, t = item
        for z, x, y in links.samples(tables, item, groups, "gapped"):
            values = (
                name(b, k),
                z["series"] + z["rep"],
                z["left"],
                z["right"],
                *audit.ledger(x),
                *audit.ledger(y),
            )
            yield dict(zip(coupling.FIELDS, values, strict=True))


def check(doc):
    index = {
        (name(r["background"], r["slot"]), int(r["left"]), int(r["right"])): r
        for r in data(audit.OUT / "edges.csv")
    }
    require(len(doc["rows"]) == doc["family"] == len(index) == 162, "Family size")
    for r in doc["rows"]:
        old = index.pop((r["edit"], r["left"], r["right"]))
        require(
            int(old["gapped"]) == r["sign"] and r["called"] == int(old["called_only"]),
            "Different primary answer",
        )
        require(
            abs(float(r["p_adjusted"]) - float(old["adjusted"])) < 1e-9,
            "Adjusted p mismatch",
        )
    (hit,) = [r for r in doc["rows"] if r["sign"]]
    require(F(hit["break_rate"]) == F(3, 248), "Error budget changed")


def check_baseline(doc):
    index = {
        (name(r["background"], r["slot"]), int(r["left"]), int(r["right"])): r
        for r in data(audit.OUT / "baseline.csv.gz")
        if (r["series"], r["baseline"], r["comparison"]) == ("main", "0", "480")
    }
    require(
        len(doc["rows"]) == doc["family"] == len(index) == 162, "Wrong baseline family"
    )
    for r in doc["rows"]:
        old = index.pop((r["edit"], r["left"], r["right"]))
        require(
            int(old["gapped"]) == r["sign"] and r["called"] == int(old["called"]),
            "Different baseline answer",
        )
        require(
            abs(float(r["p_adjusted"]) - float(old["adjusted"])) < 1e-9,
            "Different baseline p",
        )
        for i, sample in enumerate(r["samples"], 1):
            require(
                abs(float(old["rep" + str(i)]) - sample["log_odds"]) < 1e-9,
                "Different baseline estimate",
            )
    require(
        {r["edit"]: F(r["break_rate"]) for r in doc["rows"] if r["sign"]}
        == {"B1-3to4": F(1, 2416), "B1-4to5": F(1, 1208)},
        "Wrong error budgets",
    )


def artifacts(doc):
    # These are measured, orientation-specific reporter offsets. Keep their
    # provenance distinct from optional metadata in the general CSV adapter.
    mapping = {
        name(z["background"], z["sites"]): z for z in data(audit.OUT / "layout.csv")
    }
    for r in doc["rows"]:
        q = mapping[r["edit"]]
        block = int(q["sites"])
        target = 1 + (r["left"] - 274) // 37
        require(
            (r["left"], r["right"])
            == (274 + 37 * (target - 1), 295 + 37 * (target - 1)),
            "Grid changed",
        )
        r.update(
            block=block,
            target=target,
            distance=37 * abs(target - block),
            changed_first=int(q["first"]),
            changed_last=int(q["last"]),
            changed_bases=int(q["changed"]),
        )
    if doc["baseline"]:
        doc = dict(
            doc,
            context=(
                "Doughty et al. · Human K562 reporters. A 1 means an unmarked probe. "
                "Compare the main series at 8 hours with no inducer, separately for each replicate. "
                "B1-4to5 replaces block 5 in DNA background 1. Its link at positions 496 and 517 "
                "is in unchanged block 7. The two passing links are sensitive to a few wrong calls."
            ),
        )
        return {
            "baseline.html": web.render(store.encode(doc), "coupling"),
            "baseline.graphml": graph(doc),
        }
    doc = dict(
        doc,
        context=(
            "Doughty et al. · Human K562 reporters at 8 hours. A 1 means an unmarked probe. "
            "B1-8to9 compares reporters with eight and nine intact TetO motifs in DNA background 1. "
            "All four libraries are shown separately. The passing link also passed "
            "without inducer in the main series. It fell below the evidence threshold "
            "when we kept only reads with every probe called."
        ),
    )
    return {
        "network.html": web.render(store.encode(doc), "coupling"),
        "network.graphml": graph(doc),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--rebuild", action="store_true")
    args = p.parse_args()
    if args.rebuild:
        tables = audit.local()
        emit("eight_hours.csv", export(tables), args.write, audit.OUT)
        emit(
            "main_eight.csv", export(tables, (("main", "480"),)), args.write, audit.OUT
        )
        emit("untreated.csv", export(tables, (("main", "0"),)), args.write, audit.OUT)
    panel = coupling.table(audit.OUT / "eight_hours.csv")
    doc = coupling.run(panel, F(0))
    check(doc)
    controlled = coupling.run(
        coupling.table(audit.OUT / "main_eight.csv"),
        F(0),
        baseline=coupling.table(audit.OUT / "untreated.csv"),
    )
    check_baseline(controlled)
    for key, value in (artifacts(doc) | artifacts(controlled)).items():
        path = Path(__file__).parent / key
        if args.write:
            path.write_text(value, encoding="utf-8")
        else:
            require(path.read_text(encoding="utf-8") == value, "Rebuild " + key)
        print(key, len(value), "characters")


if __name__ == "__main__":
    main()
