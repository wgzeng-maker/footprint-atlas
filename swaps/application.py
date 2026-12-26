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


def export(tables):
    for item in links.ALL:
        b, k, t = item
        for z, x, y in links.samples(tables, item, links.PRIMARY, "gapped"):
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


def artifacts(doc):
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
        emit("eight_hours.csv", export(audit.local()), args.write, audit.OUT)
    panel = coupling.table(audit.OUT / "eight_hours.csv")
    doc = coupling.run(panel, F(0))
    check(doc)
    for key, value in artifacts(doc).items():
        path = Path(__file__).parent / key
        if args.write:
            path.write_text(value, encoding="utf-8")
        else:
            require(path.read_text(encoding="utf-8") == value, "Rebuild " + key)
        print(key, len(value), "characters")


if __name__ == "__main__":
    main()
