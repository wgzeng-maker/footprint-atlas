"""Publish a compact view for every archived substitution. Keep the highlights exact."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from activation.tables import table
from footprint_atlas import data, store, association as a, association_report as ar
from footprint_atlas.core import check
from . import compare


def extract(r):
    return {
        k: (v * 1e8 if k in ("numerator", "weight") and v is not None else v)
        for k, v in r.items()
        if k
        not in (
            "version",
            "source",
            "grid_changed",
            "common_change",
            "original_rows",
            "alternative_rows",
            "mixed_pilot",
            "probes",
        )
    }


def expose(r, ledger):
    for k in np.flatnonzero(ledger[:, 2])[np.argsort(ledger[ledger[:, 2] > 0, 2])]:
        yield dict(
            edit=r["edit"], **dict(zip(a.FIELDS, map(int, ledger[k]), strict=True))
        )


def graph_check(graph, r, pos):
    tree = ET.parse(graph)
    nodes = tree.findall(".//{*}node")
    links = tree.findall(".//{*}edge")
    check(len(nodes) == len(pos) and len(links) == len(r["probes"]), "Graph size")
    ids = {t.attrib["id"] for t in nodes}
    check(ids == {"p" + str(p) for p in pos}, "Positions")
    for e, expected in zip(links, r["probes"], strict=True):
        check(
            e.attrib["source"] == "p" + str(expected["left"])
            and e.attrib["target"] == "p" + str(expected["right"]),
            "Graph endpoints",
        )
        cells = {p.attrib["key"]: p.text for p in e}
        for k, v in expected.items():
            if v is None or k in ("left", "right"):
                continue
            check(
                cells["original_fraction" if k == "observed" else k]
                == (str(v).lower() if isinstance(v, bool) else str(v)),
                "Graph evidence",
            )


def records(base):
    if base:
        store.verify(base)
        with gzip.open(base / ar.FILE, "rt") as f:
            report = json.load(f)
        check(
            report["options"] == vars(a.Options())
            and report["format"] == ar.LABEL
            and not report["all_links"],
            "Expected default report",
        )
        saved = {r["edit"]: r for r in report["records"]}
        check(len(saved) == 790 == len(report["records"]), "Archive export")
    for w in data.checked(data.files("archive"), "predicted"):
        for tag in sorted(w.edits):
            r, _, ledger = a.compute(w, tag, a.Options())
            if base:
                check(saved.pop(r["edit"]) == r, "Exported record mismatch")
                with gzip.open(
                    base / "pairs" / (r["edit"] + ".csv.gz"), "rt", newline=""
                ) as f:
                    check(tuple(next(csv.reader(f))) == a.FIELDS, "Exported fields")
                    check(
                        np.array_equal(
                            np.loadtxt(f, delimiter=",", dtype=np.int64), ledger
                        ),
                        "Exported pair products",
                    )
                graph_check(
                    base / "networks" / (r["edit"] + ".graphml"), r, w.positions["WT"]
                )
            yield r, ledger
    if base:
        check(not saved, "Missing edit")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument(
        "--report", type=Path, help="Also inspect the full default --archive export"
    )
    args = p.parse_args()
    records_out = []
    probes = []
    for r, ledger in records(args.report):
        records_out.append(extract(r))
        probes.extend(expose(r, ledger))
    table("panel", records_out, args.write, directory=compare.OUT)
    table("highlights", probes, args.write, directory=compare.OUT)
    print(
        len(records_out),
        "edits,",
        sum(r["pairs"] for r in records_out),
        "pairs,",
        len(probes),
        "pilot highlights",
    )


if __name__ == "__main__":
    main()
