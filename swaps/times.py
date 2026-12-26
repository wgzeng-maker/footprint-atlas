"""Verify and reproject the remaining collections from the main time course."""

import csv
import io
from itertools import product
from zipfile import ZipFile

from activation.extract import member, require
from exposure import panel, source as public
from mixtures.time_source import libraries as earlier
from patches.tables import data, emit
from . import additional, pairs

NEW = (1, 10, 30, 1440)
TIMES = (0, 1, 10, 30, 120, 480, 1440, 2880)


def verify(archive, runs):
    public.catalog(archive)
    layout = panel.names()
    matched = {}
    seen = set()
    with ZipFile(archive) as z, io.TextIOWrapper(member(z, "Table 3.txt")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if (
                r["experiment_name"] != "doxtimecourse"
                or r["Include"] != "True"
                or r["amplicon"] not in layout
                or layout[r["amplicon"]][0] == 0
            ):
                continue
            d = layout[r["amplicon"]]
            t = float(r["dox_time_min"] or 0)
            q = float(r["biorep"])
            require(
                t in TIMES
                and q in pairs.REPS
                and r["pool"] == "opJS45"
                and r["dox"] == str(t != 0)
                and float(r["dox_conc"] or 0) == (1000 if t else 0)
                and d == (int(r["background"]), int(r["n_tfbs"]))
                and not any(
                    r[k]
                    for k in (
                        "drug",
                        "effector",
                        "ifn",
                        "drug_time_min",
                        "dox_washout_time",
                        "drug_washout_time",
                    )
                ),
                "Treatment identity",
            )
            key = f"minute{int(t)}", int(q)
            require(
                f"_b{int(q)}_" in r["sample"]
                and matched.setdefault(key, r)["sample"] == r["sample"]
                and (*key, *d) not in seen,
                "Sample identity",
            )
            seen.add((*key, *d))
    require(len(seen) == 320, "Expected the full template panel")
    rows = public.make_inputs(matched, runs, calibration=False)
    existing = {
        (0 if r["group"] == "untreated" else int(r["minute"]), int(r["rep"])): r["run"]
        for r in additional.libraries() + earlier()
        if r["group"] in ("untreated", "main")
    }
    more = []
    for row in rows:
        t = int(row["group"][6:])
        if t in NEW:
            more.append(row)
        else:
            require(
                existing.pop((t, int(row["rep"]))) == row["run"], "Collection changed"
            )
    require(len(more) == 8 and not existing, "Unexpected collections")
    return more


def libraries():
    rows = data(pairs.ROOT / "timepoints.csv")
    require(
        len({r["run"] for r in rows}) == len(rows) == 8
        and {(r["group"], int(r["rep"])) for r in rows}
        == set(product((f"minute{t}" for t in NEW), pairs.REPS)),
        "Collection identity",
    )
    return rows


def finish(rows, write):
    require(len(rows) == 8 * 80 * 9, "Incomplete collections")
    emit("timepoints.csv.gz", additional.ordered(rows), write, pairs.OUT)


def main():
    additional.recount(
        __doc__, "timepoints.csv", "timepoints.csv.gz", verify, libraries, finish
    )


if __name__ == "__main__":
    main()
