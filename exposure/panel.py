"""Map the extra pools and verify every design against the published summary."""

import argparse
import csv
import io
from pathlib import Path
from zipfile import ZipFile

from activation.extract import member, require
from activation.tables import table
from .source import ROOT, DATASETS, catalog, ena, library_table, make_inputs

DESIGNS = [(bg, n) for bg in range(3) for n in range(9 + int(bg > 0))]
TARGET = 0, 7


def names():
    return {
        (f"opJS5_{n}xTetO_18bp_b{bg}" if bg else f"opJS4_{n}x_TetO_21bp_no_CG"): (bg, n)
        for bg, n in DESIGNS
    }


def expected(group):
    """The alpha series sequenced the first and remaining backgrounds separately."""
    if group.startswith("alpha"):
        return [d for d in DESIGNS if (d[0] > 0) == group.endswith("_extra")]
    return DESIGNS


def libraries():
    rows = [r for r in library_table() if r["study"] == "doughty"]
    with (ROOT / "extra.csv").open(encoding="ascii", newline="") as f:
        rows.extend(csv.DictReader(f))
    require(
        len(rows) == len({x["run"] for x in rows}) == 28, "Expected 28 design pools"
    )
    return rows


def measurements(origin, runs):
    records = catalog(origin)
    design = names()
    rows = {}
    extra = {}
    keys = (
        "experiment_name",
        "drug",
        "dox",
        "dox_conc",
        "dox_time_min",
        "drug_time_min",
        "biorep",
    )

    def signature(x):
        return tuple(x[k] for k in keys)

    wanted = {
        signature(r): (group + "_extra", rep)
        for (group, rep), r in records.items()
        if group.startswith("alpha")
    }
    require(len(wanted) == 6, "Extra library design")
    controls = {}
    with (
        ZipFile(origin) as arc,
        io.TextIOWrapper(member(arc, "Table 3.txt"), encoding="utf-8") as f,
    ):
        for x in csv.DictReader(f, delimiter="\t"):
            if x["Include"] != "True" or x["amplicon"] not in design:
                continue
            bg, n = design[x["amplicon"]]
            key = (x["sample"], bg, n)
            require(
                key not in rows
                and int(x["background"]) == bg
                and int(x["n_tfbs"]) == n,
                "Repeated source row or layout",
            )
            rows[key] = x
            if (bg, n) == (1, 7) and signature(x) in wanted and x["pool"] == "opJS5":
                i = wanted[signature(x)]
                require(i not in extra, "Duplicate opJS5 sample")
                extra[i] = x
            # Untreated reference levels in a second series with the same induction.
            if (
                x["experiment_name"] == "doxtimecourse"
                and x["pool"] == "opJS45"
                and not x["drug"]
                and x["dox_conc"] == "1000.0"
                and x["dox_time_min"] == "1440.0"
                and not x["dox_washout_time"]
            ):
                controls[int(float(x["biorep"]))] = x["sample"]
    require(
        extra.keys() == set(wanted.values()) and set(controls) == {1, 2},
        "Missing library matches",
    )
    new = make_inputs(extra, runs, calibration=False)
    main = [
        dict(x, rep=int(x["rep"])) for x in library_table() if x["study"] == "doughty"
    ]
    out = []
    for lib in (
        main
        + new
        + [
            dict(sample=controls[i], group="time_control", rep=i, run="")
            for i in (1, 2)
        ]
    ):
        for bg, n in expected(lib["group"]):
            v = rows[lib["sample"], bg, n]
            size = int(v["molecules"])
            active = float(v["fraction_promoters_active"]) * size
            bound = float(v["avg_tf_bound"]) * size
            require(
                size > 0
                and abs(active - round(active)) < 1e-7
                and abs(bound - round(bound)) < 1e-7,
                "Non-integral calls",
            )
            out.append(
                dict(
                    group=lib["group"],
                    rep=lib["rep"],
                    run=lib["run"],
                    background=bg,
                    sites=n,
                    rows=size,
                    active=round(active),
                    bound=round(bound),
                )
            )
    require(len(out) == len(DESIGNS) * 24, "Missing published design")
    return new, out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    extra, designs = measurements(args.archive, ena(DATASETS[0]))
    table("extra", extra, args.write, directory=ROOT)
    table("published", designs, args.write, directory=ROOT)
    print(
        len(extra),
        "additional libraries and",
        len(designs),
        "published reporter summaries verified.",
    )


if __name__ == "__main__":
    main()
