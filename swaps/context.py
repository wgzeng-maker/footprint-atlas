"""Check the same two reporter positions with altered labeling or protein context."""

from itertools import product
import csv
import io
from zipfile import ZipFile

from activation.extract import member
from exposure import source as public, panel
from mixtures.time_source import libraries as main_libraries
from patches.tables import data, emit, require
from . import additional, pairs, times

TAGS = {
    ("opJS45_pilot", ""): "induced",
    ("rtetr_only_baf", ""): "rtetr",
    ("rtetr_only_mtase_tc", "3.25"): "label3",
    ("rtetr_only_mtase_tc", "15.0"): "label15",
    ("rtetr_only_mtase_tc", "30.0"): "label30",
}


def verify(archive, runs):
    public.catalog(archive)
    designs = panel.names()
    samples, seen = {}, set()
    with ZipFile(archive) as z, io.TextIOWrapper(member(z, "Table 3.txt")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            assay = r["experiment_name"], r["methylation_time_min"]
            if (
                assay not in TAGS
                or r["dox"] != "True"
                or r["drug"]
                or r["Include"] != "True"
            ):
                continue
            d = designs.get(r["amplicon"])
            if d is None or not d[0]:
                continue
            group = TAGS[assay]
            pilot = group == "induced"
            require(
                r["pool"] == ("opJS5" if pilot else "opJS45")
                and r["dox_conc"] == "1000.0"
                and r["dox_time_min"] == "1440.0"
                and r["effector"] == ("" if pilot else "rtetr_only")
                and not any(
                    r[k]
                    for k in (
                        "drug_time_min",
                        "drug_washout_time",
                        "dox_washout_time",
                        "ifn",
                        "mtase_amount",
                    )
                )
                and d == (int(r["background"]), int(r["n_tfbs"])),
                "Mismatched reporter",
            )
            rep = float(r["biorep"])
            require(rep in pairs.REPS, "Replicate")
            key = group, int(rep)
            require(
                (*key, *d) not in seen
                and samples.setdefault(key, r)["sample"] == r["sample"]
                and f"b{int(rep)}" in r["sample"],
                "Sample identity",
            )
            seen.add((*key, *d))
    require(len(seen) == 200, "Expected 20 constructs in each of ten libraries")
    records = public.make_inputs(samples, runs, calibration=False)
    # The published labeling and pilot projections contain the other read end.
    known = {
        (
            "induced" if r["group"] == "alpha_control_extra" else r["group"],
            int(r["rep"]),
        ): r["run"]
        for r in panel.libraries()
        if r["group"] in ("alpha_control_extra", "label3", "label15", "label30")
    }
    observed = {
        (r["group"], int(r["rep"])): r["run"] for r in records if r["group"] != "rtetr"
    }
    require(len(known) == 8 and known == observed, "Earlier projections differ")
    return records


def libraries():
    rows = data(pairs.ROOT / "context.csv")
    old = {
        r["run"] for r in main_libraries() + additional.libraries() + times.libraries()
    }
    require(
        len(old) == 38
        and len({r["run"] for r in rows} - old) == len(rows) == 10
        and {(r["group"], int(r["rep"])) for r in rows}
        == set(product(TAGS.values(), pairs.REPS)),
        "Unexpected context libraries",
    )
    return rows


def finish(rows, write):
    require(len(rows) == 10 * 80 * 9, "Incomplete local recount")
    emit("context.csv.gz", additional.ordered(rows), write, pairs.OUT)


def main():
    additional.recount(
        __doc__, "context.csv", "context.csv.gz", verify, libraries, finish
    )


if __name__ == "__main__":
    main()
