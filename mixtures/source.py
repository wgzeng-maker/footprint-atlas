"""Recount the dose series and the separate drug-free control libraries."""

import argparse
import csv
import gzip
import io
import re
from pathlib import Path
from zipfile import ZipFile

from activation.extract import member, reduce_calls, reconcile, require
from activation.tables import table
from exposure.source import catalog
from exposure.panel import names

ROOT = Path(__file__).resolve().parent
DOSES = (1, 4, 16, 64, 250, 1000, 4000)
OTHER = (10, 30, 120, 480, 1440)


def metadata(f):
    layout = names()
    records = {}
    for r in csv.DictReader(f, delimiter="\t"):
        if (
            r["experiment_name"] not in ("doxdose1", "drug_timecourse")
            or r["drug"]
            or r["Include"] != "True"
            or r["amplicon"] not in layout
        ):
            continue
        bg, n = layout[r["amplicon"]]
        if not 5 <= n <= 8:
            continue
        dose = int(float(r["dox_conc"]))
        time = int(float(r["dox_time_min"]))
        reported = int(float(r["biorep"]))
        sample = r["sample"]
        (label,) = re.findall(r"[-_]b([12])(?:_|-|$)", sample)
        # Column name_rep preserves the sample tag even in the early controls
        # where biorep conflicts. All pairings are evaluated downstream.
        tag = int(label)
        series = "dose" if r["experiment_name"] == "doxdose1" else "control"
        require(
            r["pool"] == "opJS45"
            and r["dox"] == "True"
            and int(r["background"]) == bg
            and int(r["n_tfbs"]) == n
            and not any(
                r[k]
                for k in (
                    "drug_time_min",
                    "effector",
                    "ifn",
                    "dox_washout_time",
                    "drug_washout_time",
                )
            ),
            "Unexpected series",
        )
        if series == "dose":
            require(time == 1440 and dose in DOSES and reported == tag, "Dose identity")
        else:
            require(
                time in OTHER
                and dose == 1000
                and reported == (2 if time < 120 else tag),
                "Control metadata",
            )
        key = (sample + "-" + r["amplicon"]).encode()
        require(key not in records, "Repeated sample key")
        records[key] = ((series, bg, n, tag, time, dose, reported, sample), r)
    require(
        len(records) == len({u[:6] for u, r in records.values()}) == 288,
        "Expected 24 libraries by 12 designs",
    )
    return records


def inputs(path):
    catalog(path)  # Checks the exact supplementary archive SHA-256.
    with ZipFile(path) as arc:
        with io.TextIOWrapper(member(arc, "Table 3.txt"), encoding="utf-8") as f:
            records = metadata(f)
        with member(arc, "Table 4.txt.gz") as raw, gzip.GzipFile(fileobj=raw) as src:
            h = reduce_calls(src, records)
    out = []
    for k, (info, r) in sorted(records.items(), key=lambda kv: kv[1][0]):
        series, bg, n, rep, time, dose, reported, sample = info
        size, active = reconcile(h[k], n, r)
        out.append(
            dict(
                series=series,
                background=bg,
                sites=n,
                name_rep=rep,
                table_rep=reported,
                minute=time,
                dose=dose,
                library=sample,
                molecules=size,
                active=active,
                patterns="|".join(map(str, h[k])),
            )
        )
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = inputs(args.archive)
    table("additional", out, args.write, directory=ROOT)
    print(
        sum(r["molecules"] for r in out),
        "state calls reconciled in",
        len(out),
        "tables.",
    )


if __name__ == "__main__":
    main()
