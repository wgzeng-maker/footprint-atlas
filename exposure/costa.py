"""Map every paired Costa contrast by accession, dose, expression sort and replicate."""

import argparse
import csv
from itertools import product
from activation.extract import require
from activation.tables import table
from expression import source as exp
from .source import ROOT, ena, fastq_fields, library_table

# GEO's pairing of experiments and samples is not in numeric order for dose 4.
EXPERIMENTS = [
    302,
    303,
    304,
    305,
    306,
    307,
    308,
    309,
    310,
    311,
    313,
    312,
    314,
    315,
    316,
    317,
]


def build(fetch=ena):
    records = []
    for number, (d, r, group) in zip(
        EXPERIMENTS, product(exp.DOSES, exp.REPS, exp.LABELS), strict=True
    ):
        accession = f"SRX35042{number}"
        gsm, _ = exp.file_id(d, r, group, "reporter", "full")
        (x,) = fetch(accession)
        require(
            x["library_name"] == gsm
            and f"({group.title()})" in x["sample_title"]
            and f"{d} ng/mL" in x["sample_title"]
            and f"replicate {r}" in x["sample_title"],
            "Inconsistent expression library",
        )
        records.append(
            dict(
                experiment=accession,
                dose=d,
                **fastq_fields(x, "costa", group.lower(), r, gsm),
            )
        )
    require(len({r["run"] for r in records}) == 16, "Expected 16 runs")
    for a, b in zip(
        records[:2], [x for x in library_table() if x["study"] == "costa"], strict=True
    ):
        require(
            all(str(a[k]) == v for k, v in b.items()), "Different calibration reads"
        )
    return records


def libraries():
    with (ROOT / "sorted_libraries.csv").open(encoding="ascii", newline="") as f:
        rows = list(csv.DictReader(f))
    require(len(rows) == len({x["run"] for x in rows}) == 16, "Sorted library list")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    v = build()
    table("sorted_libraries", v, args.write, directory=ROOT)
    print(
        sum(x["pairs"] for x in v),
        "sorted sample read pairs checked against ENA metadata.",
    )


if __name__ == "__main__":
    main()
