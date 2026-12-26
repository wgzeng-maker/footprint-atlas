"""Check the source's molecular calls for exactly the selected public libraries."""

import argparse
import csv
import gzip
import io
from pathlib import Path
from zipfile import ZipFile
from activation.extract import member, reduce_calls, reconcile, require
from activation.tables import table
from .source import ROOT, catalog, library_table


def inputs(path):
    chosen = catalog(path)
    keys = {
        row["sample"]: row["run"]
        for row in library_table()
        if row["study"] == "doughty"
    }
    by_name = {v["sample"]: key for key, v in chosen.items()}
    require(len(keys) == 22 and keys.keys() == by_name.keys(), "Unmatched source runs")
    records = {}
    with ZipFile(path) as arc:
        with io.TextIOWrapper(member(arc, "Table 3.txt"), encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                s = r["sample"]
                if (
                    s not in keys
                    or r["n_tfbs"] not in ["5", "6", "7", "8"]
                    or r["Include"] != "True"
                ):
                    continue
                group, rep = by_name[s]
                bg, n = int(r["background"]), int(r["n_tfbs"])
                require(
                    bg in (0, 1, 2) and int(float(r["biorep"])) == rep,
                    "Background or sample number",
                )
                key = (s + "-" + r["amplicon"]).encode()
                require(key not in records, "Repeated sample and reporter")
                records[key] = ((group, rep, n, bg, keys[s]), r)
        with member(arc, "Table 4.txt.gz") as raw, gzip.GzipFile(fileobj=raw) as stream:
            calls = reduce_calls(stream, records)
    out = []
    for key, ((group, rep, n, bg, run), r) in sorted(
        records.items(), key=lambda x: x[1][0]
    ):
        patterns = calls[key]
        size, active = reconcile(patterns, n, r)
        counts = [
            sum(k for j, k in enumerate(patterns) if j.bit_count() == i)
            for i in range(n + 1)
        ]
        out.append(
            dict(
                run=run,
                group=group,
                rep=rep,
                sites=n,
                background=bg,
                rows=size,
                active=active,
                binding="|".join(map(str, counts)),
            )
        )
    require(len(out) == 216, "Missing reference designs")
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = inputs(args.archive)
    table("anchors", rows, args.write, directory=ROOT)
    print(
        "Reconciled",
        sum(r["rows"] for r in rows),
        "molecular calls with all",
        len(rows),
        "sample-design summaries.",
    )


if __name__ == "__main__":
    main()
