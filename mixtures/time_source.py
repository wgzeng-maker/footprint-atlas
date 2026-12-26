"""Map the published intervention libraries to paired-read archives at ENA."""

import argparse
import csv
import io
from itertools import product
from pathlib import Path
from zipfile import ZipFile
from activation import extract
from activation.extract import require
from activation.tables import table
from exposure import source as public
from . import source
from .select import ROOT

LEVELS = {"main": (120, 480, 2880), "control": (120, 480, 1440)}


def verify(archive, runs):
    public.catalog(archive)
    with ZipFile(archive) as z:
        text = extract.member(z, "Table 3.txt").read().decode()
    extra = source.metadata(io.StringIO(text))
    main = extract.metadata(csv.DictReader(io.StringIO(text), delimiter="\t"))
    sample = {}
    for (s, bg, n, rep, t, *_), row in list(main.values()) + list(extra.values()):
        if s in LEVELS and t in LEVELS[s]:
            key = s, t, rep
            require(
                sample.setdefault(key, row["sample"]) == row["sample"],
                "Conflicting tag",
            )
    require(
        set(sample)
        == {
            (s, t, r) for s, times in LEVELS.items() for t, r in product(times, (1, 2))
        },
        "Time samples",
    )
    rows = []
    for (s, t, rep), name in sorted(sample.items()):
        data = public.make_inputs(
            {(s, rep): dict(sample=name)}, runs, calibration=False
        )
        (v,) = data
        rows.append(dict(series=s, minute=t, **v))
    require(
        len(rows) == len(set(x["run"] for x in rows)) == 12, "Distinct runs required"
    )
    prior = {r["sample"]: r for r in public.library_table()}
    hits = [r for r in rows if r["sample"] in prior]
    require(
        len(hits) == 2
        and all(
            r["series"] == "control"
            and r["minute"] == 1440
            and r["run"] == prior[r["sample"]]["run"]
            for r in hits
        ),
        "Reused libraries",
    )
    return rows


def libraries():
    with (ROOT / "time_libraries.csv").open(encoding="ascii", newline="") as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == len(set(x["run"] for x in rows)) == 12, "Invalid library list")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = verify(args.archive, public.ena(public.DATASETS[0]))
    table("time_libraries", data, args.write, ROOT)
    print(
        sum(r["pairs"] for r in data),
        "paired reads at 12 time points across the series",
    )


if __name__ == "__main__":
    main()
