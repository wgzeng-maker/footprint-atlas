"""Identify the additional libraries from Table 3 and recover the nine local links."""

import argparse
import csv
import io
from itertools import product
from pathlib import Path
from zipfile import ZipFile

from activation.extract import member, require
from exposure import source as public, panel
from mixtures import time_source, source
from patches.tables import data, emit

from . import raw, pairs
from .source import project

TAGS = ("untreated", "pilot", *(f"dose{i}" for i in source.DOSES))


def metadata(rows):
    layout = panel.names()
    series = {}
    tags = {"doxtimecourse": "untreated", "opJS45_pilot": "pilot"}
    seen = set()
    for r in rows:
        if r["Include"] != "True" or r["amplicon"] not in layout:
            continue
        b, k = layout[r["amplicon"]]
        if not b:
            continue
        s = r["experiment_name"]
        if s in tags and r["dox"] == "False":
            name = tags[s]
            require(
                not r["dox_conc"] and not r["dox_time_min"],
                "Unexpected baseline exposure",
            )
        elif s == "doxdose1":
            require(
                r["dox"] == "True" and r["dox_time_min"] == "1440.0",
                "Unexpected dose time",
            )
            dose = float(r["dox_conc"])
            require(dose in source.DOSES, "Updated doses")
            name = f"dose{int(dose)}"
        else:
            continue
        rep = int(float(r["biorep"]))
        expect = "opJS5" if name == "pilot" else "opJS45"
        require(
            r["pool"] == expect
            and r["biorep"] == f"{rep}.0"
            and f"_b{rep}_" in r["sample"]
            and int(r["background"]) == b
            and int(r["n_tfbs"]) == k
            and not any(
                r[x]
                for x in (
                    "drug",
                    "drug_time_min",
                    "effector",
                    "ifn",
                    "dox_washout_time",
                    "drug_washout_time",
                )
            ),
            "Unexpected reporter exposure",
        )
        key = (name, rep)
        require(
            series.setdefault(key, r)["sample"] == r["sample"]
            and (*key, b, k) not in seen,
            "Inconsistent samples",
        )
        seen.add((*key, b, k))
    require(
        seen == set(product(TAGS, pairs.REPS, pairs.BACKGROUNDS, range(10))),
        "Missing design",
    )
    return series


def verify(archive, runs):
    public.catalog(archive)
    with ZipFile(archive) as z, io.TextIOWrapper(member(z, "Table 3.txt")) as f:
        samples = metadata(csv.DictReader(f, delimiter="\t"))
    records = public.make_inputs(samples, runs, calibration=False)
    claims = {r["run"] for r in records}
    require(
        len(claims) == 18
        and claims.isdisjoint(r["run"] for r in time_source.libraries()),
        "Run overlap",
    )
    return records


def libraries():
    block = data(pairs.ROOT / "libraries.csv")
    require(
        len(block) == len({r["run"] for r in block}) == 18
        and {(r["group"], int(r["rep"])) for r in block}
        == set(product(TAGS, pairs.REPS)),
        "Library identities",
    )
    return block


def local(row, hist):
    """All nine corresponding pairs in every version, including scrambled sites."""
    key = row["group"]
    if key.startswith("minute"):
        minute = int(key[6:])
    else:
        minute = 0 if key in ("untreated", "pilot") else 1440
    records = project(dict(row, series=key, minute=minute), hist)
    for record in records:
        d = pairs.Panel.unpack(record)
        for slot in pairs.STEPS:
            h = d.at(*pairs.edge(slot))
            yield dict(
                group=key,
                rep=int(row["rep"]),
                run=row["run"],
                view=record["view"],
                background=record["background"],
                sites=record["sites"],
                slot=slot,
                **{
                    "n" + a + b: int(h[i, j])
                    for i, a in enumerate("MUx")
                    for j, b in enumerate("MUx")
                },
            )


def ordered(records):
    fields = ("group", "rep", "view", "background", "sites", "slot")
    return sorted(records, key=lambda r: tuple(r[k] for k in fields))


def finish(records, write):
    require(len(records) == 18 * 80 * 9, "Incomplete contrasts")
    emit(
        "additional.csv.gz",
        ordered(records),
        write,
        pairs.OUT,
    )


def recount(description, manifest, counts, verify, libraries, finish):
    """Optionally verify a public manifest and replay one or all of its runs."""
    p = argparse.ArgumentParser(description=description)
    p.add_argument(
        "--archive",
        type=Path,
        help="Verify library identities with the public supplement and ENA",
    )
    p.add_argument("--reference", type=Path)
    p.add_argument("--run")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--directory", type=Path)
    mode.add_argument("--download", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if args.write and args.run:
        p.error("Write only a whole panel")
    if args.archive:
        block = verify(args.archive, public.ena(public.DATASETS[0]))
        emit(manifest, block, args.write, pairs.ROOT)
        if not args.directory and not args.download:
            return
    if not args.download and not (args.directory and args.reference):
        p.error("Supply --directory and --reference or use --download")
    ref = (
        args.reference.read_bytes()
        if args.reference
        else raw.recount.download(public.REFERENCE)
    )
    rows = libraries()
    if args.run:
        rows = [r for r in rows if r["run"] == args.run]
        require(len(rows) == 1, "Unknown library")
    result = []
    for row in rows:
        hist = raw.recount_library(row, ref, args.directory)
        result.extend(local(row, hist))
        print(row["run"], "projected", flush=True)
    if args.run:
        original = [r for r in data(pairs.OUT / counts) if r["run"] == args.run]
        new = [{k: str(v) for k, v in r.items()} for r in ordered(result)]
        require(new == original, "Single library mismatch")
    else:
        finish(result, args.write)


def main():
    recount(__doc__, "libraries.csv", "additional.csv.gz", verify, libraries, finish)


if __name__ == "__main__":
    main()
