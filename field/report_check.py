"""Cross-check the public three-site summary against a private measured report.

This creates an ephemeral v2-layout fixture from held reads only. All genomic
data and the report stay outside the checkout. No prediction model is run.
"""

import argparse
import csv
from contextlib import redirect_stdout
import gzip
import io
from pathlib import Path
import sys
import tempfile

import h5py
import numpy as np

from neighbors import examples
from signals import divide
from signals import check
from run import HERE, RESULTS, decode

ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from footprint_atlas.cli import main as cli  # noqa: E402
from footprint_atlas.store import verify, read_report  # noqa: E402


def fixture(cache, folder):
    sys.path.insert(0, str(ROOT / "fiber"))
    from extract import readback
    from panel import select

    source = folder / "local.h5"
    labels = folder / "labels.tsv"
    targets = folder / "targets.tsv"
    ids = []
    with (
        h5py.File(source, "x") as f,
        labels.open("x") as mapping,
        targets.open("x") as intervals,
    ):
        f.attrs.update(
            dict(schema="smfnet.samples", schema_version=2, assay_type="fiberseq_m6a")
        )
        mapping.write("window\tversion\tregion_id\n")
        intervals.write("window\tlabel\tstart\tstop\n")
        for r in examples():
            name = r["region"]
            raw = readback(cache, name)
            _, m = select(raw)
            index = {k: i for i, k in enumerate(raw["keys"])}
            original = np.array([index[k] for k in m["keys"]])
            split = divide(m["version"], m["rev"], m["keys"])
            x = 1024 + int(r["left"])
            intervals.write(f"{name}\tselected\t{x}\t{x + 1}\n")
            for j, tag in enumerate(("WT", "ALT")):
                rows = np.r_[split.forward[j], split.reverse[j]]
                dna = m["seqs"][j][512:1536]
                p = np.array([i for i, b in enumerate(dna) if b in "AT"], int)
                # Keep every decoded mark. The report applies the guard
                # to comparisons separately from the inventory of calls.
                v = raw["calls"][original[rows]][:, p]
                key = f"test{len(ids)}"
                g = f.create_group(f"regions/{len(ids):08d}")
                g.attrs.update(
                    dict(
                        region_id=key,
                        window_start=512,
                        model_input_length=2048,
                        model_output_offset=512,
                    )
                )
                g.create_dataset(
                    "dna", data=np.asarray(["ACGT".index(b) for b in dna], np.int8)
                )
                g.create_dataset("observed/positions", data=p)
                g.create_dataset("observed/smf", data=v)
                ids.append(key)
                mapping.write(f"{name}\t{tag}\t{key}\n")
        f.attrs["num_regions"] = len(ids)
        f.create_dataset(
            "region_ids", data=np.asarray(ids, dtype=h5py.string_dtype("utf8"))
        )
    return source, labels, targets


def audit(out):
    verify(out)
    report = read_report(out)
    lookup = {q["region"]: q for q in examples()}
    pair = {
        r["region"]: r
        for r in decode((RESULTS / "nominated.csv").read_bytes())
        if r["question"] == "agreement"
    }
    check(len(report["records"]) == len(lookup) == 3, "Incomplete example")
    for rec in report["records"]:
        name = rec["window"]
        check(name in lookup and rec["source"] == "measured", "Unrecognized sample")
        focus = lookup[name]
        x = 1024 + int(focus["left"])
        selected = next(s for s in rec["sites"] if s["position"] == x)
        check(
            selected["pair_grid"] and selected["group_grid"],
            "Excluded chosen coordinate",
        )
        nomination = pair[name]
        u, v = [1024 + int(nomination[k]) for k in ("left", "right")]
        with gzip.open(out / rec["counts"], "rt") as f:
            link = next(
                r
                for r in csv.DictReader(f)
                if (int(r["left"]), int(r["right"])) == (u, v)
            )
        for tag in ("wt", "alt"):

            def counts(what):
                a, b = [
                    tuple(map(int, what[k + "_" + tag].split("|")))
                    for k in ("forward", "reverse")
                ]
                return [i + j for i, j in zip(a, b, strict=True)]

            c = counts(focus)
            check(selected[tag][:2] == [c[1], sum(c)], "Incorrect pooled frequency")
            interval = next(t for t in rec["targets"] if t["version"] == tag)
            check(
                [interval["protected"], interval["readings"]] == [c[1], sum(c)],
                "Different target report",
            )
            check(
                counts(nomination)
                == [int(link[tag + k]) for k in ("00", "01", "10", "11")],
                "Incorrect pooled pair table",
            )
        print(
            name,
            "matched site, interval and held pair counts across",
            rec["pairs"]["pairs"],
            "measured pairs",
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument(
        "--out", type=Path, help="Optional new folder outside Git for a private report"
    )
    a = p.parse_args()
    check(
        a.cache.is_dir() and not a.cache.resolve().is_relative_to(ROOT),
        "Use the external field cache",
    )
    if a.out:
        check(
            not a.out.resolve().is_relative_to(ROOT), "Save private reports outside Git"
        )
    with tempfile.TemporaryDirectory(dir=a.cache) as name:
        folder = Path(name)
        source, labels, targets = fixture(a.cache, folder)
        out = a.out or folder / "report"
        with redirect_stdout(io.StringIO()):
            cli(
                [
                    "run",
                    "--source",
                    "measured",
                    "--input",
                    str(source),
                    "--map",
                    str(labels),
                    "--targets",
                    str(targets),
                    "--guard",
                    "32",
                    "--shared",
                    "--sensitivity",
                    "--out",
                    str(out),
                ]
            )
        audit(out)


if __name__ == "__main__":
    main()
