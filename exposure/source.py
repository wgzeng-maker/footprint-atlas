"""Cross-check public run metadata against the two reporter layouts."""

import argparse
import csv
import hashlib
import io
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
from zipfile import ZipFile

from activation.extract import SHA, member, require
from activation.tables import table
from expression.source import REGIONS

ROOT = Path(__file__).resolve().parent
REFERENCE = "https://raw.githubusercontent.com/GreenleafLab/amplicon-smf/3f31d39bb1395fb7f9acf047680017836a005a2c/example_files/opJS45.amplicon.fa"
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS = "run_accession,experiment_title,sample_title,library_name,library_strategy,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5"
DATASETS = ("PRJNA1071686", "SRX35042302", "SRX35042303")
COSTA = {"GSM10015224": "off", "GSM10015225": "on"}
# Each tuple is the original experiment name, concentration, inhibitor,
# inhibitor time in minutes, and labeling time in minutes if varied.
SERIES = {
    ("doxdose1", 4, "", 0, 0): "dose4",
    ("doxdose1", 1000, "", 0, 0): "dose1000",
    ("opJS45_pilot", 1000, "", 0, 0): "alpha_control",
    ("opJS45_aamanitin", 1000, "a-Amanitin", 360, 0): "alpha6",
    ("opJS45_aamanitin", 1000, "a-Amanitin", 1500, 0): "alpha25",
    ("drug_timecourse", 1000, "", 0, 0): "flavo_control",
    ("drug_timecourse", 1000, "flavopiridol", 90, 0): "flavo90",
    ("drug_timecourse", 1000, "flavopiridol", 30, 0): "flavo30",
    ("rtetr_only_mtase_tc", 1000, "", 0, 3.25): "label3",
    ("rtetr_only_mtase_tc", 1000, "", 0, 15): "label15",
    ("rtetr_only_mtase_tc", 1000, "", 0, 30): "label30",
}


def catalog(archive):
    with archive.open("rb") as f:
        require(
            hashlib.file_digest(f, "sha256").hexdigest() == SHA, "Supplement version"
        )
    rows = {}
    with ZipFile(archive) as arc, io.TextIOWrapper(member(arc, "Table 3.txt")) as f:
        for x in csv.DictReader(f, delimiter="\t"):
            if (
                x["amplicon"] != REGIONS["reporter"]
                or x["Include"] != "True"
                or x["dox_time_min"] != "1440.0"
            ):
                continue
            k = (
                x["experiment_name"],
                float(x["dox_conc"] or 0),
                x["drug"],
                float(x["drug_time_min"] or 0),
                float(x["methylation_time_min"] or 0),
            )
            if k not in SERIES:
                continue
            require(
                x["dox"] == "True"
                and x["n_tfbs"] == "7"
                and x["background"] == "0"
                and x["biorep"] in ("1.0", "2.0"),
                "Unexpected treatment",
            )
            key = SERIES[k], int(float(x["biorep"]))
            require(key not in rows, "Ambiguous sample")
            rows[key] = x
    require(
        set(rows) == {(v, r) for v in SERIES.values() for r in (1, 2)}, "Missing design"
    )
    return rows


def ena(accession):
    query = urlencode(
        dict(
            accession=accession,
            result="read_run",
            fields=FIELDS,
            format="tsv",
            download="false",
        ),
        safe=",",
    )
    with urlopen(ENA + "?" + query, timeout=60) as res:
        return list(csv.DictReader(io.TextIOWrapper(res), delimiter="\t"))


def fastq_fields(x, study, group, rep, name):
    n = int(x["read_count"])
    require(int(x["base_count"]) == n * 609, "Different read coverage")
    key = x["run_accession"]
    record = dict(study=study, group=group, rep=rep, sample=name, run=key, pairs=n)
    for j, (where, size, md) in enumerate(
        zip(
            *(x[k].split(";") for k in ("fastq_ftp", "fastq_bytes", "fastq_md5")),
            strict=True,
        ),
        1,
    ):
        require(
            where.startswith("ftp.sra.ebi.ac.uk/vol1/fastq/")
            and where.endswith(f"/{key}_{j}.fastq.gz"),
            "Filename mismatch",
        )
        record[f"url{j}"] = "https://" + where
        record[f"bytes{j}"] = int(size)
        record[f"md5_{j}"] = md
    require(j == 2, "Paired reads required")
    return record


def make_inputs(metadata, runs, *, calibration=True):
    out = []
    pilot = [(v, 1, k) for k, v in COSTA.items()] if calibration else []
    for group, rep, name in pilot + [
        (g, r, v["sample"]) for (g, r), v in sorted(metadata.items())
    ]:
        hits = [x for x in runs if x["library_name"] == name]
        require(len(hits) == 1, "Expected a single library")
        x = hits[0]
        study = "costa" if name in COSTA else "doughty"
        if study == "costa":
            require(
                "(" + group.title() + ")" in x["sample_title"]
                and "2 ng/mL" in x["sample_title"]
                and "replicate 1" in x["sample_title"],
                "Costa sort",
            )
        else:
            require(x["library_strategy"] == "AMPLICON", "Wrong assay")
        record = fastq_fields(x, study, group, rep, name)
        out.append(record)
    require(len({r["run"] for r in out}) == len(out), "Duplicate public runs")
    if calibration:
        require(len(out) == 24, "Unexpected number of libraries")
    return out


def library_table():
    with (ROOT / "libraries.csv").open(encoding="ascii", newline="") as f:
        rows = list(csv.DictReader(f))
    require(len(rows) == len(set(r["run"] for r in rows)) == 24, "Library list")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    metadata = catalog(args.archive)
    rows = make_inputs(metadata, [x for accession in DATASETS for x in ena(accession)])
    table("libraries", rows, args.write, directory=ROOT)
    print("Verified 22 independent-study libraries and two calibration samples.")


if __name__ == "__main__":
    main()
