"""Verify Tables 3 and 4 and make a compact reporter-by-sample ledger."""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile

SOURCE = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08219-w/MediaObjects/41586_2024_8219_MOESM4_ESM.zip"
SHA = "f91885f9ffd37c9e95182094f39d86de59ad97b3bc427122b0efc8ac815edc78"
OUT = Path(__file__).resolve().with_name("panel.csv")
SCHEDULE = (1, 10, 30, 120, 480, 1440, 2880)
PANELS = {"doxtimecourse": "main", "drug_timecourse": "control"}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def member(arc, suffix):
    (path,) = [f for f in arc.namelist() if f.endswith(suffix)]
    return arc.open(path)


def metadata(table):
    records = {}
    samples = {}
    for r in table:
        name = r["experiment_name"]
        if (
            name not in PANELS
            or r["drug"]
            or not r["dox_time_min"]
            or r["Include"] != "True"
        ):
            continue
        panel = PANELS[name]
        time = int(float(r["dox_time_min"]))
        if panel == "control" and time not in (120, 480):
            continue
        rep = int(float(r["biorep"]))
        n = int(r["n_tfbs"])
        bg = int(r["background"])
        require(
            time in SCHEDULE and rep in (1, 2) and bg in (0, 1, 2), "Outside design"
        )
        require(
            r["pool"] == "opJS45"
            and r["dox"] == "True"
            and float(r["dox_conc"]) == 1000
            and not any(
                r[s] for s in ("effector", "dox_washout_time", "ifn", "drug_time_min")
            ),
            "Treatment mismatch",
        )
        s = r["sample"]
        require(f"_b{rep}_" in s, "Ambiguous replicate")
        amp = f"opJS5_{n}xTetO_18bp_b{bg}" if bg else f"opJS4_{n}x_TetO_21bp_no_CG"
        require(amp == r["amplicon"], "Unexpected reporter")
        key = (s + "-" + amp).encode()
        require(key not in records, "Duplicate target")
        identity = (panel, rep, time)
        require(samples.setdefault(s, identity) == identity, "Reused sample")
        records[key] = ((panel, bg, n, rep, time), r)
    require(
        len(records) == 522 and len(set(k[0] for k in records.values())) == 522,
        "Incomplete design",
    )
    require(len(set(samples.values())) == len(samples) == 18, "Sample reuse")
    return records


def reduce_calls(stream, records, *, observe=None):
    """The optional callback receives aggregate keys, the TF mask and nucleosome cells."""
    head = stream.readline().rstrip(b"\r\n").split(b"\t")
    if observe is not None:
        require(
            head[1:19]
            == [
                f"nuc{i}_{tag}".encode()
                for i in range(1, 7)
                for tag in ("present", "start", "end")
            ],
            "Nucleosome order changed",
        )
    cols = [head.index(f"tfbs_{i}".encode()) for i in range(1, 10)]
    require(cols == list(range(19, 28)), "Site order changed")
    counts = {k: [0] * (1 << info[2]) for k, (info, _) in records.items()}
    codes = {b"True": 1, b"False": 0}
    # Both sample names and read identifiers can contain hyphens. Match the
    # complete sample and construct followed by their delimiter. No parsing of
    # the read identifier is needed. The first five bytes only speed up lookup.
    lengths = {}
    for key in records:
        require(
            len(key) >= 5
            and not any(key[:i] in records for i, c in enumerate(key) if c == 45),
            "Ambiguous sample prefix",
        )
        lengths.setdefault(key[:5], set()).add(len(key))
    seen = 0
    for line in stream:
        candidates = lengths.get(line[:5])
        if candidates is None:
            continue
        for width in candidates:
            if line[width : width + 1] == b"-" and line[:width] in counts:
                key = line[:width]
                break
        else:
            continue
        ident, tail = line.split(b"\t", 1)
        require(len(ident) > width + 1, "Missing read identifier")
        n = records[key][0][2]
        cells = tail.split(b"\t", 27)
        require(len(cells) == 28, "Truncated table")
        val = 0
        for label in cells[18 : 18 + n]:
            if label not in codes:
                raise ValueError("Missing TF status inside a selected construct")
            val = (val << 1) | codes[label]
        counts[key][val] += 1
        if observe is not None:
            observe(key, val, tuple(cells[:18]))
        seen += 1
        if seen % 500000 == 0:
            print(f"{seen:,} eligible calls processed", flush=True)
    return counts


def reconcile(patterns, n, r):
    """Use exact integer counts and compare independently with each summary."""
    total = int(r["molecules"])
    require(
        len(patterns) == 1 << n and sum(patterns) == total and min(patterns) >= 0,
        "Molecule count mismatch",
    )
    active = float(r["fraction_promoters_active"]) * total
    require(
        0 <= active <= total and abs(active - round(active)) < 1e-7,
        "Nonintegral active total",
    )
    counts = Counter()
    for code, k in enumerate(patterns):
        counts[code.bit_count()] += k
    require(
        abs(sum(a * b for a, b in counts.items()) / total - float(r["avg_tf_bound"]))
        < 1e-9,
        "Mean mismatch",
    )
    require(
        abs(1 - patterns[0] / total - float(r["fraction_enhancers_tf_bound"])) < 1e-9,
        "Bound fraction mismatch",
    )
    freq = {
        int(a): float(b)
        for a, b in (s.split(":") for s in r["binding_histogram"].split(","))
    }
    require(
        max(
            abs(counts[k] / total - freq.get(k, 0)) for k in counts.keys() | freq.keys()
        )
        <= 0.0000500001,
        "Histogram mismatch",
    )
    return total, round(active)


def extract(path):
    with path.open("rb") as f:
        require(
            hashlib.file_digest(f, "sha256").hexdigest() == SHA,
            "Unexpected supplement version",
        )
    with ZipFile(path) as arc:
        with io.TextIOWrapper(member(arc, "Table 3.txt"), encoding="utf-8") as f:
            records = metadata(csv.DictReader(f, delimiter="\t"))
        with member(arc, "Table 4.txt.gz") as raw, gzip.GzipFile(fileobj=raw) as stream:
            counts = reduce_calls(stream, records)
    dst = io.StringIO(newline="")
    w = csv.writer(dst, lineterminator="\n")
    w.writerow(
        (
            "series",
            "background",
            "sites",
            "rep",
            "minute",
            "molecules",
            "active",
            "patterns",
        )
    )
    totals = Counter()
    for key, (data, summary) in sorted(records.items(), key=lambda v: v[1][0]):
        p = counts[key]
        total, active = reconcile(p, data[2], summary)
        w.writerow((*data, total, active, "|".join(map(str, p))))
        totals[data[0]] += total
    print(
        "Verified molecule counts, inferred mean occupancy, bound fraction and count histograms in",
        len(records),
        "strata.",
    )
    print(
        "Original series",
        totals["main"],
        "separate control",
        totals["control"],
        "molecules.",
    )
    return dst.getvalue().encode("ascii")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("zip", type=Path)
    p.add_argument(
        "--write",
        action="store_true",
        help="Write the ledger instead of only checking it",
    )
    args = p.parse_args()
    result = extract(args.zip)
    if args.write:
        OUT.write_bytes(result)
    require(OUT.read_bytes() == result, "Released counts differ from the archive")
    print("Ledger SHA-256", hashlib.sha256(result).hexdigest())


if __name__ == "__main__":
    main()
