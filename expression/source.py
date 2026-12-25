"""Rebuild only aggregate counts from public processed GEO matrices."""

import argparse
import csv
import gzip
import hashlib
import io
import re
from pathlib import Path
from itertools import product
from urllib.request import urlopen

import numpy as np

ROOT = Path(__file__).resolve().parent
REF = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE345nnn/GSE345733/suppl/GSE345733_pJS082.amplicon.fa.gz"
REF_SHA = "b866d92e72b1d15f76ab51a002572a58358469efa906dd23749e3263430156d3"
SOURCE = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10015nnn"
REGIONS = {"reporter": "opJS4_7x_TetO_21bp_no_CG", "spike": "CTCF"}
MODES = ("dedup", "full")
DOSES = (2, 3, 4, 5)
REPS = (1, 2)
LABELS = ("OFF", "ON")
NAMES = ("motif", "promoter", "spike")
COUNTS = ROOT / "counts.csv.gz"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_id(dose, rep, label, assay, mode):
    j = 4 * (dose - 2) + 2 * (rep - 1) + int(label == "ON")
    gsm = f"GSM{10015224 + j}"
    tag = f"{gsm}_L{11 + j:03d}_gSMF{9 + j}_NVD060_JS082_{dose}ng_Dox_Sorted_{label}_BR{rep}"
    suffix = ".dedup" if mode == "dedup" else ""
    return gsm, f"{tag}.{REGIONS[assay]}{suffix}.full_unclustered.matrix.gz"


def get_bytes(path, url):
    if path is None:
        with urlopen(url, timeout=90) as stream:
            return stream.read()
    return path.read_bytes()


def layout(data):
    require(hashlib.sha256(data).hexdigest() == REF_SHA, "Reference version")
    seq = {}
    for block in gzip.decompress(data).decode("ascii").split(">")[1:]:
        name, *lines = block.splitlines()
        seq[name.split()[0]] = "".join(lines).upper()
    result = {}
    for region, name in REGIONS.items():
        s = seq[name]
        valid = [m.start() + 1 for m in re.finditer("GC(?!G)", s)]
        if region == "reporter":
            # A 23-base block repeated at 40-base intervals. First and last
            # dinucleotides supply the two GpC positions per motif.
            starts = range(273, 514, 40)
            blocks = {s[k : k + 23] for k in starts}
            require(
                len(blocks) == 1 and s[273:275] == s[294:296] == "GC",
                "Reporter context",
            )
            columns = [k + i for k in starts for i in (1, 22)]
            selected = {"motif": columns, "promoter": [k for k in valid if k <= 195]}
            require(
                len(selected["promoter"]) == 11 and len(valid) == 53, "Reporter grid"
            )
        else:
            pool = [k for k in valid if k > 195]
            selected = {
                "spike": [
                    pool[i]
                    for i in np.rint(np.linspace(0, len(pool) - 1, 14)).astype(int)
                ]
            }
            require(len(valid) == 46, "Control grid")
        for cols in selected.values():
            require(
                set(cols) <= set(valid) and len(set(cols)) == len(cols), "Missing site"
            )
        result[region] = (len(s), valid, selected)
    return result


def chunks(stream, width, tag):
    header = stream.readline().decode("ascii").strip().split("\t")
    require(
        header == ["#" + tag] + list(map(str, range(width))), "Unexpected coordinates"
    )
    while lines := stream.readlines(12 << 20):
        # Discard every row identifier. Convert the missing token to a distinct
        # value before unpacking the three-state alphabet into a byte array.
        raw = b"".join(row.partition(b"\t")[2] for row in lines)
        require(b"2" not in raw, "Unexpected raw call")
        raw = raw.replace(b"-1", b"2").translate(None, b"\t\r")
        matrix = np.frombuffer(raw, dtype=np.uint8).reshape(len(lines), width + 1)
        require(np.all(matrix[:, -1] == 10), "Matrix width")
        values = matrix[:, :-1] - ord("0")
        require(values.max() <= 2, "Unexpected call")
        yield values


def encode_rows(matrix, cols):
    """1 in the bit string means protected. Do not fill missing positions."""
    a = matrix[:, cols]
    ok = (a != 2).all(axis=1)
    powers = 1 << np.arange(len(cols) - 1, -1, -1)
    # The paired methylation counts and the upstream conversion code both
    # map a matrix 1 to an unmethylated cytosine. See polarity.py.
    codes = a[ok] @ powers
    return np.bincount(codes, minlength=1 << len(cols))


def pack_matrix(stream, assay, grid):
    width, valid, selected = grid
    counts = {k: np.zeros(1 << len(cols), np.int64) for k, cols in selected.items()}
    support = np.zeros(width, np.int64)
    protected = np.zeros(width, np.int64)
    rows = 0
    for block in chunks(stream, width, REGIONS[assay]):
        rows += len(block)
        support += (block != 2).sum(axis=0)
        protected += (block == 1).sum(axis=0)
        for k, cols in selected.items():
            counts[k] += encode_rows(block, cols)
    require(rows > 0 and all(v.sum() > 0 for v in counts.values()), "Empty matrix")
    require(set(np.flatnonzero(support)) <= set(valid), "Unexpected measured context")
    return rows, support, protected, counts


def collect(directory=None):
    ref = get_bytes(directory / REF.split("/")[-1] if directory else None, REF)
    grids = layout(ref)
    info = []
    groups = []
    positions = []
    for mode, dose, rep, label, assay in product(MODES, DOSES, REPS, LABELS, REGIONS):
        gsm, name = file_id(dose, rep, label, assay, mode)
        url = f"{SOURCE}/{gsm}/suppl/{name}"
        data = get_bytes(directory / name if directory else None, url)
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as stream:
            rows, support, protected, counts = pack_matrix(stream, assay, grids[assay])
        base = dict(gsm=gsm, mode=mode, dose=dose, rep=rep, sort=label, assay=assay)
        info.append(
            base
            | dict(
                rows=rows,
                bytes=len(data),
                sha256=hashlib.sha256(data).hexdigest(),
                url=url,
            )
        )
        _, valid, selected = grids[assay]
        for pos in valid:
            name = next((k for k, cols in selected.items() if pos in cols), "outside")
            positions.append(
                base
                | dict(
                    position=pos,
                    region=name,
                    rows=rows,
                    called=int(support[pos]),
                    protected=int(protected[pos]),
                )
            )
        for region, hist in counts.items():
            groups.append(
                base
                | dict(
                    region=region,
                    rows=rows,
                    complete=int(hist.sum()),
                    counts="|".join(map(str, hist)),
                )
            )
        print(gsm, mode, assay, rows, flush=True)
    return {
        "manifest.csv": info,
        "positions.csv.gz": positions,
        "counts.csv.gz": groups,
    }


def content(rows):
    buf = io.StringIO(newline="")
    w = csv.DictWriter(buf, fieldnames=rows[0].keys(), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue().encode("ascii")


def counts():
    data = {}
    with gzip.open(COUNTS, "rt", encoding="ascii", newline="") as f:
        for r in csv.DictReader(f):
            k = (r["mode"], r["region"], int(r["dose"]), int(r["rep"]), r["sort"])
            x = np.array(r["counts"].split("|"), dtype=np.int64)
            dim = 11 if r["region"] == "promoter" else 14
            require(
                len(x) == 1 << dim
                and x.min() >= 0
                and 0 < x.sum() == int(r["complete"]) <= int(r["rows"]),
                "Bad counts",
            )
            require(k not in data, "Repeated cell")
            data[k] = (int(r["rows"]), x)
    require(
        set(data) == set(product(MODES, NAMES, DOSES, REPS, LABELS)),
        "Expected 96 groups",
    )
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--directory",
        type=Path,
        help="Directory of GEO files. Otherwise stream downloads.",
    )
    p.add_argument("--write", action="store_true", help="Replace released summaries.")
    args = p.parse_args()
    for file, rows in collect(args.directory).items():
        path = ROOT / file
        packed = file.endswith(".gz")
        output = content(rows)
        if args.write:
            path.write_bytes(gzip.compress(output, mtime=0) if packed else output)
        saved = path.read_bytes()
        require(
            (gzip.decompress(saved) if packed else saved) == output, file + " differs"
        )
    print("All 64 public files and all 96 histograms verified.")


if __name__ == "__main__":
    main()
