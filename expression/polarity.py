"""Check binary meaning against paired MethylDackel counts at the same GpCs."""

import argparse
import csv
import gzip
import hashlib
from itertools import product
from pathlib import Path
from statistics import mean

from .source import (
    ROOT,
    REGIONS,
    DOSES,
    REPS,
    LABELS,
    SOURCE,
    require,
    file_id,
    get_bytes,
    content,
)
from activation.tables import table

BED = ROOT / "methylation.csv.gz"
RESULTS = ROOT / "results"


def extract(directory):
    inputs = []
    output = []
    for d, r, label in product(DOSES, REPS, LABELS):
        gsm, name = file_id(d, r, label, "reporter", "full")
        prefix = name.split(".")[0]
        for ctx in ("CHG", "CHH"):
            file = f"{prefix}.bwameth.filtered.sorted_{ctx}.bedGraph.gz"
            url = f"{SOURCE}/{gsm}/suppl/{file}"
            raw = get_bytes(directory / file if directory else None, url)
            inputs.append(
                dict(
                    gsm=gsm,
                    context=ctx,
                    url=url,
                    sha256=hashlib.sha256(raw).hexdigest(),
                )
            )
            names = {name: k for k, name in REGIONS.items()}
            for line in gzip.decompress(raw).decode("ascii").splitlines():
                if line.startswith("track"):
                    continue
                name, pos, end, _, meth, unmeth = line.split()
                require(int(end) == int(pos) + 1, "Expected single positions")
                output.append(
                    dict(
                        gsm=gsm,
                        assay=names[name],
                        position=pos,
                        methylated=meth,
                        unmethylated=unmeth,
                    )
                )
    return inputs, content(output)


def verify():
    with gzip.open(BED, "rt", encoding="ascii") as f:
        bed = {}
        for r in csv.DictReader(f):
            key = r["gsm"], r["assay"], r["position"]
            require(key not in bed, "Duplicate bedGraph position")
            bed[key] = int(r["methylated"]), int(r["unmethylated"])
    out = []
    with gzip.open(ROOT / "positions.csv.gz", "rt", encoding="ascii") as f:
        positions = [r for r in csv.DictReader(f) if r["mode"] == "full"]
    for assay in REGIONS:
        tally = []
        for row in positions:
            if row["assay"] != assay:
                continue
            m, u = bed[row["gsm"], assay, row["position"]]
            ones = int(row["protected"])
            called = int(row["called"])
            zeros = called - ones
            tally.append(
                (
                    int(m == zeros),
                    int(m == ones),
                    abs(m / (m + u) - zeros / called),
                    abs(m / (m + u) - ones / called),
                )
            )
        z, o, err0, err1 = zip(*tally, strict=True)
        require(
            sum(z) > sum(o) and mean(err0) < mean(err1),
            "Verify polarity before interpretation",
        )
        out.append(
            dict(
                assay=assay,
                comparisons=len(tally),
                zeros_exact=sum(z),
                ones_exact=sum(o),
                zeros_mae_pp=100 * mean(err0),
                ones_mae_pp=100 * mean(err1),
            )
        )
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path, help="Use downloaded GEO files")
    p.add_argument(
        "--raw", action="store_true", help="Recheck all 32 original count files"
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if args.raw or args.directory:
        sources, packed = extract(args.directory)
        if args.write:
            BED.write_bytes(gzip.compress(packed, mtime=0))
        require(gzip.decompress(BED.read_bytes()) == packed, "Count files changed")
        table("methylation_files", sources, args.write, directory=ROOT)
    rows = verify()
    table("polarity", rows, args.write, directory=RESULTS)
    for r in rows:
        print(
            f"{r['assay']}   exact matches to methylated counts   "
            f"zeros {r['zeros_exact']}   ones {r['ones_exact']}   of {r['comparisons']}"
        )


if __name__ == "__main__":
    main()
