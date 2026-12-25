"""Pinned external DNase files and a conservative reciprocal chain lift."""

import bisect
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "fiber"))
from sources import DATA, RANGE_INFO, require, sha  # noqa: E402
from extract import readback, digest  # noqa: E402

HG19 = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.2bit"
RANGE_INFO[HG19] = (816241703, "30a6dc27-464a30dfd6600")
LIBRARIES = json.loads((HERE / "libraries.json").read_text())
for item in LIBRARIES:
    url = item["url"]
    RANGE_INFO[url] = (item["total"], item["etag"])
    DATA[url.split("/")[-1] + ".bai"] = (
        url + ".bai",
        item["index_size"],
        item["index_sha"],
    )
CHAINS = {
    "hg38ToHg19": "14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1",
    "hg19ToHg38": "3830230bea2d5850e61b088edb25ec667eeb08df555a53ec3ac25c2a3542302d",
}


def chains(cache):
    for key, sig in CHAINS.items():
        path = cache / (key + ".gz")
        if not path.exists():
            import subprocess
            from sources import CURL, local_write

            url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{key[:4]}/liftOver/{key}.over.chain.gz"
            blob = subprocess.run(
                [*CURL, "--max-filesize", "3000000", url],
                check=True,
                capture_output=True,
            ).stdout
            require(hashlib.sha256(blob).hexdigest() == sig, "Changed liftOver chain")
            local_write(path, blob)
        require(sha(path) == sig, "Unexpected chain file")


def lift(path, centers):
    """Count distinct placements containing the complete [-35,35] block."""
    coords = {}
    hits = {key: set() for key in centers}
    for key, (chrom, x) in centers.items():
        coords.setdefault(chrom, []).append((x, key))
    for points in coords.values():
        points.sort()
    with gzip.open(path, "rt") as stream:
        for line in stream:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "chain":
                (
                    _,
                    _,
                    chrom,
                    _,
                    strand,
                    start,
                    _,
                    target,
                    length,
                    orientation,
                    other,
                    _,
                    _,
                ) = fields
                require(strand == "+", "Unexpected chain orientation")
                a, b = int(start), int(other)
                points = coords.get(chrom, [])
            else:
                width = int(fields[0])
                i = bisect.bisect_left(points, (a + 35,))
                while i < len(points) and points[i][0] + 35 < a + width:
                    x, key = points[i]
                    y = b + x - a
                    if orientation == "-":
                        y = int(length) - y - 1
                    hits[key].add((target, y, orientation))
                    i += 1
                if len(fields) > 1:
                    a += width + int(fields[1])
                    b += width + int(fields[2])
    return {key: next(iter(v)) for key, v in hits.items() if len(v) == 1}


def mapped(fibers, cache):
    chains(cache)
    with (ROOT / "field/results/regions.csv").open(newline="") as f:
        keep = {r["region"] for r in csv.DictReader(f) if r["status"] == "scored"}
    rows = {
        key: (c, x, a, b)
        for key, c, x, a, b in json.loads((fibers / "fresh.json").read_text())
        if key in keep
    }
    require(len(rows) == len(keep) == 236, "Incomplete panel")
    points = {k: r[:2] for k, r in rows.items()}
    forward = lift(cache / "hg38ToHg19.gz", points)
    back = lift(
        cache / "hg19ToHg38.gz",
        {k: (c, x) for k, (c, x, v) in forward.items() if v == "+"},
    )
    result = {}
    for key, (chrom, x, a, b) in rows.items():
        if (
            key not in forward
            or forward[key][0] != chrom
            or back.get(key) != (chrom, x, "+")
        ):
            result[key] = None
            continue
        data = readback(fibers, key)
        require(
            str(data["site_sha"]) == digest(f"{chrom}:{x}:{a}:{b}"),
            "Different Fiber-seq target",
        )
        local = str(data["sequence"])[1024 - 35 : 1024 + 36]
        require(
            len(local) == 71 and local[35] == a and b == str(data["alt"]),
            "Wrong bases in reference",
        )
        result[key] = (chrom, forward[key][1], local, local[:35] + b + local[36:])
    return result


def identity(sites):
    return hashlib.sha256(json.dumps(sites, sort_keys=True).encode()).hexdigest()
