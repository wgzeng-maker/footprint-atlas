"""Reader shared by analyses of the 192-draw sequence panel."""

import csv
import gzip
import hashlib
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if __package__ and __package__.startswith("footprint_atlas."):
    from ..whole.panel import check as require
else:
    if not __package__:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from whole.panel import check as require

SHA = "be7d24753045418d5dfa927ea7f02f3e392e819e962e2ae50f042e06d95126fe"


def load():
    archive = HERE / "draws.csv.gz"
    require(
        hashlib.sha256(archive.read_bytes()).hexdigest() == SHA, "Unexpected archive"
    )
    windows = {}
    with gzip.open(archive, "rt") as f:
        for r in csv.DictReader(f):
            key, t = r["window"], r["version"]
            p = np.array(list(map(int, r["positions"].split("|"))))
            require(
                np.all(np.diff(p) > 0) and p[0] >= 512 and p[-1] < 1536,
                "Bad position grid",
            )
            sites, records = windows.setdefault(key, (p, {}))
            require(t not in records and np.array_equal(p, sites), "Changed grid")
            records[t] = np.unpackbits(
                np.frombuffer(bytes.fromhex(r["calls"]), dtype=np.uint8),
                bitorder="little",
            ).reshape((192, len(p)))
    with gzip.open(ROOT / "visibility/results/screen.csv.gz", "rt") as f:
        expected = {
            (r["window"], r["version"]): int(r["sites"]) for r in csv.DictReader(f)
        }
    require(
        expected
        == {(k, t): len(p) for k, (p, z) in windows.items() for t in z if t != "WT"},
        "Missing or added edit",
    )
    with gzip.open(ROOT / "reliability/inputs/candidates.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            p, z = windows[r["window"]]
            require(r["positions"] == "|".join(map(str, p)), "Historical mask")
            for sample, label in (("WT", "original"), (r["version"], "edited")):
                got = np.packbits(z[sample][64:], bitorder="little").tobytes().hex()
                require(got == r[label], "Different historical predictions")
    return windows
