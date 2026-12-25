"""Replay the paired mouse simulations and the corresponding unedited measurements."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT / "variants"), str(ROOT / "reliability")]
from predictions import load, require  # noqa: E402
from records import read  # noqa: E402

EXTRA = HERE / "extra.csv.gz"
EXTRA_SHA = "8e7fac1cb890e44461365695537a91285b2f839597e99d70f7b4b9ab2c101c5f"
# These sequences used the native numerical path for the first three blocks.
# All subsequent draws and all other sequences used the accelerated FP32 path.
NATIVE = {("R00", t) for t in ("WT", "A725C")} | {
    ("R01", t) for t in ("WT", "C917G", "G922A", "A921G", "G922C")
}


def verify(path, digest):
    require(
        hashlib.sha256(path.read_bytes()).hexdigest() == digest, f"Changed {path.name}"
    )


def extract(source, out):
    """Optional re-extraction from historical, hash-locked simulation exports."""
    windows = load()
    hashes = {
        name: sha
        for sha, name in (
            s.split() for s in (ROOT / "support/inputs.sha256").read_text().splitlines()
        )
    }
    records, seen, native = [], set(), set()
    for name in ("atlas/example/reads.json", "atlas/pairings/example/long/reads.json"):
        verify(source / name, hashes[name])
        for w, data in json.loads((source / name).read_bytes()).items():
            require(w not in seen, "Repeated window")
            seen.add(w)
            expected = 2099 if w.startswith("R") else 310000 + 1000 * int(w[1:])
            require(data.get("seed_base", 2099) == expected, "Seed mismatch")
            p, archive = windows[w]
            require(list(p) == data["positions"], "Wrong positions")
            versions = data["variants"]
            require(versions.keys() == archive.keys(), "Missing version")
            cap = min(
                len(versions["WT"]),
                max(len(z) for t, z in versions.items() if t != "WT"),
            )
            for t, draws in sorted(versions.items()):
                n = min(len(draws), cap)
                require(n >= 192 and len(draws) % 16 == 0, "Truncated draws")
                slow = set(range(len(draws) // 16)) - set(
                    data["fast_blocks"].get(t, [])
                )
                if slow:
                    require(slow == {0, 1, 2}, "Changed sampler history")
                    native.add((w, t))
                require(all(len(r) == len(p) for r in draws[:n]), "Row width")
                z = (
                    np.frombuffer(
                        "".join(draws[:n]).encode("ascii"), dtype=np.uint8
                    ).reshape(n, len(p))
                    - 48
                )
                require(
                    z.max() <= 1 and np.array_equal(z[:192], archive[t]), "Wrong prefix"
                )
                if n > 192:
                    records.append(
                        (
                            w,
                            t,
                            n - 192,
                            np.packbits(z[192:], bitorder="little").tobytes().hex(),
                        )
                    )
    require(native == NATIVE and seen == set(windows), "Wrong panels")
    with (
        out.open("xb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed,
        io.TextIOWrapper(compressed, encoding="ascii", newline="") as f,
    ):
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("window", "version", "n", "calls"))
        writer.writerows(sorted(records))


def tails(windows):
    verify(EXTRA, EXTRA_SHA)
    lookup = {}
    with gzip.open(EXTRA, "rt") as f:
        for row in csv.DictReader(f):
            w, t, n = row["window"], row["version"], int(row["n"])
            p, z = windows[w]
            require(
                t in z and (w, t) not in lookup and n > 0 and n % 16 == 0,
                "Bad additional entry",
            )
            lookup[w, t] = np.unpackbits(
                np.frombuffer(bytes.fromhex(row["calls"]), dtype=np.uint8),
                bitorder="little",
            ).reshape(n, len(p))
    pairs = {}
    for (w, t), alt in lookup.items():
        if t != "WT":
            wt = lookup[w, "WT"][: len(alt)]
            require(wt.shape == alt.shape, "Unpaired extra draws")
            pairs[w, t] = wt, alt
    require(len(pairs) == 102, "Extra set changed")
    with gzip.open(ROOT / "reliability/inputs/additional.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            wt, alt = pairs[r["window"], r["version"]]
            for key, calls in (("original", wt), ("edited", alt)):
                require(
                    np.packbits(calls, bitorder="little").tobytes().hex() == r[key],
                    "Earlier tail mismatch",
                )
    return pairs


def measured(windows):
    ledger = ROOT / "support/provenance/recount.csv"
    data = ROOT / "reliability/inputs/active.bin.gz"
    context = ROOT / "visibility/inputs/contexts.csv.gz"
    verify(ledger, "aac43e856dcde48ba5bdb21de8454ee30bf9e7166e1a6360e0c4ce718d65e7cf")
    verify(data, "e23c3bcddf027bbef47e64ccb340aa8a78da37477d9b733a9d0fb96f0a392846")
    verify(context, "270f34036e943e06deec84f4aba328e83f634e320772b68b0f2b35649700574d")
    with ledger.open() as f:
        mapping = {r["region"]: r["window"] for r in csv.DictReader(f)}
    with gzip.open(context, "rt") as f:
        dna = {
            r["region"]: r["context"]
            for r in csv.DictReader(f)
            if r["group"] == "active" and r["region"] in mapping
        }
    observed = {}
    for record in read(data):
        if record.key in mapping:
            w = mapping[record.key]
            require(
                w not in observed and np.array_equal(record.p, windows[w][0]),
                "Unaligned measurements",
            )
            observed[w] = record.x, dna[record.key]
    require(observed.keys() == windows.keys(), "Missing measured region")
    return observed


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=extract.__doc__)
    parser.add_argument("historical_root", type=Path)
    parser.add_argument("new_file", type=Path)
    args = parser.parse_args()
    extract(args.historical_root, args.new_file)
