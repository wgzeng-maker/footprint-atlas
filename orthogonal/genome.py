"""Check strict mappability for both DNA versions without retaining a genome copy."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import tempfile

import numpy as np

from source import HG19, HERE, RANGE_INFO, identity, mapped, require
from sources import cache_root, local_write, part, sha

GENOME_SHA = "797bdb4391cbe23bd30268d41d0d86676fd7b36b7f8e76797b1882d585766fa3"
PRIMARY = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def genome():
    total = RANGE_INFO[HG19][0]
    result = bytearray(total)
    chunk = 4 * 1024 * 1024

    def request(start):
        return start, part(HG19, start, min(chunk, total - start))

    with ThreadPoolExecutor(max_workers=2) as workers:
        for index, (start, data) in enumerate(
            workers.map(request, range(0, total, chunk))
        ):
            result[start : start + len(data)] = data
            if index % 25 == 0:
                print(start // 2**20, "MiB checked", flush=True)
    return result


def offsets(blob):
    magic, version, count, reserved = struct.unpack_from("<4I", blob)
    require(magic == 0x1A412743 and version == reserved == 0, "Unexpected twoBit")
    out = {}
    i = 16
    for _ in range(count):
        n = blob[i]
        name = blob[i + 1 : i + 1 + n].decode()
        i += 1 + n
        out[name] = struct.unpack_from("<I", blob, i)[0]
        i += 4
    require(set(PRIMARY) <= set(out), "Missing primary chromosome")
    return out


def decode(blob, index):
    n, ngap = struct.unpack_from("<II", blob, index)
    gap = np.frombuffer(blob, "<u4", count=2 * ngap, offset=index + 8).reshape(2, ngap)
    mask_count = struct.unpack_from("<I", blob, index + 8 + ngap * 8)[0]
    start = index + 16 + ngap * 8 + mask_count * 8
    require(
        struct.unpack_from("<I", blob, start - 4)[0] == 0, "Unexpected twoBit metadata"
    )
    bits = np.frombuffer(blob, dtype="u1", count=(n + 3) // 4, offset=start)
    letters = np.frombuffer(b"TCAG", dtype="u1")
    lut = letters[(np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3]
    dna = lut[bits].ravel()[:n]
    for a, size in gap.T:
        dna[a : a + size] = ord("N")
    return dna


def strings(sites):
    probes = {}
    for key, v in sites.items():
        if not v:
            continue
        for width in (20, 36):
            for j in range(width):
                for version, seq in enumerate(v[2:]):
                    probes[key, width, j, version] = seq[35 - j : 35 - j + width]
    return probes


def feed(executable, probes, references):
    """Read the counts only after stdin closes. Output has one digit per query."""
    with subprocess.Popen(
        [str(executable)], stdin=subprocess.PIPE, stdout=subprocess.PIPE
    ) as p:
        try:
            p.stdin.write(
                (str(len(probes)) + "\n" + "\n".join(probes.values()) + "\n").encode()
            )
            for dna in references:
                p.stdin.write(dna)
                p.stdin.write(b"\n")
        finally:
            p.stdin.close()
        values = list(map(int, p.stdout.read().split()))
        require(
            p.wait() == 0 and len(values) == len(probes),
            "Incomplete mappability output",
        )
    return dict(zip(probes, values, strict=True))


def verify(cache, sites):
    stamp = identity([sites, sha(HERE / "unique.cpp"), RANGE_INFO[HG19]])
    dest = cache / "geometry.json"
    if dest.is_file():
        old = json.loads(dest.read_text())
        require(stamp == old["identity"], "Different mapping inputs")
        require(old["whole_sha"] == GENOME_SHA, "Different genome digest")
        return old
    with tempfile.TemporaryDirectory(dir=cache) as work:
        exe = Path(work) / "counter"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", str(HERE / "unique.cpp"), "-o", str(exe)],
            check=True,
        )
        dna = genome()
        require(hashlib.sha256(dna).hexdigest() == GENOME_SHA, "Genome digest changed")
        lookup = offsets(dna)
        same = {}

        def stream():
            for name in PRIMARY:
                ref = decode(dna, lookup[name])
                print("Scanning", name, len(ref), flush=True)
                for key, item in sites.items():
                    if item and item[0] == name:
                        x = item[1]
                        same[key] = ref[x - 35 : x + 36].tobytes().decode() == item[2]
                yield ref

        probes = strings(sites)
        hits = feed(exe, probes, stream())
        masks = {}
        for key, item in sites.items():
            if not item or not same[key]:
                continue
            masks[key] = {}
            for length in (20, 36):
                counts = [
                    (hits[key, length, i, 0], hits[key, length, i, 1])
                    for i in range(length)
                ]
                require(all(a and b for a, b in counts), "Missing expected placement")
                masks[key][str(length)] = [
                    i for i, x in enumerate(counts) if x == (1, 1)
                ]
        out = dict(identity=stamp, whole_sha=GENOME_SHA, masks=masks)
        local_write(dest, json.dumps(out, sort_keys=True).encode())
        return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fibers", required=True, type=Path)
    ap.add_argument("--cache", required=True, type=Path)
    a = ap.parse_args()
    cache = cache_root(a.cache)
    sites = mapped(a.fibers, cache)
    out = verify(cache, sites)
    print(
        len(out["masks"]), "of", len(sites), "regions with the same 71 reference bases"
    )
    print("hg19 twoBit", out["whole_sha"])


if __name__ == "__main__":
    main()
