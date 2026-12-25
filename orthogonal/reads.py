"""Retrieve only small indexed blocks. No sequences or read IDs in the resulting tables."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import io
import json
from pathlib import Path
import struct
import tempfile

from source import LIBRARIES, identity, mapped
from ranges import i4, inflate
from sources import cache_root, local_write, part, fetch, require


def index(cache, lib):
    url = lib["url"]
    file = url.split("/")[-1] + ".bai"
    fetch(cache, [file])
    header = part(url, 0, 131072)
    with gzip.GzipFile(fileobj=io.BytesIO(header)) as reader:
        require(reader.read(4) == b"BAM\1", "Wrong alignment file version")
        reader.read(i4(reader))
        names = []
        for _ in range(i4(reader)):
            names.append((reader.read(i4(reader))[:-1].decode(), i4(reader)))
        size = reader.tell()
        reader.seek(0)
        raw_header = reader.read(size)
    require(dict(names).get("chr1") == 249250621, "Not hg19")
    offsets = {}
    with (cache / file).open("rb") as reader:
        require(
            reader.read(4) == b"BAI\1" and i4(reader) == len(names),
            "Bad alignment index",
        )
        for ref, (name, _) in enumerate(names):
            for _ in range(i4(reader)):
                i4(reader)
                reader.seek(16 * i4(reader), 1)
            n = i4(reader)
            offsets[name] = ref, struct.unpack(f"<{n}Q", reader.read(n * 8))
    return raw_header, offsets


def overlaps(cache, lib, source, chrom, x, earlier=0):
    """Start at a 16 kb tile's lower bound and stop after the last possible start."""
    import pysam

    header, idx = source
    ci, linear = idx[chrom]
    # Sparse archives may omit terminal empty tiles. Start at the last earlier tile.
    tile = min(x >> 14, len(linear) - 1) - earlier
    require(0 <= tile < len(linear), "No index tile")
    while tile >= 0 and not linear[tile]:
        tile -= 1
    require(tile >= 0, "No nonempty lower bound")
    offset, skip = divmod(linear[tile], 65536)
    consumed = 0
    raw = b""
    buf = bytearray()
    previous = -1
    done = False
    with tempfile.TemporaryDirectory(dir=cache) as td:
        path = Path(td) / "local.bam"
        with pysam.BGZFile(str(path), "wb") as stream:
            stream.write(header)
            while not done:
                size = min(131072, lib["total"] - offset - consumed)
                require(
                    size > 0 and consumed < 8 * 2**20,
                    "Missing final base in alignment slice",
                )
                raw += part(lib["url"], offset + consumed, size)
                consumed += size
                blocks, raw, skip = inflate(raw, skip)
                buf.extend(blocks)
                start = 0
                while start + 4 <= len(buf):
                    n = 4 + struct.unpack_from("<i", buf, start)[0]
                    require(n >= 36, "Truncated alignment")
                    if start + n > len(buf):
                        break
                    ref, pos = struct.unpack_from("<ii", buf, start + 4)
                    require(ref >= ci and (ref > ci or pos >= previous), "Unsorted BAM")
                    if ref > ci or pos > x:
                        done = True
                        break
                    previous = pos
                    if pos >= x - 35:
                        stream.write(bytes(buf[start : start + n]))
                    start += n
                buf = buf[start:]
        with pysam.AlignmentFile(str(path), "rb") as f:
            return [
                r for r in f if r.reference_end is not None and r.reference_end > x
            ], consumed


def observe(reads, site, lab):
    """Only contiguous ungapped reads matching one entire local version qualify."""
    chrom, x, a, b = site
    width = 20 if lab == "Duke" else 36
    calls = []
    for r in reads:
        if (
            r.flag & (0x1 | 0x4 | 0x100 | 0x200 | 0x400 | 0x800)
            or r.mapping_quality == 0
            or r.cigartuples != [(0, width)]
            or r.reference_name != chrom
            or not r.query_sequence
            or r.query_qualities is None
        ):
            continue
        j = x - r.reference_start
        if not (0 <= j < width and r.query_qualities[j] >= 20):
            continue
        sequence = r.query_sequence.upper()
        substrings = [s[35 - j : 35 - j + width] for s in (a, b)]
        if sequence in substrings:
            calls.append(
                [j, int(r.is_reverse), substrings.index(sequence), r.mapping_quality]
            )
    return dict(raw=len(reads), matched=calls)


def collect(cache, lib, sites, workers=2):
    code = lib["lab"] + str(lib["replicate"])
    out = cache / (code + ".json")
    token = identity([lib, sites])
    result = {}
    if out.is_file():
        state = json.loads(out.read_text())
        require(state["identity"] == token, "Unexpected prior alignment selection")
        result = state["rows"]
    if set(result) == set(sites):
        return
    lookup = index(cache, lib)
    first = next(k for k, v in sites.items() if v)

    def process(key):
        if sites[key] is None:
            return key, {}
        chrom, x, _, _ = sites[key]
        alignments, size = overlaps(cache, lib, lookup, chrom, x)
        if key == first:
            repeat, extra = overlaps(cache, lib, lookup, chrom, x, earlier=1)
            size += extra
            require(
                [r.to_string() for r in alignments] == [r.to_string() for r in repeat],
                "Different counts from earlier tile",
            )
        return key, dict(observe(alignments, sites[key], lib["lab"]), transfer=size)

    print(code, len(result), "cached", flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for key, row in pool.map(process, [k for k in sites if k not in result]):
            result[key] = row
            if len(result) % 25 == 0:
                print(code, len(result), "of", len(sites), flush=True)
            local_write(out, json.dumps(dict(identity=token, rows=result)).encode())
    print(code, "complete", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fibers", required=True, type=Path)
    p.add_argument("--cache", required=True, type=Path)
    p.add_argument("--workers", type=int, choices=(1, 2, 3), default=2)
    a = p.parse_args()
    cache = cache_root(a.cache)
    sites = mapped(a.fibers, cache)
    for lib in LIBRARIES:
        collect(cache, lib, sites, a.workers)


if __name__ == "__main__":
    main()
