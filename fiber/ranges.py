"""Read bounded byte ranges of the published hg38 twoBit and coordinate-sorted BAM."""

import gzip
import io
from pathlib import Path
import struct
import tempfile
import zlib

from sources import BAM, GENOME, fetch, part, require


def i4(f):
    return struct.unpack("<i", f.read(4))[0]


class Reference:
    def __init__(self):
        file = io.BytesIO(part(GENOME, 0, 80001))
        require(i4(file) == 0x1A412743 and i4(file) == 0, "Unexpected twoBit header")
        count = i4(file)
        require(i4(file) == 0, "Nonzero twoBit reserved field")
        self.offset = {}
        self.meta = {}
        for _ in range(count):
            chrom = file.read(file.read(1)[0]).decode()
            self.offset[chrom] = i4(file)

    def window(self, chrom, center):
        if chrom not in self.meta:
            offset = self.offset[chrom]
            length, count = struct.unpack("<II", part(GENOME, offset, 8))
            pos = 8 + 8 * count
            raw = part(GENOME, offset, pos + 4)
            starts = struct.unpack_from(f"<{count}I", raw, 8)
            sizes = struct.unpack_from(f"<{count}I", raw, 8 + 4 * count)
            mask_count = struct.unpack_from("<I", raw, pos)[0]
            self.meta[chrom] = (
                length,
                list(zip(starts, sizes)),
                offset + pos + 8 + 8 * mask_count,
            )
        length, gaps, packed = self.meta[chrom]
        left, right = center - 1024, center + 1024
        require(left >= 0 and right <= length, "Missing reference span")
        require(
            not any(a < right and a + b > left for a, b in gaps), "Reference contains N"
        )
        data = part(GENOME, packed + left // 4, (right + 3) // 4 - left // 4)
        return "".join(
            "TCAG"[(data[j // 4] >> (6 - 2 * (j % 4))) & 3]
            for j in range(left % 4, left % 4 + 2048)
        )


def index(directory):
    """Recover the header and 16-kb linear lower bounds. Never fetch the whole BAM."""
    fetch(directory, ["fire.bai"])
    with gzip.GzipFile(fileobj=io.BytesIO(part(BAM, 0, 135168))) as f:
        require(f.read(4) == b"BAM\x01", "Expected BAM")
        f.read(i4(f))
        names = []
        for _ in range(i4(f)):
            names.append(f.read(i4(f))[:-1].decode())
            i4(f)
        size = f.tell()
        f.seek(0)
        header = f.read(size)
    with (directory / "fire.bai").open("rb") as f:
        require(f.read(4) == b"BAI\x01" and len(names) == i4(f), "Inconsistent index")
        idx = {}
        for j, chrom in enumerate(names):
            for _ in range(i4(f)):
                i4(f)
                f.seek(16 * i4(f), 1)
            n = i4(f)
            idx[chrom] = (j, struct.unpack(f"<{n}Q", f.read(n * 8)))
    return header, idx


def inflate(raw, skip):
    """Return complete, CRC-checked BGZF payloads and a partial block, if any."""
    p = 0
    buf = bytearray()
    while p + 18 <= len(raw):
        require(
            raw[p : p + 4] == b"\x1f\x8b\x08\x04"
            and raw[p + 12 : p + 16] == b"BC\x02\x00",
            "Expected BGZF",
        )
        size = 1 + struct.unpack_from("<H", raw, p + 16)[0]
        require(size >= 26, "Short BGZF block")
        if p + size > len(raw):
            break
        block = zlib.decompress(raw[p : p + size], 31)
        require(skip <= len(block), "Bad virtual offset")
        buf.extend(block[skip:])
        skip = 0
        p += size
    return buf, raw[p:], skip


def records(header, idx, chrom, left, right, earlier=False):
    """Extract a tile through the first record past the interval start range.

    A BAI linear entry is a lower bound on records overlapping its tile.
    Decode complete BAM records from that virtual offset until the first
    record starting at or past 'right', then let pysam parse alignments.
    """
    import pysam

    ci, linear = idx[chrom]
    tile = (left >> 14) - int(earlier)
    require(0 <= tile < len(linear) and linear[tile] > 0, "Missing BAM index entry")
    offset = linear[tile] >> 16
    skip = linear[tile] & 65535
    total = 0
    raw = b""
    buf = bytearray()
    prev = -1
    done = False
    with tempfile.TemporaryDirectory() as name:
        path = Path(name) / "one.bam"
        with pysam.BGZFile(str(path), "wb") as out:
            out.write(header)
            while not done:
                require(total < 32 * 2**20, "Slice too large")
                size = 2**20 if total else 2**21
                raw += part(BAM, offset + total, size)
                total += size
                chunk, raw, skip = inflate(raw, skip)
                buf.extend(chunk)
                pos = 0
                while pos + 4 <= len(buf):
                    n = 4 + struct.unpack_from("<i", buf, pos)[0]
                    require(n >= 36, "Short BAM record")
                    if pos + n > len(buf):
                        break
                    ref, x = struct.unpack_from("<ii", buf, pos + 4)
                    require(ref >= ci and (ref > ci or x >= prev), "Unsorted slice")
                    if ref > ci or x >= right:
                        done = True
                        break
                    prev = x
                    out.write(bytes(buf[pos : pos + n]))
                    pos += n
                buf = buf[pos:]
        with pysam.AlignmentFile(str(path), "rb") as f:
            rows = [
                r for r in f if r.reference_end is not None and r.reference_end > left
            ]
    return rows, total
