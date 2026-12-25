import concurrent.futures as cf
import gzip
import os
import struct
import zlib

idx = gzip.open("strains.tbi", "rb")


def read(fmt):
    return struct.unpack("<" + fmt, idx.read(struct.calcsize("<" + fmt)))


def num():
    return read("i")[0]


n = read("4s7i")[-1]
chroms = idx.read(num()).rstrip(b"\0").decode().split("\0")
linear = {}
for ch in chroms:
    for _ in range(num()):
        k = num()
        idx.read(16 * num())
    linear[ch] = read("Q" * num())


def snps(t):
    c, x = t
    ch = "chr" + str(c)
    row = linear[ch]
    lo = row[(x - 1100) // 16384] >> 16
    hi = (row[(x + 1100) // 16384 + 1] >> 16) + 131072
    assert 0 < hi - lo < 10000000, (lo, hi)
    path = "vcf/" + str(lo) + "-" + str(hi)
    if os.path.exists(path):
        data = open(path, "rb").read()
    else:
        with open("strains.vcf.gz", "rb") as source:
            source.seek(lo)
            data = source.read(hi - lo)
    assert len(data) == hi - lo
    buf = []
    while len(data) > 20:
        n = struct.unpack_from("<H", data, 16)[0] + 1
        if len(data) < n:
            break
        buf.append(zlib.decompress(data[:n], 31))
        data = data[n:]
    out = []
    for s in b"".join(buf).splitlines():
        f = s.decode().split("\t")
        if len(f) < 45 or f[0] != ch or abs(int(f[1]) - 1 - x) > 1060:
            continue
        gt = f[24].split(":")
        if gt[0] == "0/0" or len(gt) < 2:
            continue
        out.append((c, int(f[1]) - 1, f[3], f[4], gt[0], gt[-1]))
    return out


if __name__ == "__main__":
    a, b = [
        {
            (i, j): v
            for i, j, r, v in [map(int, line.split()) for line in open("vars" + s)]
            if r
        }
        for s in ["84", "85"]
    ]
    hits = sorted(a.keys() & b.keys(), key=lambda t: -min(a[t], b[t]))
    print(len(hits), [(t, a[t], b[t]) for t in hits[:5]], flush=True)
    with cf.ThreadPoolExecutor(6) as ex, open("vcf.txt", "w") as f:
        for t, v in zip(hits, ex.map(snps, hits[:120])):
            for item in v:
                print(*item, file=f)
            f.flush()
