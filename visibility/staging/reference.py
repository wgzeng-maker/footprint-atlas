import struct

import numpy as np

a = open("mm10.2bit", "rb").read(10240)
i = 16
loc = {}
for k in range(66):
    n = a[i]
    loc[a[i + 1 : i + 1 + n].decode()] = struct.unpack_from("<I", a, i + 1 + n)[0]
    i += 5 + n
for chrom in ["chr1", "chr3", "chr6"]:
    i = loc[chrom]
    j = min(y for y in loc.values() if y > i)
    with open("mm10.2bit", "rb") as f:
        f.seek(i)
        a = f.read(j - i)
    n, m = struct.unpack_from("<II", a)
    starts = np.frombuffer(a, "<u4", m, 8)
    sizes = np.frombuffer(a, "<u4", m, 8 + 4 * m)
    k = 8 + 8 * m
    u = struct.unpack_from("<I", a, k)[0]
    x = np.frombuffer(a, np.uint8, (n + 3) // 4, k + 8 + 8 * u)
    y = np.empty(4 * len(x), dtype=np.uint8)
    for offset in range(4):
        y[offset::4] = np.frombuffer(b"TCAG", np.uint8)[(x >> (6 - 2 * offset)) & 3]
    for p, s in zip(starts, sizes):
        y[p : p + s] = 78
    y[:n].tofile(chrom)
    print(chrom, n)
