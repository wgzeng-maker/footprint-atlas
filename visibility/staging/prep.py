import bisect
import gzip
from collections import defaultdict

import numpy as np
import pandas as pd

from scan import rc

variants = {}
for line in open("vcf.txt"):
    c, i, u, v, gt, fi = line.split()
    if gt != "1/1" or fi != "1" or len(v) != 1 or len(u) != 1 or v not in "ACGT":
        continue
    variants[int(c), int(i)] = (u, v)
seqs = {c: open("chr" + str(c)).read() for c in [1, 3, 6]}
a, b = [
    {
        (i, j): v
        for i, j, r, v in [map(int, row.split()) for row in open("vars" + s)]
        if r
    }
    for s in ["84", "85"]
]
hits = sorted(a.keys() & b.keys(), key=lambda t: -min(a[t], b[t]))[:120]
cand = [k for k in hits if k in variants and set(variants[k]) == set("CT")]
print(len(cand), len(variants))
where = {c: sorted(i for j, i in cand if j == c) for c in seqs}
reads = defaultdict(list)
for run in ["84", "85"]:
    for line in gzip.open("clean" + run + ".gz", "rt"):
        ch, pos, rev, s = line.split()
        if rev == "0":
            continue
        p = int(pos)
        c = int(ch)
        for i in where[c][
            bisect.bisect_left(where[c], p + 8) : bisect.bisect_left(
                where[c], p + len(s) - 8
            )
        ]:
            reads[c, i].append((run, p, rc(s)))
meta = []
arrays = {}
counts = []
for c, i in cand:
    if any(u["chrom"] == c and abs(u["pos"] - i) < 2048 for u in meta):
        continue
    u, v = variants[c, i]
    ref = seqs[c][i - 1023 : i + 1025]
    alt = list(ref)
    if set(ref) - set("ACGT"):
        continue
    for j in range(i - 1023, i + 1025):
        if (c, j) in variants:
            old, new = variants[c, j]
            assert ref[j - i + 1023] == old
            alt[j - i + 1023] = new
    alt = "".join(alt)
    if not (ref[1023] == u and alt[1023] == v):
        continue
    orig, other = rc(ref), rc(alt)

    def mask(d, j):
        return d[j - 1 : j + 1] == "GC" and d[j + 1] != "G"

    good = [
        j
        for j in range(950, 1099)
        if mask(orig, j)
        and mask(other, j)
        and orig[j - 1 : j + 2] == other[j - 1 : j + 2]
    ]
    sites = []
    for j in sorted(good, key=lambda j: abs(j - 1024)):
        if all(abs(j - previous) >= 5 for previous in sites):
            sites.append(j)
        if len(sites) == 4:
            break
    if len(sites) < 4:
        continue
    sites.sort()
    row = np.zeros((2, 2, 16), int)
    for run, p, s in reads[c, i]:
        if s[i - p] not in (u, v):
            continue
        y = [
            s[i + 1024 - j - p] if 5 <= i + 1024 - j - p < len(s) - 5 else "-"
            for j in sites
        ]
        if set(y) - set("GA"):
            continue
        idx = int("".join("01"[j == "A"] for j in y), 2)
        row[int(run) - 84, int(s[i - p] == v), idx] += 1
    depth = row.sum(2)
    if depth.min() < 3 or (depth.min(1) / depth.sum(1)).min() < 0.15:
        continue
    meta.append(
        dict(
            chrom=c,
            pos=i,
            ref=u,
            alt=v,
            changes=sum(x != y for x, y in zip(orig, other)),
            sites=",".join(map(str, sites)),
            min_depth=depth.min(),
            total=depth.sum(),
        )
    )
    k = len(meta) - 1
    arrays["d" + str(k)] = np.array(
        [["ACGT".index(j) for j in st] for st in (orig, other)], dtype="int8"
    )
    arrays["s" + str(k)] = np.array(sites)
    counts.append(row)
print(len(meta))
m = pd.DataFrame(meta)
if meta:
    print(m.describe().round(1))
    m.to_csv("loci.csv", index=False)
    np.savez_compressed("input.npz", **arrays)
    np.save("counts.npy", np.array(counts))
