import gzip
import sys
from collections import Counter

comp = str.maketrans("ACGTN", "TGCAN")


def rc(x):
    return x.translate(comp)[::-1]


def clean(run):
    seqs = {c: open("chr" + str(c)).read() for c in [1, 3, 6]}
    cnt = Counter()
    seen = set()
    bad = Counter()
    with gzip.open("clean" + run + ".gz", "wt") as f:
        for line in gzip.open("mapped" + run + ".gz", "rt"):
            _, a, b, z = line.split()
            a = int(a)
            b = int(b)
            cnt["input"] += 1
            if (a, b) in seen:
                continue
            seen.add((a, b))
            n = b - a + 150
            if n < 155 or n > 300:
                continue
            x, y = z[:150], rc(z[150:])
            seq = x[: n // 2] + y[150 - n + n // 2 :]
            ch, pos = divmod(abs(a), 200000000)
            if a < 0:
                pos += 24 - n
            ref = seqs[ch][pos : pos + n]
            if a < 0:
                ref = rc(ref)
            if seq.count("N") > 2:
                continue
            mis = [
                i
                for i, (p, q) in enumerate(zip(ref, seq))
                if p != q and (p, q) != ("C", "T") and q != "N"
            ]
            if len(mis) > 5:
                continue
            cnt["pass"] += 1
            cnt["rev"] += a < 0
            for j in mis:
                if j < 8 or j >= n - 8 or "N" in seq[j - 2 : j + 3]:
                    continue
                if ref[j] not in "AG" or seq[j] not in "AG":
                    continue
                bad[ch, pos + j if a > 0 else pos + n - 1 - j, int(a < 0)] += 1
            print(ch, pos, int(a < 0), seq, file=f)
    print(cnt, len(bad), bad.most_common(5))
    with open("vars" + run, "w") as f:
        for key, v in bad.items():
            if v >= 3:
                print(*key, v, file=f)


if __name__ == "__main__":
    clean(sys.argv[1])
