"""Independent audit via full cubes, raw ternary digits and integer path augmentations."""

from collections import Counter, deque
import csv
from fractions import Fraction
import gzip
from math import isclose
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "ordering" / "results"


def need(ok):
    if not ok:
        raise ValueError("Order check failed")


def close(a, b):
    need(isclose(float(a), float(b), rel_tol=2e-9, abs_tol=1e-9))


def read(file):
    f = gzip.open if file.suffix == ".gz" else open
    with f(file, "rt", encoding="ascii", newline="") as stream:
        return list(csv.DictReader(stream))


def full_cube(weights):
    """Edmonds-Karp on every word and the cover relations, including empty cells."""
    n = len(weights)
    src, dst = n, n + 1
    neighbors = [{} for _ in range(n + 2)]

    def link(i, j, val):
        neighbors[i][j] = val
        neighbors[j][i] = 0

    total = sum(max(0, x) for x in weights)
    for i, v in enumerate(weights):
        if v > 0:
            link(src, i, v)
        if v < 0:
            link(i, dst, -v)
        bit = 1
        while bit < n:
            if not i & bit:
                link(i, i | bit, total + 1)
            bit *= 2
    while True:
        parent = [-1] * (n + 2)
        parent[src] = src
        todo = deque([src])
        while todo and parent[dst] == -1:
            i = todo.popleft()
            for j, val in neighbors[i].items():
                if val and parent[j] == -1:
                    parent[j] = i
                    todo.append(j)
        if parent[dst] == -1:
            return {i for i in range(n) if parent[i] != -1}
        path = []
        here = dst
        while here != src:
            path.append((parent[here], here))
            here = parent[here]
        pushed = min(neighbors[i][j] for i, j in path)
        for i, j in path:
            neighbors[i][j] -= pushed
            neighbors[j][i] += pushed


def keys(r):
    return (
        int(r["sites"]),
        int(r["minute"]),
        int(r["background"]),
        r["series"],
        int(r["rep"]),
    )


def tables():
    data = {
        keys(r): list(map(int, r["patterns"].split("|")))
        for r in read(ROOT / "activation" / "panel.csv")
        if int(r["sites"]) in range(5, 9) and r["minute"] in ("120", "480")
    }
    need(len(data) == 96)
    return data


def score(weights, rule):
    return sum(weights[i] for i in rule)


def weights(a, b, sign):
    n, m = sum(a), sum(b)
    return [sign * (n * y - m * x) for x, y in zip(a, b, strict=True)], n * m


def verify(data):
    rules = read(OUT / "rules.csv")
    detail = read(OUT / "checks.csv")
    need(len(rules) == 48 and len(detail) == 192)
    count = 0
    used = set()
    for r in rules:
        n, t, i, j = (int(r[k]) for k in ("sites", "minute", "first", "second"))
        sign = 1 if r["direction"] == "more" else -1
        key = i, j, n, t, sign
        need(key not in used)
        used.add(key)
        a, b = [data[n, t, g, "main", 1] for g in (i, j)]
        w, d = weights(a, b, sign)
        event = full_cube(w)
        codes = [int(v) for v in r["words"].split("|") if v]
        need({k for k in range(1 << n) if any(k & v == v for v in codes)} == event)
        optimum = score(w, event)
        close(optimum / d, r["discovery"])
        for row in detail:
            if any(
                row[k] != r[k]
                for k in ("sites", "minute", "first", "second", "direction")
            ):
                continue
            u, v = [data[n, t, g, row["series"], int(row["rep"])] for g in (i, j)]
            p, q = weights(u, v, sign)
            for side, h in (("first", u), ("second", v)):
                need(
                    score(h, event) == int(row[side + "_hit"])
                    and sum(h) == int(row[side + "_n"])
                )
            close(score(p, event) / q, row["effect"])
            close(score(p, full_cube(p)) / q, row["refit"])
            for col, sgn in (("min_tied", -1), ("max_tied", 1)):
                tied = full_cube(
                    [x * (2 * q + 1) + sgn * y for x, y in zip(w, p, strict=True)]
                )
                need(score(w, tied) == optimum)
                close(score(p, tied) / q, row[col])
            count += 1
    need(count == 192)
    print(
        "Checked all 48 selected labels and 192 comparisons on full Boolean cubes",
        flush=True,
    )


def edge_histogram():
    out = {}
    for r in read(ROOT / "mixtures" / "partial.csv.gz"):
        k = keys(r)
        n, t, b, *_ = k
        if n < 5 or t not in (120, 480):
            continue
        h = Counter()
        for pair in r["cells"].split("|"):
            token, num = pair.split(".")
            z = int(token, 16) // 27
            digits = []
            for _ in range(2 * n):
                z, d = divmod(z, 3)
                digits.append(d)
            need(z == 0)
            h[tuple(reversed(digits))] += int(num)
        need(sum(h.values()) == int(r["converted"]))
        out[(*k, r["method"])] = h
    need(len(out) == 192)
    return out


def joint(data):
    combined = {}
    size = 0
    for r in read(ROOT / "ordering" / "joint.csv.gz"):
        k = keys(r)
        need(k not in combined)
        hs = [Counter() for _ in range(4)]
        for cell in r["cells"].split("|"):
            word, f = cell.split(".")
            mask, both, middle, either = int(word, 16).to_bytes(4, "little")
            need(mask & either == 0 and (both | middle) & ~either == 0)
            for h, x in zip(
                hs, (mask, mask | both, mask | middle, mask | either), strict=True
            ):
                h[x] += int(f)
        need(hs[0] == Counter(dict(enumerate(data[k]))))
        size += sum(hs[0].values())
        combined[k] = hs
    need(size == 600918 and len(combined) == 96)
    return combined


def projections(raw):
    out = {}
    for k, h in raw.items():
        lo, hi, cc = Counter(), Counter(), Counter()
        for word, c in h.items():
            p = q = 0
            for i in range(0, len(word), 2):
                pair = word[i : i + 2]
                p = 2 * p + int(pair == (1, 1))
                q = 2 * q + int(0 not in pair)
            lo[p] += c
            hi[q] += c
            if p == q:
                cc[p] += c
        out[k] = lo, hi, cc
    return out


def audit_labels(data, raw):
    annotated = joint(data)
    partial = projections(raw)
    learned = {
        (int(r["sites"]), int(r["minute"])): list(map(int, r["words"].split("|")))
        for r in read(OUT / "rules.csv")
        if r["first"] == "1" and r["direction"] == "less"
    }
    checks = read(OUT / "nucleosomes.csv")
    need(len(checks) == 576)
    for row in checks:
        n, t, s, r = (
            int(row["sites"]),
            int(row["minute"]),
            row["series"],
            int(row["rep"]),
        )
        j = ("both", "middle", "either").index(row["overlap"]) + 1
        target = row["target"]

        def score_of_word(x):
            if target == "any":
                return int(x != 0)
            if target == "mean":
                return Fraction(x.bit_count(), n)
            return int(any(w & x == w for w in learned[n, t]))

        lut = [score_of_word(x) for x in range(1 << n)]

        def avg(sample):
            return Fraction(
                sum(lut[x] * v for x, v in sample.items()), sum(sample.values())
            )

        tables = []
        for b in (1, 2):
            k = n, t, b, s, r
            a, both = avg(annotated[k][0]), avg(annotated[k][j])
            close(a, row[f"tf_{b}"])
            close(both, row[f"union_{b}"])
            close(both - a, row[f"added_{b}"])
            tables.append([avg(v) for v in partial[*k, row["method"]]])
        (a, u, c), (d, v, f) = tables
        close(a - v, row["raw_low"])
        close(u - d, row["raw_high"])
        close(c - f, row["raw_complete"])
    print("Reconciled 600,918 joint rows and 576 edge comparisons", flush=True)


def run():
    data = tables()
    verify(data)
    raw = edge_histogram()
    audit_labels(data, raw)


if __name__ == "__main__":
    run()
