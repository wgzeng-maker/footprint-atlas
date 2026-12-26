"""Independent bit counts and sign checks from the archived weighted patterns."""

from collections import defaultdict
import csv
import gzip
from itertools import combinations
from math import log, exp
from pathlib import Path
from statistics import fmean

from patches.tables import data, require

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
CELLS = tuple("n" + a + b for a in "MUx" for b in "MUx")


def marks(r):
    n = int(r["sites"])
    masks = [[0, 0, 0] for _ in range(2 * n + 3)]
    total = 0
    for part in r["cells"].split("|"):
        label, count = part.split(".")
        k = int(label, 16)
        size = int(count)
        require(0 < size <= int(r["converted"]) <= 100000, "Depth")
        rows = ((1 << size) - 1) << total
        for v in reversed(masks):
            k, t = divmod(k, 3)
            v[t] |= rows
        total += size
        require(k == 0, "Unknown edge")
    require(total == int(r["converted"]), "Read depth")
    return masks


def layout(b, n):
    bases = range(281, 601, 40) if not b else range(274, 600, 37)
    return [i + d for i in list(bases)[:n] for d in (0, 21)] + [159, 164, 190]


def recount():
    current = csv.field_size_limit(1 << 22)
    try:
        with gzip.open(
            ROOT.parent / "mixtures" / "partial.csv.gz", "rt", encoding="ascii"
        ) as f:
            for r in csv.DictReader(f):
                n = int(r["sites"])
                if n == 0:
                    continue
                m = marks(r)
                sample = (
                    r["series"],
                    int(r["minute"]),
                    int(r["rep"]),
                    r["method"],
                    int(r["background"]),
                    n,
                )
                seq = layout(*sample[4:])
                for i, j in combinations(range(len(seq)), 2):
                    kind = (
                        "core"
                        if seq[i] < 200
                        else "bridge"
                        if seq[j] < 200
                        else "same"
                        if seq[j] - seq[i] == 21
                        else "other"
                    )
                    yield (
                        (*sample, kind, seq[i], seq[j]),
                        tuple((a & b).bit_count() for a in m[i] for b in m[j]),
                    )
    finally:
        csv.field_size_limit(current)


def key(r):
    return (
        r["series"],
        int(r["minute"]),
        int(r["rep"]),
        r["method"],
        int(r.get("target", r.get("background"))),
        int(r["sites"]),
        r["kind"],
    )


def verify_tables():
    exact = dict(recount())
    rows = data(OUT / "links.csv.gz")
    require(len(rows) == len(exact) == 35280, "Pair count")
    seen = {}
    for r in rows:
        k = (*key(r), int(r["first"]), int(r["second"]))
        seen[k] = tuple(int(r[c]) for c in CELLS)
    require(seen == exact, "Pair table differs")
    return exact


def sign(t):
    # Exact integer determinant at the two extreme fillings. Enumerate
    # every possible partition of reads with two missing positions.
    a, b, c, d, e, f, g, h, i = t
    neg = max((b + c + h + v) * (d + f + g + i - v) for v in range(i + 1))
    pos = max((a + c + g + v) * (e + f + h + i - v) for v in range(i + 1))
    return int(a * e > neg) - int(pos < b * d)


def verify_signs(tables):
    counts = defaultdict(list)
    for k, t in tables.items():
        other = (*k[:2], 3 - k[2], *k[3:])
        counts[k[:-2]].append((sign(t), sign(tables[other])))
    rows = data(OUT / "structure.csv.gz")
    require(len(rows) == len(counts), "Series count")
    for r in rows:
        signs = counts.pop(key(r))
        opposite = signs.count((-1, 1)) + signs.count((1, -1))
        require(
            len(signs) == int(r["count"])
            and signs.count((1, 1)) == int(r["both_up"])
            and signs.count((-1, -1)) == int(r["both_down"])
            and opposite == int(r["opposite"]),
            "Different sign interval",
        )


def record(t):
    a, b, _, c, d, *_ = t
    n = a + b + c + d
    return (
        (a + b) / n,
        (a + c) / n,
        a / n,
        log((2 * a + 1) * (2 * d + 1) / ((2 * b + 1) * (2 * c + 1))),
    )


def estimate(x, y, t):
    odds = exp(t)
    lo, hi = max(0.0, x + y - 1), min(x, y)
    for _ in range(51):
        z = (lo + hi) / 2
        if z * (1 - x - y + z) > odds * (x - z) * (y - z):
            hi = z
        else:
            lo = z
    return (lo + hi) / 2


def verify_errors(tables):
    losses = {}
    for s in ("main", "control"):
        for r in data(OUT / (s + ".csv.gz")):
            if r["target"] == "0" or r["source"] != "other" or r["model"] == "shuffle":
                continue
            k = (
                s,
                int(r["rep"]),
                r["method"],
                int(r["target"]),
                int(r["sites"]),
                r["kind"],
                int(r["late"]),
                r["model"],
            )
            require(k not in losses, "Repeated score")
            losses[k] = float(r["mse"])
    rec = {k: record(t) for k, t in tables.items()}
    means = defaultdict(list)
    for k, v in rec.items():
        means[k[:-2]].append(v[-1])
    avg = {k: fmean(v) for k, v in means.items()}
    check = defaultdict(list)
    for (s, t, r, m, b, n, kind, i, j), (x, y, a, _) in rec.items():
        if not b or t == 120:
            continue
        first = 120 if t == 480 else 480

        def group(t0, b0):
            return (s, t0, 3 - r, m, b0, n, kind)

        def val(t0, b0):
            return rec[(*group(t0, b0), i, j)][-1]

        u, v = val(first, b), val(t, 3 - b)
        for name, theta in dict(
            independent=0.0,
            common=avg[group(first, b)],
            early=u,
            peer=v,
            mean=(u + v) / 2,
            change=u + v - val(first, 3 - b),
            repeat=val(t, b),
        ).items():
            err = 100 * (a - estimate(x, y, theta))
            check[(s, r, m, b, n, kind, t, name)].append(err * err)
    require(
        check.keys() == losses.keys()
        and max(abs(losses[k] - fmean(err)) for k, err in check.items()) < 5.1e-10,
        "Independent forecast reproduction",
    )
    return len(check)


def main():
    tables = verify_tables()
    verify_signs(tables)
    n = verify_errors(tables)
    print(
        f"Verified {len(tables):,} weighted pair tables, all sign classifications and {n:,} prediction errors."
    )


if __name__ == "__main__":
    main()
