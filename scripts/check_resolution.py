"""Recount mouse opportunities from records, independently of the packed grid scan."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, isclose, prod
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from visibility import records_io as records  # noqa: E402
from footprint_atlas.resolution import depth_floor  # noqa: E402

OUT = ROOT / "resolution" / "results"
KEYS = (
    "choices",
    "called",
    "depth",
    "depth05",
    "depth742",
    "depth_family",
    "variable",
    "allowed05",
    "allowed742",
    "allowed_family",
    "actual_family",
)
PRIMARY = records.LIBS[:2]


def need(ok):
    if not ok:
        raise ValueError("Resolution inventory disagrees with the individual fragments")


def read(stem):
    with (OUT / (stem + ".csv")).open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def conditional(a, b):
    """Advance the positive and negative endpoints until a cell becomes negative."""
    sign = [1 if (i ^ (len(a) - 1)).bit_count() % 2 == 0 else -1 for i in range(len(a))]
    m = 1
    for x, y, s in zip(a, b, sign, strict=True):
        m *= factorial(x + y)
    weights = {}
    for step in (-1, 1):
        d = 0
        while True:
            down = [x - s * d for x, s in zip(a, sign, strict=True)]
            up = [x + s * d for x, s in zip(b, sign, strict=True)]
            if min(*down, *up) < 0:
                break
            weights[d] = m // prod(factorial(z) for z in down + up)
            d += step
    return weights


@lru_cache(None)
def best(d, depths):
    return depth_floor(d, depths)


def count(summary, d, rows, cut, extremes):
    depths = tuple((sum(a), sum(b)) for a, b in rows)
    n = max(min(x) for x in depths)
    if n == 0:
        return
    summary["called"] += 1
    if n < 1 << (d - 1):
        return
    summary["depth"] += 1
    q = best(d, depths)
    for label, threshold in (("05", 20), ("742", 14840), ("_family", cut)):
        summary["depth" + label] += int(q.denominator >= threshold)
    # A nontrivial move must be able to donate all the words of opposite parities.
    if not any(
        all((a if i.bit_count() % 2 == k else b)[i] for i in range(1 << d))
        for a, b in rows
        for k in (0, 1)
    ):
        return
    summary["variable"] += 1
    w = {0: 1}
    for a, b in rows:
        v = conditional(a, b)
        g = Counter()
        for x, u in w.items():
            for y, t in v.items():
                g[x + y] += u * t
        w = g
    need(len(w) > 1)
    endpoint = min(w[min(w)], w[max(w)])
    actual = min(sum(u for x, u in w.items() if s * x >= 0) for s in (1, -1))
    z = sum(w.values())
    need(Fraction(endpoint, z) >= q)
    extremes[0] = min(extremes[0], Fraction(endpoint, z))
    extremes[1] = min(extremes[1], Fraction(actual, z))
    for label, threshold in (("05", 20), ("742", 14840), ("_family", cut)):
        summary["allowed" + label] += int(endpoint * threshold <= z)
    summary["actual_family"] += int(actual * cut <= z)


def check_grid(w, d, strict, cut, grid, target):
    eligible = [i for i, s in enumerate(w.sites) if s.shared]
    observed = defaultdict(lambda: [[0] * (1 << d) for _ in range(4)])
    for f in w.fragments:
        if f.lib > 1 or (strict and not f.tight):
            continue
        visible = [j for j in eligible if f.calls[j] in "oP"]
        for c in combinations(visible, d):
            word = 0
            for k in c:
                word = word * 2 + int(f.calls[k] == "P")
            observed[c][2 * f.lib + f.version][word] += 1
    counts = defaultdict(Counter)
    ends = defaultdict(lambda: [Fraction(1), Fraction(1)])
    for c, h in observed.items():
        keys = ["all"]
        if d == 3:
            x, y, z = (w.sites[i] for i in c)
            if y.pos - x.pos >= 50 and z.pos - y.pos >= 50:
                keys.append("spaced")
            if x.core and y.core and z.core:
                keys.append("four")
        rows = (h[:2], h[2:])
        for i, lib in enumerate((*PRIMARY, "pooled")):
            selection = rows if i == 2 else (rows[i],)
            for band in keys:
                count(counts[lib, band], d, selection, cut, ends[lib, band])
    choices = {"all": comb(len(eligible), d)}
    if d == 3:
        pos = [w.sites[i].pos for i in eligible]
        choices["four"] = 4
        choices["spaced"] = sum(
            sum(x - y >= 50 for y in pos) * sum(y - x >= 50 for y in pos) for x in pos
        )
    for lib in (*PRIMARY, "pooled"):
        for b, n in choices.items():
            counts[lib, b]["choices"] = n
            out = target.pop((grid, lib, w.k, d, b))
            need(all(counts[lib, b][k] == int(out[k]) for k in KEYS))
            need(
                all(
                    isclose(float(out[k]), v, rel_tol=1e-10, abs_tol=0.0)
                    for k, v in zip(("best", "observed"), ends[lib, b], strict=True)
                )
            )


def main():
    rows = read("mouse_regions")
    keys = {
        (r["grid"], r["library"], int(r["locus"]), int(r["order"]), r["band"]): r
        for r in rows
    }
    need(len(keys) == len(rows))
    for label in ("gch", "strict", "dual", "no_gcg"):
        regions = records.load(rule="gch" if label == "strict" else label)
        family = sum(
            comb(sum(s.shared for s in w.sites), d) for w in regions for d in (1, 2, 3)
        )
        for w in regions:
            for d in (1, 2, 3):
                check_grid(w, d, label == "strict", 40 * family, label, keys)
        for out in read("mouse"):
            if out["grid"] != label:
                continue
            cells = [
                r
                for r in rows
                if all(r[k] == out[k] for k in ("grid", "library", "order", "band"))
            ]
            need(int(out["family"]) == family and len(cells) == len(regions) == 66)
            for name in KEYS:
                need(sum(int(r[name]) for r in cells) == int(out[name]))
            for name in ("best", "observed"):
                need(min(float(r[name]) for r in cells) == float(out[name]))
        print(
            f"Recounted {label} at all three orders from the recorded calls.",
            flush=True,
        )
    need(not keys)


if __name__ == "__main__":
    main()
