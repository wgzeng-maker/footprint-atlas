"""Independently recount study results with integers, without NumPy."""

from collections import defaultdict
from functools import lru_cache
import csv
import gzip
from itertools import combinations
from math import comb, isclose, prod
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from association.terminal import inputs  # noqa: E402


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def close(x, y, tol=2e-8):
    need(
        isclose(float(x), float(y), rel_tol=1e-10, abs_tol=tol),
        f"Recount failed, {x} vs {y}",
    )


def read(stem):
    with (ROOT / "shapes" / "results" / (stem + ".csv")).open(
        encoding="ascii", newline=""
    ) as f:
        return list(csv.DictReader(f))


def tags(window):
    return ["WT", *sorted(t for t in window if t != "WT" and "+" not in t)]


def retained(window, guard):
    edits = [int(t[1:-1]) for t in tags(window)[1:]]
    return [i for i in window["WT"] if min(abs(i - k) for k in edits) > guard]


def discord(a, b):
    return (a & ~b).bit_count()


def contrasts(calls, measured):
    lookup = defaultdict(list)
    for item in read("claims"):
        lookup[item["window"]].append(item)
    locked = read("reversals")
    need(
        len(set(r["window"] for r in locked)) == len(locked) == len(calls),
        "Reversal coverage",
    )
    for row in locked:
        w = row["window"]
        versions = calls[w]
        items = lookup[w]
        grid = retained(versions, 5)
        need(int(row["retained"]) == len(grid), "Coordinate count")
        if row["left"] == "":
            need(not items and float(row["row_p"]) == 1, "Empty choice")
            continue
        i, j = int(row["left"]), int(row["right"])
        need(i < j and i in grid and j in grid, "Bad site pair")
        both = sum(
            bool(x and y) for x, y in zip(measured[w][i], measured[w][j], strict=True)
        )
        need(int(row["both_wt"]) == both, "Measured support")
        need(
            len(items) == 4 and [int(t["column"]) for t in items] == [i, j, i, j],
            "Wrong reversal claims",
        )
        need([int(t["sign"]) for t in items] == [1, 1, 1, -1], "Wrong selected signs")
        for field in ("before", "after"):
            need(
                items[0][field] == items[1][field]
                and items[2][field] == items[3][field],
                "Mismatched contrasts",
            )
        rows = []
        blocks = []
        earlier = []
        for z in items:
            site = int(z["column"])
            a = versions[z["before"]][site]
            b = versions[z["after"]][site]
            sign = int(z["sign"])
            up, down = (b, a) if sign == 1 else (a, b)
            pilot = (1 << 64) - 1
            earlier.append(discord(up & pilot, down) - discord(down & pilot, up))
            u = discord(up >> 64, down >> 64)
            v = discord(down >> 64, up >> 64)
            need((u, v) == (int(z["up"]), int(z["down"])), "Discordant calls")
            need(
                (a >> 64).bit_count() == int(z["first"])
                and (b >> 64).bit_count() == int(z["second"]),
                "Signed contrast totals",
            )
            rows.append(sum(comb(u + v, h) for h in range(v + 1)) / 2 ** (u + v))
            values = []
            for start in range(64, 192, 16):
                mask = 65535 << start
                values.append(
                    ((up & mask).bit_count() - (down & mask).bit_count()) / 16
                )
            blocks.append(
                min(1.0, 1 / prod(1 + x for x in values)) if min(values) > -1 else 1.0
            )
            close(z["directed"], (u - v) / 128)
            close(z["first64"], sum(values[:4]) / 4)
            close(z["last64"], sum(values[4:]) / 4)
        need(min(earlier) > 0, "Pilot orientation")
        close(max(rows), row["row_p"])
        close(max(blocks), row["block_p"])
        m = 10 if w.startswith("R") else 100
        close(min(1, m * max(rows)), row["row_bonferroni"])
        close(min(1, m * max(blocks)), row["block_bonferroni"])


def squared_signal(cells, sites):
    """Sum cross-products over distinct blocks by subtracting the eight diagonals."""

    def pairs(col):
        return sum(col) ** 2 - sum(z * z for z in col)

    num = 0
    m = len(cells)
    for p in sites:
        cols = [
            [(t[p] >> j & 65535).bit_count() for j in range(64, 192, 16)] for t in cells
        ]
        num += m * sum(pairs(z) for z in cols) - pairs(
            list(map(sum, zip(*cols, strict=True)))
        )
    return 10000 * num / (m * m * len(sites) * 16 * 16 * 8 * 7)


def checks_by_window(calls):
    items = defaultdict(dict)
    for r in read("windows"):
        items[r["window"], int(r["guard"])][r["view"]] = r
    need(set(items) == {(w, g) for w in calls for g in (5, 49)}, "Missing sensitivity")
    for (w, guard), views in items.items():
        grid = retained(calls[w], guard)
        p = len(grid)
        cells = [calls[w][t] for t in tags(calls[w])]
        r = views["sites"]
        need(int(r["versions"]) == len(cells) and int(r["sites"]) == p, "Grid changed")
        close(squared_signal(cells, grid), r["signal"])
        # Every subset has positive weight. The constant subset disappears
        # from all centered changes. Recombine the other three channels.
        q = 2 / p
        a = (1 - q) ** p
        b = p * q * (1 - q) ** (p - 1)
        c = comb(p, 2) * q * q * (1 - q) ** (p - 2)
        terms = [b, c, 1 - a - b - c]
        components = [views[k] for k in ("sites", "pairs", "higher")]
        full = views["whole"]
        close(
            sum(z * float(t["signal"]) for z, t in zip(terms, components, strict=True)),
            full["signal"],
        )
        for k in ("mean", "one", "two", "three"):
            if all(u[k] for u in [*components, full]):
                close(
                    sum(
                        z * float(t["signal"]) * float(t[k])
                        for z, t in zip(terms, components, strict=True)
                    ),
                    float(full["signal"]) * float(full[k]),
                )
        # Compare pair signal directly with XOR columns for a mix of broad
        # and dense panels, without applying the Hamming-distance kernel.
        if w in ("R01", "R02", "W13", "W66", "W23"):
            pairs = list(combinations(grid, 2))
            direct = [{(i, j): t[i] ^ t[j] for i, j in pairs} for t in cells]
            close(squared_signal(direct, pairs), views["pairs"]["signal"])
    for t in read("pooled"):
        group = t["group"]
        rows = [
            v[t["view"]]
            for (w, g), v in items.items()
            if w[0] == t["panel"]
            and g == int(t["guard"])
            and (
                group == "all"
                or (group == "no_R01" and w != "R01")
                or (group == "no_pilot" and v["sites"]["historical"] == "0")
                or group == v["sites"]["chrom"]
            )
        ]
        need(len(rows) == int(t["n"]), "Pooled window inventory")
        for k in ("signal", "square", "area"):
            close(sum(float(z[k]) for z in rows) / len(rows), t[k])
        if all(z["one"] for z in rows):
            close(
                sum(float(z["signal"]) * float(z["one"]) for z in rows) / len(rows),
                float(t["signal"]) * float(t["one"]),
            )


def packed(calls):
    other = defaultdict(dict)
    with gzip.open(ROOT / "hidden" / "extra.csv.gz", "rt", encoding="ascii") as f:
        for r in csv.DictReader(f):
            name, tag, n = r["window"], r["version"], int(r["n"])
            p = list(calls[name]["WT"])
            bits = bytes.fromhex(r["calls"])
            need(
                8 * len(bits) == len(p) * n and tag not in other[name], "Bad follow-up"
            )
            values = int.from_bytes(bits, "little")
            raw = f"{values:0{n * len(p)}b}"[::-1]
            other[name][tag] = (
                n,
                {i: int(raw[j :: len(p)][::-1], 2) for j, i in enumerate(p)},
            )
    need(
        len(other) == 9 and sum(map(len, other.values())) == 111, "Follow-up inventory"
    )
    return other


def part(calls, other, w, tag, i, stage, n):
    z = calls[w][tag][i] >> 64
    if stage == "suffix":
        length, addon = other[w][tag]
        need(length >= n + 320, "Short follow-up suffix")
        return (addon[i] >> 320) & ((1 << n) - 1)
    if stage == "extra" or (stage == "combined" and n > 128):
        length, addon = other[w][tag]
        need(length >= n - 128 * (stage != "extra"), "Short extension")
        z = (z | (addon[i] << 128)) if stage == "combined" else addon[i]
    return z & ((1 << n) - 1)


def check_reserve(calls, other):
    for r in read("details"):
        w, n = r["window"], int(r["n"])
        site = int(r["site"])
        a, b = [
            part(calls, other, w, r[q], site, r["stage"], n)
            for q in ("before", "after")
        ]
        if int(r["sign"]) == -1:
            a, b = b, a
        need(
            (discord(b, a), discord(a, b)) == (int(r["up"]), int(r["down"])),
            "Extra contrast",
        )
        close((b.bit_count() - a.bit_count()) / n, r["change"])


@lru_cache(maxsize=50000)
def overlap(n, x, y, k):
    return sum(comb(x, i) * comb(n - x, y - i) for i in range(k, min(x, y) + 1)) / comb(
        n, y
    )


@lru_cache(maxsize=8192)
def binomial(gain, loss):
    return sum(comb(gain + loss, i) for i in range(loss + 1)) / 2 ** (gain + loss)


def proposal(z, grid, u, v):
    # Orient each event using the two pilot counts. Solve the line through
    # those counts at X=0 and X=1, then test positive association directly.
    n, mask = 64, (1 << 64) - 1
    scores = []
    for i in grid:
        a, b = u[i] & mask, v[i] & mask
        if a.bit_count() == b.bit_count():
            continue
        up = a.bit_count() < b.bit_count()
        if not up:
            a, b = mask ^ a, mask ^ b
        scores.append((i, int(up), a, b, binomial(discord(b, a), discord(a, b))))
    count = 0
    best = None
    for i, x, a, b, p in scores:
        m = a.bit_count()
        dx = b.bit_count() - m
        if m < 5 or m + dx > n - 5:
            continue
        for j, t, c, d, q in scores:
            if i == j:
                continue
            y = n - c.bit_count()
            dy = c.bit_count() - d.bit_count()
            k = discord(a, c)
            if k * n <= m * y:
                continue
            intercept = y * dx - m * dy
            if intercept > n * dx or intercept + n * dy < 0:
                continue
            count += 1
            candidate = (max(p, q, overlap(n, m, y, k)), i, j, x, 1 - t)
            if best is None or candidate < best:
                best = candidate
    need(
        count == int(z["qualified"]), "Pilot inventory " + z["window"] + "-" + z["edit"]
    )
    if count:
        need(
            tuple(int(z[k]) for k in ("x", "y", "x_event", "y_event")) == best[1:],
            "Unexpected nomination",
        )
        close(best[0], z["pilot"], 1e-14)
        return best[0]


def review(calls, other):
    z = read("nominated")
    items = {(r["window"], r["edit"], r["stage"]): r for r in read("within")}
    groups = {(r["edit"], r["stage"], int(r["group"])): r for r in read("groups")}
    need(len(z) == 742 and len(items) == 1438 and len(groups) == 1640, "Screen size")
    ranks = []
    for q in z:
        w, tag = q["window"], q["edit"]
        group = calls[w]
        grid = retained(group, 5)
        need(int(q["ordered"]) == len(grid) * (len(grid) - 1), "Pair count")
        score = proposal(q, grid, group["WT"], group[tag])
        if score is None:
            continue
        ranks.append((score, w, tag, int(q["rank"])))
        for stage in ("original", "combined"):
            r = items.pop((w, tag, stage))
            n = int(r["n"])
            length = other[w][tag][0] if tag in other[w] else 0
            need(n == (128 + length if stage == "combined" else 128), "Draw count")
            ext = stage == "combined" and length > 0

            def oriented(t, k):
                bits = part(
                    calls, other, w, t, int(r[k]), "combined" if ext else "original", n
                )
                return bits if int(r[k + "_event"]) else bits ^ ((1 << n) - 1)

            a, b, c, d = (oriented(t, k) for t in ("WT", tag) for k in ("x", "y"))
            p = []
            for k, x, y in (("w", a, b), ("t", c, d)):
                vals = (
                    n - (x | y).bit_count(),
                    discord(y, x),
                    discord(x, y),
                    (x & y).bit_count(),
                )
                need(
                    vals == tuple(int(r[k + s]) for s in ("00", "01", "10", "11")),
                    "Joint frequencies",
                )
                if k == "w":
                    p.append(overlap(n, x.bit_count(), y.bit_count(), vals[3]))
                if stage == "original" or ext:
                    for h in (0, 1):
                        ref = groups[
                            (w + "-" + tag, "extended" if ext else "original", h)
                        ]
                        stem = "orig" if k == "w" else "edit"
                        non, yes = vals[h * 2 : h * 2 + 2]
                        need(
                            int(ref[stem + "_pos"]) == yes
                            and int(ref[stem + "_n"]) == non + yes,
                            "Branch counts",
                        )
            for label, high, low in (("x", c, a), ("y", b, d)):
                pos, neg = discord(high, low), discord(low, high)
                left, right = ("up", "down") if label == "x" else ("down", "up")
                need(
                    (pos, neg)
                    == (int(r[label + "_" + left]), int(r[label + "_" + right])),
                    "Paired signs",
                )
                p.append(binomial(pos, neg))
            close(max(p), r["row_p"], 1e-85)
            close((d.bit_count() - b.bit_count()) / n, r["dy"])
            if r["within"]:
                close(float(r["within"]) + float(r["composition"]), r["dy"])
    need(
        not items and [v[-1] for v in sorted(ranks)] == list(range(1, 720)),
        "Pilot ranking",
    )


def main():
    calls, measured = inputs()
    other = packed(calls)
    contrasts(calls, measured)
    check_reserve(calls, other)
    checks_by_window(calls)
    review(calls, other)
    print(
        "Integer checks passed for 110 windows, 742 screens and all 719 chosen pairs at both depths."
    )


if __name__ == "__main__":
    main()
