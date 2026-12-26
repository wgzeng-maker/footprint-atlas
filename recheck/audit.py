"""Independent exact check from the packed bit columns, including all winners and ties."""

from itertools import combinations, product
from fractions import Fraction as F
from pathlib import Path
from combinations.audit import decode
from patches.tables import data, require

OUT = Path(__file__).resolve().parent / "results"
MEASURES = ("joint", "within", "reverse", "excess")
MINIMUM = (5, 16, 32)
BLOCKS = {"pilot": (0, 64), "second": (64, 64), "third": (128, 64), "pooled": (64, 128)}


def columns(panel, positions, selection):
    shift, n = BLOCKS[selection]
    mask = (1 << n) - 1
    return [(v, v.bit_count()) for p in positions for v in [(panel[p] >> shift) & mask]]


def candidates(wt, alt, positions, n):
    """Compare integer products. Even exactly tied differences have no rounding."""
    tally = [[0] * 3 for _ in MEASURES]
    best = [[[0, 1, None] for _ in range(3)] for _ in MEASURES]

    def add(k, m, num, den):
        # A strict comparison in position order keeps the first maximum.
        num = abs(num)
        for z, t in enumerate(MINIMUM):
            if m < t:
                break
            tally[k][z] += 1
            a, b, _ = best[k][z]
            if num * b > a * den:
                best[k][z] = num, den, (positions[i], positions[j])

    for i, j in combinations(range(len(positions)), 2):
        (u, a), (v, b) = wt[i], wt[j]
        (w, c), (y, d) = alt[i], alt[j]
        p = (u & v).bit_count()
        q = (w & y).bit_count()
        lo, hi = max(0, a + b - n), min(a, b)
        low, high = max(0, c + d - n), min(c, d)
        if 10 * abs(q - p) >= n and 10 * max(low - hi, lo - high) < n:
            add(0, n, q - p, n)
        if (
            10 * abs(q * a - p * c) >= a * c
            and 10 * max(low * a - hi * c, lo * c - high * a) < a * c
        ):
            add(1, min(a, c), q * a - p * c, a * c)
        if (
            10 * abs(q * b - p * d) >= b * d
            and 10 * max(low * b - hi * d, lo * d - high * b) < b * d
        ):
            add(2, min(b, d), q * b - p * d, b * d)
        adjust = a * b - c * d
        if (
            10 * abs((q - p) * n + adjust) >= n * n
            and 10 * max((low - hi) * n + adjust, (lo - high) * n - adjust) < n * n
        ):
            add(3, n, (q - p) * n + adjust, n * n)
    return tally, best


def limits(panel, pair, selection, kind):
    (u, a), (v, b) = columns(panel, pair, selection)
    n = BLOCKS[selection][1]
    size = (n, a, b, n)[kind]
    if not size:
        return 0, None, None, None
    extra = F(a * b, n * n) if kind == 3 else 0
    return (
        size,
        *(
            F(v, size) - extra
            for v in ((u & v).bit_count(), max(0, a + b - n), min(a, b))
        ),
    )


def evaluate(a, b, m):
    if a[0] < m or b[0] < m:
        return ""
    lo = b[2] - a[3]
    hi = b[3] - a[2]
    if max(lo, -hi) * 10 >= 1:
        return "1"
    if max(b[2] - a[1], a[1] - b[3]) * 10 >= 1:
        return "2"
    if abs(b[1] - a[1]) * 10 >= 1:
        return "3"
    return "0"


def retain(a, b, m):
    """Exactly recount sufficiency in both orders. Swapping versions flips the sign."""
    forward, backward = evaluate(a, b, m), evaluate(b, a, m)
    return {
        ("", ""): "",
        ("0", "0"): "below",
        ("1", "1"): "sites",
        ("2", "2"): "either",
        ("2", "3"): "original",
        ("3", "2"): "alternative",
        ("3", "3"): "both",
    }[forward, backward]


def winner(record, wt, alt, pair, k, selection, m):
    values = {}
    for label in BLOCKS:
        a, b = [limits(p, pair, label, k) for p in (wt, alt)]
        depth = min(a[0], b[0])
        stage = evaluate(a, b, m)
        require(retain(a, b, m) == record[label + "_keep"], "Wrong required pairing")
        delta = b[1] - a[1] if depth else None
        require(
            int(record[label + "_n"]) == depth and record[label + "_stage"] == stage,
            "Wrong group size or stage",
        )
        change = record[label + "_delta"]
        require(
            (delta is None and not change)
            or (
                delta is not None
                and change
                and abs(F(change) - delta) <= F(1, 2 * 10**10) + F(1, 10**15)
            ),
            "Wrong measured change",
        )
        values[label] = delta, stage
    later = ["second", "third"] if selection == "pilot" else ["pilot"]
    if any(not values[z][1] for z in later):
        return "few"
    if any(values[z][0] * values[selection][0] <= 0 for z in later):
        return "direction"
    if any(values[z][1] == "0" for z in later):
        return "smaller"
    if any(values[z][1] == "1" for z in later):
        return "repeated"
    return "linked"


def main():
    rows = data(OUT / "edits.csv.gz")
    lookup = {
        (z["edit"], z["selection"], z["metric"], int(z["minimum"])): z for z in rows
    }
    require(len(lookup) == len(rows) == 18960, "Incomplete audit input")
    raw = decode()
    count = 0
    for window, panel in raw.items():
        for tag, alt in panel.items():
            if tag == "WT":
                continue
            wt = panel["WT"]
            edits = [int(z[1:-1]) for z in tag.split("+")]
            require(wt.keys() == alt.keys(), "Unmatched grids")
            positions = sorted(p for p in wt if all(abs(p - e) > 5 for e in edits))
            pairs = len(positions) * (len(positions) - 1) // 2
            count += pairs
            for selection in ("pilot", "pooled"):
                tally, best = candidates(
                    columns(wt, positions, selection),
                    columns(alt, positions, selection),
                    positions,
                    BLOCKS[selection][1],
                )
                for (k, name), (i, m) in product(
                    enumerate(MEASURES), enumerate(MINIMUM)
                ):
                    r = lookup.pop((window + "-" + tag, selection, name, m))
                    require(
                        (int(r["candidates"]), int(r["pairs"]), int(r["edits"]))
                        == (tally[k][i], pairs, len(edits)),
                        "Count mismatch",
                    )
                    pair = best[k][i][2]
                    if pair is None:
                        require(
                            not r["left"] and not r["right"] and r["outcome"] == "none",
                            "Unexpected selection",
                        )
                    else:
                        require(
                            (int(r["left"]), int(r["right"])) == pair,
                            "Selection mismatch",
                        )
                        require(
                            winner(r, wt, alt, pair, k, selection, m) == r["outcome"],
                            "Wrong check outcome",
                        )
    require(not lookup and count == 2766818, "Missing comparisons")
    print(
        f"Integer audit confirmed {count:,} pairs in each of two searches and {len(rows):,} check rows."
    )


if __name__ == "__main__":
    main()
