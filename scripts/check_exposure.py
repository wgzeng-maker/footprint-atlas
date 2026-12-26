"""Second implementation of the main chemical contrasts, from integer counts."""

from collections import Counter, defaultdict
import csv
from itertools import product
from statistics import fmean

from check_reporters import ROOT, check, near, read

SRC = ROOT / "exposure"
CSV = SRC / "results"
PAIRS = {
    "dose": ("dose1000", "dose4"),
    "alpha6": ("alpha_control", "alpha6"),
    "alpha25": ("alpha_control", "alpha25"),
    "flavo90": ("flavo_control", "flavo90"),
    "flavo30": ("flavo_control", "flavo30"),
    "label15": ("label15", "label3"),
    "label30": ("label30", "label3"),
}


def ints(s):
    return [int(v) for v in s.split("|")] if s else []


def raw_links():
    libs = {}
    for fname, expected, size in (
        ("libraries", 24, 9592969),
        ("extra", 6, None),
        ("sorted_libraries", 16, 6357689),
    ):
        data = read(SRC / (fname + ".csv"))
        check(len(data) == len(set(r["run"] for r in data)) == expected, fname)
        if size:
            check(sum(int(r["pairs"]) for r in data) == size, fname + " depth")
        for r in data:
            info = tuple(
                r[k] for k in ("sample", "pairs", "bytes1", "bytes2", "md5_1", "md5_2")
            )
            check(libs.setdefault(r["run"], info) == info, "Reused library mismatch")
    check(len(libs) == 44, "Duplicate raw libraries")
    anchors = read(SRC / "anchors.csv")
    check(
        len(anchors) == 216 and sum(int(r["rows"]) for r in anchors) == 1464450,
        "Supplementary calls",
    )
    for r in anchors:
        check(
            sum(ints(r["binding"])) == int(r["rows"]) >= int(r["active"]) >= 0,
            "Active counts",
        )
    return libs


def ranks():
    # C order is D, gap, motif edge, remaining outside positions.
    hist = {}
    for r in read(SRC / "histograms.csv.gz"):
        v = ints(r["counts"])
        check(
            len(v) == 8 * 14 * 15 * 20 and min(v) >= 0 and sum(v) == int(r["rows"]),
            "Histogram size",
        )
        bins = [sum(v[j : j + 300]) for j in range(0, len(v), 300)]
        down = [sum(bins[i : i + 14]) for i in range(0, len(bins), 14)]
        gap = [sum(bins[i::14]) for i in range(14)]
        marks = ints(r["marks"])
        check(
            len(marks) == 53
            and sum(marks[:7]) == sum(i * t for i, t in enumerate(down)),
            "Mark total",
        )
        hist[r["run"], r["method"], r["mode"]] = down, gap
    check(len(hist) == 192, "Missing rank inputs")
    calls = {(r["group"], r["rep"]): r["run"] for r in read(SRC / "libraries.csv")}
    pooled = defaultdict(list)
    for r in read(CSV / "paired.csv"):
        c, rep, m, mode = (r[k] for k in ("contrast", "rep", "method", "mode"))
        a, b = [calls[tag, rep] for tag in PAIRS[c]]
        check((r["left"], r["right"]) == (a, b), "Reversed contrast")
        for col, x, y in zip(
            ("down_rank", "gap_rank"), hist[a, m, mode], hist[b, m, mode], strict=True
        ):
            score = sum(t * (sum(y[:i]) + y[i] / 2) for i, t in enumerate(x)) / (
                sum(x) * sum(y)
            )
            near(score, r[col], col)
            pooled[c, m, mode, col].append(score)
    for r in read(CSV / "decision.csv"):
        key = r["contrast"], r["method"], r["mode"]
        for col in ("down_rank", "gap_rank"):
            both = pooled[(*key, col)]
            check(len(both) == 2, "Duplicate rank")
            near(fmean(both), r[col], "Replicate mean")
        if key[1:] == ("gapped", "full") and key[0] in ("dose", "alpha6", "flavo90"):
            check(int(r["passes"]) == int(key[0] != "dose"), "Screen decision")


def decode(r):
    codes, counts = map(ints, (r["codes"], r["counts"]))
    check(codes == sorted(set(codes)) and all(x > 0 for x in counts), "Patterns")
    n = sum(counts)
    check(
        n == int(r["short_complete"] if "short_complete" in r else r["kept"]),
        "Short support",
    )
    if not n:
        return None
    out = Counter()
    cells = defaultdict(Counter)
    for code, qty in zip(codes, counts, strict=True):
        check(0 <= code < 2**14, "14 bits")
        s = f"{code:014b}"
        d = s[:7].count("1")
        out["down"] += qty * d
        out["center"] += qty * s[3:6].count("1")
        for width in (3, 7):
            part = cells[width]
            x = s[7 : 7 + width]
            part[x] += qty
            part[x, "sum"] += qty * d
    y = out["down"] / (7 * n)
    # center minus the four other downstream positions
    local = out["center"] / (3 * n) - (out["down"] - out["center"]) / (4 * n)
    return n, y, local, cells


def check_panel(libs):
    rows = read(SRC / "patterns.csv.gz")
    check(len(rows) == 1624, "Raw panel size")
    profiles = {
        (r["run"], r["method"], r["background"], r["sites"]): r
        for r in read(CSV / "profiles.csv")
    }
    check(len(profiles) == 1276, "Expected panel")
    data = {}
    sizes = Counter()
    for r in rows:
        run, m, b, k = [r[key] for key in ("run", "method", "background", "sites")]
        key = run, m, b, k
        a = decode(r)
        if key not in profiles:
            if m == "gapped":
                sizes["off_panel"] += int(r["assigned"])
            continue
        profile = profiles.pop(key)
        n, d, *_ = a
        check(
            int(libs[run][1])
            >= int(r["assigned"])
            >= int(r["converted"])
            >= n
            == int(profile["rows"]),
            "Read hierarchy",
        )
        near(d, profile["down"], "Reporter average")
        if m == "gapped":
            sizes["n"] += n
            sizes["assigned"] += int(r["assigned"])
        data[profile["group"], profile["rep"], m, b, k] = a
    check(
        not profiles
        and len(data) == 1276
        and sizes == {"n": 1953015, "assigned": 2127401, "off_panel": 78},
        "Panel totals",
    )
    by = defaultdict(list)
    for r in read(CSV / "within.csv"):
        c, rep, m, b, k = (
            r[field] for field in ("contrast", "rep", "method", "background", "sites")
        )
        width = int(r["width"])
        a, z = [data[tag, rep, m, b, k] for tag in PAIRS[c]]
        shared = effect = 0
        for bits in product("01", repeat=width):
            key = "".join(bits)
            x, y = a[3][width], z[3][width]
            mass = min(x[key] / a[0], y[key] / z[0])
            if mass:
                shared += mass
                effect += mass * (x[key, "sum"] / x[key] - y[key, "sum"] / y[key]) / 7
        near(shared, r["shared"], "Within overlap")
        near(effect, r["within"], "Difference at shared patterns")
        near(a[1] - z[1] - effect, r["unmatched"], "Complement")
        if m == "gapped" and k in "5678" and width == 3:
            by[c].append(effect)
    for file, metric, idx in (("panel", "down", 1), ("local_panel", "local", 2)):
        for r in read(CSV / (file + ".csv")):
            c = r["contrast"]
            left, right = PAIRS[c]
            ns = "5678" if r["subset"] == "with7" else "568"

            def difference(rep, b, n):
                return (
                    data[left, rep, "gapped", b, n][idx]
                    - data[right, rep, "gapped", b, n][idx]
                )

            adj = [
                fmean(difference(rep, b, n) for n in ns) - difference(rep, b, "0")
                for rep, b in product("12", "012")
            ]
            near(fmean(adj), r[metric], "Control contrast")
            for i in (1, 2):
                near(
                    fmean(adj[(i - 1) * 3 : i * 3]),
                    r["rep" + str(i)],
                    "Control replicate",
                )
    for c, expected in zip(
        ("dose", "alpha6", "flavo90"), (0.0507, 0.0867, 0.0420), strict=True
    ):
        check(len(by[c]) == 24 and abs(fmean(by[c]) - expected) < 0.0001, "Within mean")


def spike():
    info = {r["run"]: r for r in read(SRC / "sorted_libraries.csv")}
    groups = {}
    for name in ("matched", "short_reads"):
        for r in read(SRC / (name + ".csv.gz")):
            if name == "matched":
                tag, rep, dose, sort = r["mode"], r["rep"], r["dose"], r["sort"]
            else:
                lib = info[r["run"]]
                tag, rep, dose, sort = (
                    r["method"],
                    lib["rep"],
                    lib["dose"],
                    r["group"].upper(),
                )
            key = tag, rep, dose, r["assay"], sort
            check(key not in groups, "Duplicated sort cell")
            groups[key] = decode(r)
    check(len(groups) == 160, "Sort cells")
    control = defaultdict(list)
    for r in read(CSV / "local_pairs.csv"):
        tag = r["method"]
        cells = [
            groups[tag, r["rep"], r["dose"], assay, side]
            for assay, side in product(("reporter", "spike"), ("ON", "OFF"))
        ]
        for col, idx in [("down", 1), ("local", 2)]:
            a, b, c, d = (x[idx] for x in cells)
            near(a - b - c + d, r[col], "Within-library spike subtraction")
            control[tag, col].append(a - b - c + d)
    for r in read(CSV / "local_sorted.csv"):
        for col in ("down", "local"):
            v = control[r["method"], col]
            check(len(v) == 8, "Missing sorted pair")
            near(fmean(v), r[col], "Across sorts")
            check(
                sum(t > 0 for t in v)
                == int(r["positive" if col == "local" else "down_positive"]),
                "Sort signs",
            )


if __name__ == "__main__":
    csv.field_size_limit(2_000_000)
    check_panel(raw_links())
    ranks()
    spike()
    print(
        "Chemical ranks, 29-design controls, shared patterns and sorted samples verified."
    )
