"""Recount published highlights from raw predictions with Python integer bit operations."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb, isclose
from pathlib import Path
from statistics import mean
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from association.terminal import read, one, inputs, recount  # noqa: E402
from footprint_atlas.association_view import FIELDS, detail  # noqa: E402


def require(cond, message):
    if not cond:
        raise ValueError(message)


def close(a, b, tol=3e-8):
    require(
        isclose(float(a), float(b), rel_tol=0, abs_tol=tol),
        f"Recount mismatch {a} vs {b}",
    )


def highlights():
    calls, measured = inputs()
    records = {r["edit"]: r for r in read("panel")}
    chosen = read("highlights")
    require(len(chosen) == 3946 and len(records) == 790, "Missing edit or highlight")
    seen = defaultdict(set)
    counts = Counter()
    leaders = {}
    for r in chosen:
        key = r["edit"]
        values = [int(r[k]) for k in FIELDS]
        left, right, rank = values[:3]
        require(
            right - left >= 50 and len(seen[key]) == 2 * (rank - 1), "Order or distance"
        )
        seen[key].update((left, right))
        require(len(seen[key]) == 2 * rank and rank <= 5, "Shared or repeated endpoint")
        require(
            values == recount(key, left, right, rank),
            "Independent recount failed at " + key,
        )
        if key.startswith("W") and "+" not in key:
            counts[detail(values)["direction"]] += 1
        if rank == 1:
            leaders[key] = values
    require(
        counts
        == {
            "both follow": 317,
            "both reverse": 216,
            "disagree": 524,
            "includes a tie": 455,
        },
        "Primary direction classes",
    )
    require(seen.keys() == records.keys(), "Unaccounted highlights")
    for key, r in records.items():
        name, tag = key.split("-", 1)
        shifts = list(map(lambda x: int(x[1:-1]), tag.split("+")))
        p = [j for j in calls[name][tag] if min(abs(j - k) for k in shifts) > 5]
        require(
            len(p) == int(r["retained"]) and comb(len(p), 2) == int(r["pairs"]),
            "Guarded pairs",
        )
        require(
            sum(j - i >= 50 for i, j in combinations(p, 2)) == int(r["in_scope"]),
            "Distance count",
        )
        require(
            len(measured[name][p[0]]) == int(r["measured_original"]), "Original count"
        )
        require(
            r["comparison"] == "computed" and int(r["supported"]) <= int(r["in_scope"]),
            "Computation flags",
        )
        close(1e4 * float(r["numerator"]) / float(r["weight"]), r["squared_points"])
    require(
        sum(int(r["pairs"]) for r in records.values()) == 2766818,
        "Complete export inventory",
    )
    print(
        f"Verified all {len(chosen):,} highlighted pairs from packed predictions and original reads."
    )
    return leaders


def ranked(leaders):
    scale = (24 * 16**4) ** 2
    by = defaultdict(list)
    for row in read("choices", role="primary"):
        raw = leaders[row["edit"]]
        require(raw[:2] == [int(row["left"]), int(row["right"])], "Pilot selection")
        pd, ph, b, h, c, k = raw[3:9]
        close(pd / ph, row["initial"], 6e-11)
        close(h * k / scale, row["weight"], 6e-11)
        close(b * c / scale, row["signal"], 6e-11)
        align = (b * k + c * h) * (1 if pd > 0 else -1)
        close(align / (2 * scale), row["aligned"], 6e-11)
        by[row["window"]].append((h * k * abs(pd / ph), align / 2, h * k))
    a, b, w = [
        sum(mean(v[k] for v in group) for group in by.values()) for k in range(3)
    ]
    result = one("leaders", role="primary")
    close(a / w, result["pilot"])
    close(b / w, result["retained"])


def score():
    groups = defaultdict(list)
    for r in read("edits"):
        groups[r["view"], r["window"]].append(r)
    keys = "signal weight sites combined original direct scaled".split()
    windows = defaultdict(list)
    for r in read("windows"):
        g = groups.pop((r["view"], r["window"]))
        for k in keys:
            close(mean(float(t[k]) for t in g), r[k])
        for k in ("positive", "pairs"):
            close(sum(int(t[k]) for t in g), r[k], 0)
        windows[r["view"]].append(r)
    require(not groups, "Missing windows")
    for r in read("outcome"):
        g = windows[r["view"]]

        def value(v):
            return float(v[r["name"]]) - float(v.get(r["against"], 0))

        def check(seq):
            return (
                10000
                * sum(value(v) for v in seq)
                / sum(float(v["weight"]) for v in seq)
            )

        close(check(g), r["squared_points"])
        close(sum(value(v) > 0 for v in g), r["wins"], 0)
        for chrom in ("chr8", "chr16"):
            sub = [v for v in g if v["chrom"] == chrom]
            if sub:
                close(check(sub), r[chrom])
        omitted = [check(g[:j] + g[j + 1 :]) for j in range(len(g))]
        close(min(omitted), r["leave_low"])
        close(max(omitted), r["leave_high"])
    require(len(windows["primary"]) == 100, "Window count")
    print("Recomputed all cross-batch forecast gains, chromosome checks and omissions.")


def matched():
    rows = read("matched_regions")
    for r in read("matched"):
        g = [
            t
            for t in rows
            if all(t[k] == r[k] for k in ("guard", "recorded", "panel"))
            and (not r["scope"].endswith("clean") or t["clean"] == "1")
            and (not r["scope"].startswith("unique") or t["unique"] == "1")
        ]
        close(len(g), r["windows"], 0)
        for k in "positions retained represented eligible pairs positive".split():
            close(sum(int(t[k]) for t in g), r[k], 0)
        for k in ["lead", "outside"]:
            close(
                1e4 * sum(float(t[k]) for t in g) / sum(float(t["weight"]) for t in g),
                r[k],
            )
        d = [float(t["lead"]) - float(t["outside"]) for t in g]
        close(sum(x > 0 for x in d), r["wins"], 0)
        close(float(r["lead"]) - float(r["outside"]), r["difference"])
    for r in read("concentration"):
        if r["view"] == "primary":
            g = read("windows", view="primary")
            test, ref = r["test"].split("_")
        else:
            panel, guard = r["view"].split("_")
            g = read(
                "matched_regions", panel=panel, guard=guard, clean="1", recorded="0"
            )
            test, ref = "lead", "outside"
        d = sorted(
            [(float(t[test]) - float(t.get(ref, 0)), float(t["weight"])) for t in g],
            reverse=True,
        )

        def ratio(v):
            return 1e4 * sum(a for a, _ in v) / sum(b for _, b in v)

        for k in (5, 10):
            close(sum(a for a, _ in d[:k]) / sum(a for a, _ in d), r["net" + str(k)])
            close(ratio(d[k:]), r["omit" + str(k)])
        drop = len(d) // 10
        close(ratio(d[drop:-drop]), r["trimmed"])
    print(
        "Verified the matched grid, weighted differences and influence of the largest windows."
    )


def costs():
    raw = read("edits", view="primary")
    size = Counter(r["window"] for r in raw)
    pilot = defaultdict(list)
    for row in read("pilot"):
        pilot[row["window"]].append(row)
    base = sum(float(t["signal"]) / size[t["window"]] for t in raw)
    for r in read("screen"):
        k = r["method"]
        if k == "uniform":
            continue
        ids = {
            min(group, key=lambda v: (-float(v[k]), v["edit"]))["edit"]
            for group in pilot.values()
        }
        require(ids == {row["edit"] for row in read("kept", method=k)}, "Top choice")
        chosen = [t for t in raw if t["edit"] in ids]
        close(
            sum(float(t["signal"]) / size[t["window"]] for t in chosen) / base,
            r["share"],
        )
        close(
            1e4
            * sum(float(t["signal"]) for t in chosen)
            / sum(float(t["weight"]) for t in chosen),
            r["squared"],
        )
    for r in read("cost"):
        close(
            int(r["initial"]) * 403 + int(r["later"]) * (100 + int(r["reviewed"])),
            r["draws"],
            0,
        )
    a = one("screen", method="sites")
    b = one("challenge", view="all", method="sites", rotation="0")
    for k in ("numerator", "weight", "share", "squared"):
        close(a[k], b[k])
    for r in read("order"):
        g = read("order_regions", budget=r["budget"], method=r["method"])
        match = {
            "W": lambda w: w.startswith("W"),
            "R": lambda w: w.startswith("R"),
            "additional": lambda w: True,
            "R02_on": lambda w: w.startswith("R") and w > "R01",
            "no_R01": lambda w: w.startswith("R") and w != "R01",
        }[r["panel"]]
        g = [t for t in g if match(t["window"])]
        close(len(g), r["windows"], 0)
        close(
            1e4 * sum(float(t["num"]) for t in g) / sum(float(t["weight"]) for t in g),
            r["squared"],
        )
        if r["panel"] in ("W", "R", "R02_on") and r["method"] != "last16":
            close(
                one(
                    "dense",
                    guard="common",
                    panel=r["panel"],
                    budget=r["budget"],
                    method=r["method"],
                )["squared"],
                r["first"],
            )
    print(
        "Rechecked selection costs, 64-draw rankings and held-out totals over 35 divisions."
    )


def main():
    ranked(highlights())
    score()
    matched()
    costs()


if __name__ == "__main__":
    main()
