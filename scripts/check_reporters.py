"""Independent, standard-library checks on the two published reporter analyses."""

from collections import defaultdict
import csv
import gzip
import hashlib
from itertools import combinations, product
from math import isclose
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[1]
ACT = ROOT / "activation"
EXP = ROOT / "expression"


def check(condition, label):
    if not condition:
        raise ValueError(label)


def near(a, b, label):
    check(isclose(float(a), float(b), rel_tol=1e-8, abs_tol=1e-7), label)


def read(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt", encoding="ascii", newline="") as stream:
        return list(csv.DictReader(stream))


def forecasts():
    panel = {}
    for r in read(ACT / "panel.csv"):
        x = list(map(int, r["patterns"].split("|")))
        k = (r["series"], r["background"], r["sites"], r["rep"], r["minute"])
        n = int(r["sites"])
        check(
            k not in panel
            and len(x) == 2**n
            and sum(x) == int(r["molecules"])
            and min(x) >= 0,
            "Reporter counts",
        )
        panel[k] = int(r["active"]) / sum(x), x
    check(
        len(panel) == 522 and sum(sum(x) for p, x in panel.values()) == 2877186,
        "Time courses",
    )
    src = ACT / "results" / "forecasts.csv"
    check(
        hashlib.sha256(src.read_bytes()).hexdigest()
        == "f190ed340dcc1224b83dc0ff04ad047b9bfc07c1b5dedde4c0c37ad37fb455a6",
        "Predictions differ from their pre-scoring version",
    )
    keys = set(product(("main", "control"), "012", "2345678", "12"))
    errors = defaultdict(list)
    wins = defaultdict(int)
    for r in read(src):
        key = tuple(r[k] for k in ("panel", "bg", "sites", "rep"))
        keys.remove(key)
        check((r["start_min"], r["end_min"]) == ("120", "480"), "Forecast times")
        early, patterns = panel[(*key, "120")]
        target, _ = panel[(*key, "480")]
        total = sum(patterns)
        n = int(r["sites"])
        freq = [
            sum(f for j, f in enumerate(patterns) if j >> i & 1) / total
            for i in range(n)
        ]
        near(early, r["initial"], "Early state")
        near(sum(freq), r["mean_count"], "Early mean")
        excess = mean(
            (
                sum(f for k, f in enumerate(patterns) if (k >> i & 1) and (k >> j & 1))
                - total * freq[i] * freq[j]
            )
            / (total - 1)
            for i, j in combinations(range(n), 2)
        )
        near(excess, r["excess"], "Pair covariance")
        for name in list(r)[list(r).index("baseline") :]:
            errors[key[0], name].append(100 * abs(float(r[name]) - target))
        wins[key[0]] += errors[key[0], "cluster"][-1] < errors[key[0], "baseline"][-1]
    check(not keys and dict(wins) == {"main": 9, "control": 11}, "Held cases")
    for r in read(ACT / "results" / "scores.csv"):
        err = errors.pop((r["panel"], r["model"]))
        check(len(err) == 42, "Incomplete scores")
        near(mean(err), r["mae_pp"], "Absolute error")
        near(mean(x * x for x in err) ** 0.5, r["rmse_pp"], "Squared error")
    check(
        not errors
        and [r["passes"] for r in read(ACT / "results" / "decision.csv")] == ["0", "0"],
        "Forecast decision",
    )


def tables():
    raw = {}
    for r in read(EXP / "manifest.csv"):
        k = r["mode"], r["assay"], r["rep"], r["dose"], r["sort"]
        check(k not in raw and len(r["sha256"]) == 64, "Manifest")
        raw[k] = int(r["rows"])
    check(len(raw) == 64, "Expected 64 matrices")
    summary = read(EXP / "counts.csv.gz")
    check(len(summary) == 96, "Motif and promoter tables")
    for r in summary:
        k = r["mode"], r["assay"], r["rep"], r["dose"], r["sort"]
        mass = list(map(int, r["counts"].split("|")))
        n = 11 if r["region"] == "promoter" else 14
        check(
            int(r["rows"]) == raw[k]
            and len(mass) == 1 << n
            and min(mass) >= 0
            and 0 < sum(mass) == int(r["complete"]) <= raw[k],
            "Pattern histogram",
        )
    grouped = {}
    for r in read(EXP / "regions.csv.gz"):
        k = r["mode"], r["assay"], r["rep"], r["dose"], r["sort"]
        no = 27 if r["assay"] == "reporter" else 20
        v = list(map(int, r["counts"].split("|")))
        check(
            len(v) == 15 * 14 * no
            and min(v) >= 0
            and 0 < sum(v) == int(r["complete"]) <= raw[k],
            "Regional counts",
        )
        # Independent calculation of the joint total-by-edge strata.
        counts = defaultdict(int)
        sums = defaultdict(int)
        for i, f in enumerate(v):
            if f:
                ab, c = divmod(i, no)
                a, b = divmod(ab, 14)
                counts[a, a + b + c] += f
                sums[a, a + b + c] += f * b
        check(k not in grouped, "Duplicate regional matrix")
        grouped[k] = (sum(v), counts, sums)
    check(grouped.keys() == raw.keys(), "Matched libraries")
    lookup = {
        (r["mode"], r["assay"], r["rep"], r["dose"], r["sort"]): r
        for r in read(EXP / "results" / "standardized.csv")
    }
    check(lookup.keys() == raw.keys(), "Coverage per dose")
    expected = {
        ("dedup", "reporter"): (1947801, 142),
        ("full", "reporter"): (5577533, 145),
        ("dedup", "spike"): (63553, 5),
        ("full", "spike"): (278707, 5),
    }
    for ma in expected:
        libs = [k for k in raw if k[:2] == ma]
        n = sum(raw[k] for k in libs)
        check(
            (n, n - sum(grouped[k][0] for k in libs)) == expected[ma],
            "Complete support",
        )
        cells = set.intersection(*(set(grouped[k][1]) for k in libs))
        w = {c: min(grouped[k][1][c] / grouped[k][0] for k in libs) for c in cells}
        for k in libs:
            _, counts, sums = grouped[k]
            z = sum(w[c] * sums[c] / counts[c] for c in cells) / sum(w.values())
            near(z, lookup[k]["between"], "Common distribution")
            near(sum(w.values()), lookup[k]["overlap"], "Shared mass")
        rows = read(EXP / "results" / ("all_pairs_" + ma[0] + ".csv"))
        selected = [r for r in rows if r["assay"] == ma[1]]
        check(
            {(r["rep"], r["dose"]) for r in selected} == set(product("12", "2345"))
            and len(selected) == 8,
            "All held libraries",
        )
        for r in selected:
            nsites = int(r["sites"])
            check(nsites * (nsites - 1) // 2 == int(r["pairs"]), "All pairs")
            train = sum(
                grouped[k][0] for k in libs if k[2] != r["rep"] and k[3] != r["dose"]
            )
            test = sum(grouped[k][0] for k in libs if k[2:4] == (r["rep"], r["dose"]))
            check((train, test) == (int(r["train"]), int(r["test"])), "Held coverage")
            near(
                float(r["paired_auc"]) - float(r["baseline_auc"]),
                r["gain_auc"],
                "Rank gains",
            )
            near(
                float(r["baseline_bits"]) - float(r["paired_bits"]),
                r["gain_bits"],
                "Loss gains",
            )
    for mode in ("dedup", "full"):
        for rep in "12":

            def marks(d, g):
                return float(lookup[mode, "reporter", rep, d, g]["between"])

            check(
                all(marks(d, "ON") > marks(d, "OFF") for d in "2345"),
                "Within-dose direction",
            )
            check(
                all(marks("2", "ON") < marks(d, "OFF") for d in "45"),
                "Across-dose direction",
            )


def pairs():
    b = EXP / "results"
    held = read(b / "held.csv")
    for r in read(b / "summary.csv"):
        part = [
            x for x in held if all(x[k] == r[k] for k in ("mode", "region", "penalty"))
        ]
        check(len(part) == 8, "Summary cases")
        for key in (
            "gain_bits",
            "gain_auc",
            "full_bits",
            "baseline_bits",
            "baseline_auc",
            "full_auc",
        ):
            near(mean(float(x[key]) for x in part), r[key], key)
        if (
            r["mode"] == "dedup"
            and r["region"] == "motif"
            and float(r["penalty"]) == 0.001
        ):
            check(
                all(min(float(x["gain_auc"]), float(x["gain_bits"])) > 0 for x in part),
                "Motif result",
            )
            check(
                float(r["gain_bits"]) >= 0.005 and float(r["gain_auc"]) >= 0.01,
                "Motif screen",
            )
    check(read(b / "decision.csv")[0]["passes"] == "1", "Screen decision")
    edges = {
        (r["left"], r["right"]): r
        for r in read(b / "network.csv")
        if r["mode"] == "dedup"
    }
    graph = ElementTree.parse(EXP / "pairs.graphml").find("{*}graph")
    check(
        len(graph.findall("{*}node")) == 14
        and graph.get("edgedefault") == "undirected",
        "Graph nodes",
    )
    check(len(edges) == 91, "Pair inventory")
    for e in graph.findall("{*}edge"):
        key = e.get("source")[1:], e.get("target")[1:]
        r = edges.pop(key)
        values = {v.get("key"): v.text for v in e.findall("{*}data")}
        check(values == {k: r[k] for k in list(r)[3:]}, "Graph fields")
    check(not edges, "Missing graph edge")


def location():
    # The same read set must underlie all sizes of this subregion. Its
    # completeness differs slightly from the complete 53-position read set.
    sizes = {}
    positions = defaultdict(list)
    for x in read(EXP / "positions.csv.gz"):
        if x["assay"] == "reporter" and x["region"] == "promoter":
            k = x["mode"], x["rep"], x["dose"], x["sort"]
            check(x["called"] == x["rows"], "Promoter-side coverage")
            n = int(x["rows"])
            check(sizes.setdefault(k, n) == n, "Promoter-side row totals")
            positions[k].append(int(x["position"]))
    check(len(positions) == 32, "Missing region")
    grid = list(positions.values())[0]
    check(all(i == grid for i in positions.values()), "Coordinate grid")
    regions = {
        "all11": grid,
        "mapped": [p for p in grid if 136 <= p + 7 <= 195],
        "outside": [p for p in grid if p + 7 < 136 or p + 7 > 195],
        "with191": [p for p in grid if p + 7 >= 136],
        "below": [p for p in grid if p + 7 < 136],
    }
    check(regions["mapped"] == [152, 157, 183], "Mapped promoter")
    targets = set(
        product(("dedup", "full"), "12", ("22", "33", "44", "55", "24", "25"))
    )
    unseen = set(product(targets, regions))
    mapped = {}
    for r in read(EXP / "results/location.csv"):
        m, rep, a, b, name = (r[k] for k in ("mode", "rep", "on", "off", "region"))
        tag = m, rep, a + b
        unseen.remove((tag, name))
        cols = list(map(int, r["positions"].split("|")))
        check(
            cols == regions[name] and len(cols) == int(r["n"]), "Unexpected positions"
        )
        check(
            int(r["n_on"]) == sizes[m, rep, a, "ON"]
            and int(r["n_off"]) == sizes[m, rep, b, "OFF"],
            "Region rows",
        )
        if name == "mapped":
            mapped[tag] = r
    check(not unseen, "Missing region scores")
    n = len(list(combinations(regions["outside"], len(regions["mapped"]))))
    for r in read(EXP / "results/location_triples.csv"):
        tag = r["mode"], r["rep"], r["on"] + r["off"]
        targets.remove(tag)
        check(
            n == int(r["triples"]) == 56 and 0 <= int(r["better_both"]) <= n,
            "Trio counts",
        )
        for k in ("auc", "bits"):
            near(r["mapped_" + k], mapped[tag]["baseline_" + k], "Mapped predictor")
        check(
            float(r["mapped_auc"]) < float(r["outside_mean_auc"])
            and float(r["mapped_bits"]) > float(r["outside_mean_bits"]),
            "Direction in published comparison",
        )
    check(not targets, "Missing trio comparison")


if __name__ == "__main__":
    forecasts()
    tables()
    pairs()
    location()
    print(
        "Verified 84 forecasts, held libraries, dose comparisons, 91 edges and the promoter reference groups."
    )
