"""Audit public aggregates offline. No model or read downloads are made here."""

import argparse
import csv
from fractions import Fraction
from hashlib import sha256
from math import comb, isclose
from pathlib import Path
from statistics import mean
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "results"
LEDGER = HERE / "contents.sha256"


def check(expression, message):
    if not expression:
        raise ValueError(message)


def inventory():
    return "".join(
        f"{sha256(x.read_bytes()).hexdigest()}  results/{x.name}\n"
        for x in sorted(DATA.glob("*.csv"))
    )


def read(name, d=DATA):
    with (d / (name + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def close(actual, expected, label):
    check(
        isclose(float(actual), float(expected), rel_tol=2e-8, abs_tol=2e-10),
        "Mismatch in " + label,
    )


def exact_p(row):
    """Independent factorial-law check of each reported extreme example."""
    from verify_pairs import law

    cells = list(map(int, row["cell_counts"].split("|")))
    if row["level"] == "site":
        a, b, c, d = cells
        z = b + d
        counts = {
            k: comb(c + d, k) * comb(a + b, z - k)
            for k in range(max(0, z - a - b), min(c + d, z) + 1)
        }
        obs = d
    else:
        obs, counts = law([tuple(cells[:4]), tuple(cells[4:])], True)
    low = sum(h for i, h in counts.items() if i <= obs)
    high = sum(h for i, h in counts.items() if i >= obs)
    return min(Fraction(1), Fraction(2 * min(low, high), sum(counts.values())))


def check_regional(expected):
    names = ("smfnet", "distance", "amount", "shape")
    masks = {
        r["region"]: int(r["sites"])
        for r in read("specificity_regions") + read("holdout_regions")
    }
    seen = set()
    regions = read("regional")
    blocks = read("blocks")
    check(len(blocks) == 16 * len(expected), "Extra or missing blocks")
    for r in regions:
        key, test = r["region"], r["method"]
        check((key, test) not in seen, "Duplicate region statistic")
        seen.add((key, test))
        if test == "smfnet":
            group = [x for x in blocks if x["region"] == key]
            check(
                [int(x["start"]) for x in group] == list(range(-512, 512, 64)),
                "Interval coverage",
            )
            for x in group:
                check(
                    int(x["stop"]) - int(x["start"]) == 64
                    and 0
                    <= int(x["complete"])
                    <= int(x["targets"])
                    <= int(x["shared"])
                    <= 64,
                    "Position counts",
                )
            for k in ("targets", "complete"):
                check(int(r[k]) == sum(int(x[k]) for x in group), "Block total")
            check(int(r["complete"]) == masks[key], "Measurement mask differs")
            if r["status"] != "unresolved":
                close(
                    sum(float(x["contribution"] or 0) for x in group),
                    r["observed"],
                    "Spatial contrast",
                )
        if r["status"] == "unresolved":
            check(not r["p"], "Unavailable test assigned probability")
            continue
        check(
            int(r["draws"]) == 199999 and int(r["min_stratum"]) >= 5,
            "Randomization scope",
        )
        q = (int(r["extreme"]) + 1) / (int(r["draws"]) + 1)
        close(r["p"], q, "Randomization probability")
        close(r["adjusted"], min(1, q * len(regions)), "Family correction")
        check(
            r["status"] == ("flag" if q * len(regions) <= 0.05 else "inconclusive"),
            "Regional decision changed",
        )
        if test == "shape":
            check(
                abs(float(r["expected"]) - float(r["sampled"]))
                <= 7 * float(r["mc_se"]) + 1e-12,
                "Null expectation changed",
            )
        else:
            close(
                (float(r["forward"]) + float(r["reverse"])) / 2,
                r["observed"],
                "Strand mean",
            )
    check(seen == {(k, t) for k in expected for t in names}, "Incomplete region tests")


def check_precision():
    from precision import bound, CUT, REPEATS, FAMILY

    first = {(r["region"], r["method"]): r for r in read("regional")}
    selected = {
        key for (key, _), r in first.items() if r["p"] and float(r["p"]) <= 2 * CUT
    }
    checks = read("precision")
    check(
        len(checks) == 12
        and {(r["region"], r["method"]) for r in checks}
        == {(k, test) for k, test in first if k in selected},
        "Changed numerical audit",
    )
    for r in checks:
        k = int(r["extreme"])
        check(int(r["draws"]) == REPEATS, "Wrong precision")
        close(
            r["initial_p"],
            first[r["region"], r["method"]]["p"],
            "Original regional estimate",
        )
        p = (k + 1) / (REPEATS + 1)
        close(r["p"], p, "Fresh Monte Carlo estimate")
        close(r["adjusted"], min(1.0, FAMILY * p), "Adjusted estimate")
        a, b = bound(k, REPEATS)
        close(r["low"], a, "Numerical lower bound")
        close(r["high"], b, "Numerical upper bound")
        check(
            r["precision"]
            == ("below" if b < CUT else "above" if a > CUT else "uncertain"),
            "Cutoff assessment",
        )


def check_patterns(regions):
    def key(r):
        return r["region"], int(r["radius"]), int(r["threshold"])

    cases = read("patterns")
    keys = {key(r) for r in cases}
    check(
        len(cases) == len(keys)
        and keys
        == {(k, a, b) for k in regions for a in [64, 128, 192] for b in [35, 50, 65]},
        "Annotation grid",
    )
    meta = {r["region"]: r for r in read("regional") if r["method"] == "smfnet"}
    groups = {}
    for r in read("states"):
        check(key(r) in keys, "Unknown grouping")
        groups.setdefault(key(r), []).append(r)
    for p in cases:
        sizes = [int(p["n_" + t]) for t in ("ref", "alt")]
        full = meta[p["region"]]
        check(sum(sizes) == int(full["reads"]), "Read totals differ")
        check(
            sum(int(p[f]) for f in ("left", "right", "outer_left", "outer_right"))
            == int(full["complete"]),
            "Lost sites",
        )
        check(
            sum(int(p[f]) for f in ("left_targets", "right_targets", "outer_targets"))
            == int(full["targets"]),
            "Target totals",
        )
        usable = (
            min(int(p[f]) for f in ("left", "right", "outer_left", "outer_right")) >= 5
        )
        check(p["status"] == ("usable" if usable else "unresolved"), "Support rule")
        if not usable:
            check(key(p) not in groups, "State guessed from missing information")
            continue
        group = groups[key(p)]
        check([r["state"] for r in group] == ["LL", "LH", "HL", "HH"], "State list")
        for t, n in zip(("ref", "alt"), sizes):
            check(sum(int(r[t]) for r in group) == n, "Molecule total")
            for r in group:
                close(int(r[t]) / n, r["p_" + t], "State frequency")
                check((int(r[t]) >= 5) == bool(r["sd_" + t]), "Sparse dispersion")
                check(
                    (int(r[t]) >= 5) == bool(r["outer_" + t]), "Sparse cell disclosure"
                )
        common = within = 0.0
        for r in group:
            a, b = float(r["p_ref"]), float(r["p_alt"])
            close(a - b, r["delta"], "State change")
            s = min(a, b) if min(int(r["ref"]), int(r["alt"])) >= 5 else 0.0
            close(r["shared_mass"], s, "Matching weight")
            common += s
            if s:
                within += s * (float(r["outer_ref"]) - float(r["outer_alt"]))
        close(common, p["common"], "Supported common mass")
        close(within, p["within"], "Within-label component")
        close(
            float(p["outer_ref"]) - float(p["outer_alt"]),
            p["difference"],
            "Distant protection",
        )
        close(within + float(p["remaining"]), p["difference"], "Decomposition")


def verify():
    sys.path.append(str(HERE.parent / "replication"))
    check(LEDGER.read_text() == inventory(), "Changed or missing aggregate")
    target_rows = read("targets")
    groups = {r["opportunity"]: r for r in target_rows}
    for label, n in (("neither", 4), ("one", 74), ("both", 5)):
        r = groups[label]
        check(int(r["regions"]) == int(r["used"]) == n, "Opportunity accounting")
        if n < 5:
            check(
                r["decision"] == "insufficient" and not r["mean"] and not r["p"],
                "Small group policy",
            )
            continue
        p = (1 + int(r["extreme"])) / (1 + int(r["draws"]))
        close(p, r["p"], "Opportunity shuffle")
        close(min(1, 3 * p), r["adjusted"], "Opportunity correction")
        agrees = p < 0.05 / 3 and float(r["omit_low"]) > 0
        check(
            r["decision"] == ("agreement" if agrees else "unclear"),
            "Opportunity threshold",
        )
    difference = groups["neither_minus_any"]
    check(
        (difference["left"], difference["right"], difference["decision"])
        == ("4", "79", "insufficient"),
        "Unsupported comparison",
    )
    coverage = read("coverage")
    test = [r for r in coverage if r["split"] == "test"]
    extension = read("holdout_coverage")
    for r in coverage + extension:
        check(
            (r["pass"] == "1")
            == (int(r["smaller_group"]) >= 20 and float(r["min_agreement"]) >= 0.95),
            "Coverage rule",
        )
        check(
            int(r["calls"]) <= int(r["targets"]) * int(r["matched"]), "Too many calls"
        )
    kept = {r["region"]: r for r in test if r["pass"] == "1"}
    check(
        (
            len(coverage),
            len(test),
            len(kept),
            sum(int(x["matched"]) for x in kept.values()),
        )
        == (52, 48, 44, 5274),
        "Wrong panel",
    )
    for name in (
        "permutations",
        "ranking_regions",
        "local",
        "test_regions",
        "stability_regions",
        "scales_regions",
    ):
        check(
            {r["region"] for r in read(name)} == set(kept),
            "Missing or excluded region in " + name,
        )
    primary = [r for r in read("test_regions") if r["setting"] == "primary"]
    check(len(primary) == len(kept), "Wrong number of test scores")
    for r in primary:
        n = int(kept[r["region"]]["matched"])
        small = int(kept[r["region"]]["smaller_group"])
        check(int(r["pairs"]) == small // 2 + (n - small) // 2, "Wrong number of pairs")
        close(
            r["matched_shared"],
            float(r["matched_distance"]) - float(r["shared_distance"]),
            "paired contrast",
        )
    for summary in read("test"):
        name = summary["contrast"]
        data = [
            float(r[name])
            for r in read("test_regions")
            if r["setting"] == summary["setting"]
        ]
        close(summary["mean"], mean(data), name)
    panel, site, pair = read("observed")
    close(
        panel["observed"],
        mean(float(r["score"]) for r in read("permutations")),
        "panel score",
    )
    for r in [site, pair]:
        group = [x for x in read("local") if x["level"] == r["level"]]
        check(
            int(r["tests"]) == sum(int(x["eligible"]) for x in group),
            "Wrong local family",
        )
        for k in ["passed", "feasible"]:
            check(int(r[k]) == sum(int(x[k]) for x in group), "Wrong decision count")
        close(r["p"], min(float(x["minimum"]) for x in group), "minimum p")
        cutoff = Fraction(1, 60 * int(r["tests"]))
        check(
            isclose(float(r["threshold"]), float(cutoff), rel_tol=1e-10),
            "Wrong local cutoff",
        )
        for x in read("local_examples"):
            if x["level"] == r["level"]:
                p = exact_p(x)
                check(
                    isclose(float(p), float(x["p"]), rel_tol=1e-10),
                    "Incorrect example p",
                )
                check((p <= cutoff) == bool(int(x["passed"])), "Wrong local decision")
    close(
        next(
            r
            for r in read("stability")
            if r["setting"] == "primary" and r["measure"] == "total"
        )["observed"],
        panel["observed"],
        "panel statistic",
    )
    for r in read("stability_regions"):
        for prefix in ("", "cross_"):
            close(
                float(r[prefix + "amount"]) + float(r[prefix + "location"]),
                r[prefix + "total"],
                "profile components",
            )
    for r in read("scales_regions"):
        close(float(r["raw"]) - float(r["sampling"]), r["measured"], "noise correction")
        close(
            2 * float(r["alignment"]) - float(r["predicted"]),
            r["gain"],
            "projection gain",
        )
    chosen = read("ranking_regions")
    check(
        [r["region"] for r in chosen]
        == [
            r["region"]
            for r in sorted(chosen, key=lambda x: (-float(x["predicted"]), x["region"]))
        ],
        "Ranking",
    )
    a = mean(float(r["corrected"]) for r in chosen[:11])
    b = mean(float(r["corrected"]) for r in chosen[11:])
    close(read("ranking")[0]["difference"], a - b, "top-quarter check")
    spec = {r["region"]: r for r in read("specificity_regions")}
    check(set(spec) == set(kept), "Missing profile check")
    for r in primary:
        actual = spec[r["region"]]
        close(actual["log_gain"], r["site_gain"], "explicit read-pair comparison")
        close(actual["log_vs_constant"], r["site_vs_constant"], "constant shift check")
    for r in read("specificity"):
        if r["setting"] == "all":
            close(
                mean(float(x[r["metric"]]) for x in spec.values()),
                r["mean"],
                "profile comparison",
            )
    extra = {r["region"] for r in extension if r["pass"] == "1"}
    selected = {r["region"] for r in extension}
    check(
        len(extension) == len(selected) == 42
        and len(extra) == 39
        and not selected.intersection({r["region"] for r in coverage}),
        "Holdout selection",
    )
    for name in ("holdout_scales_regions", "holdout_ranking_regions"):
        check({r["region"] for r in read(name)} == extra, "Missing region in " + name)
    ho = read("holdout_regions")
    check(
        len(ho) == len(extra) and {r["region"] for r in ho} == extra,
        "Holdout membership",
    )
    for r in list(spec.values()) + ho:
        for prefix in ("", "far_"):
            acc = float(r[prefix + "accuracy"])
            fixed = float(r[prefix + "constant_accuracy"])
            check(0 <= acc <= 1 and 0 <= fixed <= 1, "Accuracy outside range")
            close(acc - fixed, r[prefix + "accuracy_gain"], "Accuracy contrast")
    (result,) = [r for r in read("holdout") if r["decision"] != "descriptive"]
    check(
        result["contrast"] == "far_log_vs_constant" and result["setting"] == "all",
        "Changed the primary endpoint",
    )
    col = [float(r["far_log_vs_constant"]) for r in ho]
    close(result["mean"], mean(col), "Holdout mean")
    check(
        int(result["regions"]) == len(col)
        and int(result["positive"]) == sum(x > 0 for x in col),
        "Wrong holdout counts",
    )
    worst = (sum(col) - max(col)) / (len(col) - 1)
    close(result["omit_low"], worst, "Holdout stability")
    close(result["omit_high"], (sum(col) - min(col)) / (len(col) - 1), "Holdout high")
    check(
        result["decision"]
        == (
            "held_up"
            if float(result["lower"]) > 0 and worst > 0
            else "worse"
            if float(result["upper"]) < 0
            else "unclear"
        ),
        "Holdout decision",
    )
    check_regional(set(kept) | extra)
    check_patterns(set(kept) | extra)
    print(
        "Verified the human panel, published tables, extreme examples and mean contrasts."
    )


def compare(got, want, rel=2e-8, absolute=2e-10):
    check(len(want) == len(got), "Wrong table length")
    for r, s in zip(got, want, strict=True):
        check(r.keys() == s.keys(), "Unexpected header")
        for k, value in s.items():
            if str(r[k]) == str(value):
                continue
            check(
                ("." in str(value) or "e-" in str(value))
                and isclose(float(r[k]), float(value), rel_tol=rel, abs_tol=absolute),
                f"Different result in {k}",
            )


def recalc():
    check_precision()
    import compression
    import pool
    import matched

    folds = read("compression_folds")
    compare(compression.summarize(folds), read("compression"))
    second = read("pool_folds")
    compare(pool.aggregate(second), read("pool"))
    compare(matched.summaries(read("matched_regions")), read("matched"))
    baseline = {(r["region"], r["version"], r["test_strand"]): r for r in folds}
    check(
        len(baseline) == len(folds) == 332 and len(second) == 664,
        "Directional test folds",
    )
    for r in second:
        if r["beyond"] == "128":
            original = baseline[r["region"], r["version"], r["test_strand"]]
            for part in compression.PARTS:
                col = "baseline_" + part
                close(original[col], r[col], "Shared baseline changed")
        for m in pool.MODELS:
            close(
                float(r[m + "_shape"]) + float(r[m + "_amount"]),
                r[m + "_total"],
                "Error decomposition",
            )
    import radius

    radius_rows = read("radius")
    ids = {r["region"] for r in read("regional")}
    check(
        len(radius_rows) == 166
        and {(r["region"], r["method"]) for r in radius_rows}
        == {(k, t) for k in ids for t in ("local", "asymmetry")},
        "Distance control count",
    )
    for r in radius_rows:
        if r["precision"] == "unresolved":
            continue
        k, n = int(r["extreme"]), int(r["draws"])
        check(n == radius.N, "Wrong draw count")
        a, b = radius.bound(k, n, tests=166)
        close(a, r["low"], "Distance lower bound")
        close(b, r["high"], "Distance upper bound")
        close((k + 1) / (n + 1), r["p"], "Distance estimate")
        close(
            min(1, radius.FAMILY * (k + 1) / (n + 1)),
            r["adjusted"],
            "Distance family correction",
        )
        close(
            abs(float(r["observed"])) / float(r["sd"]),
            r["stat"],
            "Distance test statistic",
        )
        check(
            r["precision"]
            == (
                "below"
                if b < radius.CUT
                else "above"
                if a > radius.CUT
                else "uncertain"
            ),
            "Distance numerical assessment",
        )
    import benchmark
    import scales
    import triage
    import location
    import holdout

    for prefix in ("test", "development"):
        data = read(prefix + "_regions")
        for r in data:
            for k in [*benchmark.MAIN, "site_gain", "site_vs_constant", "site_kl"]:
                if r[k]:
                    r[k] = float(r[k])
        compare(benchmark.aggregate(data), read(prefix))
    for title, stage in [("initial", ""), ("new", "holdout_")]:
        group = {}
        for r in read(stage + "scales_regions"):
            for k in scales.METRICS:
                r[k] = float(r[k])
            group.setdefault(r["region"], []).append(r)
        compare(scales.summarize(list(group.values())), read(stage + "scales"))
        data = read(stage + "ranking_regions")
        for r in data:
            for k in ("predicted", "corrected"):
                r[k] = float(r[k])
        full, ranked = triage.rank(data)
        compare([full], read(stage + "ranking"))
        compare(
            [
                dict(
                    panel=title,
                    omit_rank_one=i,
                    first=ranked[0]["region"],
                    **triage.contrast(ranked[i:]),
                )
                for i in (0, 1)
            ],
            [r for r in read("remove_first") if r["panel"] == title],
        )
    data = read("holdout_regions")
    for r in data:
        for k in holdout.METRICS:
            r[k] = float(r[k])
    compare(holdout.summarize(data), read("holdout"))
    data = read("specificity_regions")
    for r in data:
        for key in r.keys() - {"region"}:
            r[key] = float(r[key])
    compare(location.summarize(data), read("specificity"))
    print("Regenerated benchmark, ranking and scale summaries from per-region tables.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reaggregate", action="store_true")
    p.add_argument(
        "--compare",
        type=Path,
        help="Compare with an externally rebuilt aggregate directory",
    )
    args = p.parse_args()
    verify()
    if args.reaggregate:
        recalc()
    if args.compare is not None:
        for x in DATA.glob("*.csv"):
            try:
                compare(
                    read(x.stem, args.compare), read(x.stem), rel=1e-5, absolute=1e-7
                )
            except ValueError as exc:
                raise ValueError(x.name + " differs on replay") from exc
        print(
            "Compared every published human table against the supplied reconstruction."
        )


if __name__ == "__main__":
    main()
