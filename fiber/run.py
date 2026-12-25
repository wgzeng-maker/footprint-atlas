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


def verify():
    sys.path.append(str(HERE.parent / "replication"))
    check(LEDGER.read_text() == inventory(), "Changed or missing aggregate")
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
    for stage in ("", "holdout_"):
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
        compare([triage.rank(data)[0]], read(stage + "ranking"))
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
