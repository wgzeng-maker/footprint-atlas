"""Check published counts directly from tables, and validate local documentation links."""

import csv
import gzip
import re
from collections import Counter
from itertools import combinations
from math import isclose
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT / "reliability"


def rows(path, folder=STUDY):
    source = folder / path
    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rt", encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def check(actual, expected, name):
    if actual != expected:
        raise ValueError(f"{name}: expected {expected}, found {actual}")


def measured():
    counts = Counter()
    for group in ["active", "background"]:
        ledger = {
            r["region"]: int(r["rows"])
            for r in rows(f"inputs/{group}.csv")
            if r["status"] == "kept"
        }
        data = [
            r
            for r in rows(f"results/{group}_boundaries.csv.gz")
            if r["mode"] == "long70_min1"
        ]
        check(len(data), len(ledger), f"{group} region count")
        check({r["region"]: int(r["reads"]) for r in data}, ledger, f"{group} reads")
        counts["regions"] += len(data)
        for field in ["reads", "single", "breaks"]:
            counts[field] += sum(int(r[field]) for r in data)
    check(
        dict(counts),
        dict(regions=1799, reads=258523, single=13501, breaks=51496),
        "measured results",
    )
    (case,) = (
        r
        for r in rows("results/active_boundary_cases.csv.gz")
        if r["region"] == "chr17:33513079-33515193" and r["site"] == "755"
    )
    check((case["n"], case["pairs"]), ("14", "214"), "read and pair support at 755")
    leaders = [
        (r["region"], r["site"])
        for group in ["active", "background"]
        for r in rows(f"results/{group}_boundary_cases.csv.gz")
        if int(r["n"]) >= int(case["n"])
    ]
    check(
        leaders,
        [(case["region"], "755")],
        "unique highest read count for one break site",
    )
    return [f"{counts[k]:,}" for k in ("regions", "reads", "single", "breaks")] + [
        f"{counts['single'] / counts['breaks']:.1%}"
    ]


def edit_key(r):
    return r["window"], r["version"]


def predictions():
    # Require one and only one row for every unordered pair of positions on each saved grid.
    expected = {}
    for r in rows("inputs/candidates.csv.gz"):
        sites = list(map(int, r["positions"].split("|")))
        check(sites, sorted(set(sites)), "ordered grid")
        expected[edit_key(r)] = set(combinations(sites, 2))
    check(len(expected), 32, "selected edits")
    previous = {edit_key(r): r for r in rows("results/edit_links.csv")}
    check(set(previous), set(expected), "selected link keys")
    check(
        sum(float(r["holm_p"]) <= 0.05 for r in previous.values()), 0, "Holm rejections"
    )
    counts = Counter()
    selected = Counter()
    for r in rows("exports/links.csv.gz"):
        key = edit_key(r)
        pair = int(r["left"]), int(r["right"])
        if pair not in expected[key]:
            raise ValueError(f"Repeated or unexpected pair {key}, {pair}")
        expected[key].remove(pair)
        counts[key] += 1
        if int(r["previous_selection"]):
            selected[key] += 1
            ref = previous[key]
            check(pair, (int(ref["left"]), int(ref["right"])), "earlier pair")
    check(sum(map(len, expected.values())), 0, "omitted pairs")
    check(selected, Counter({k: 1 for k in expected}), "selected pair counts")
    check(
        counts,
        Counter({edit_key(r): int(r["pairs"]) for r in rows("exports/summary.csv")}),
        "per-edit pair counts",
    )
    check(counts.total(), 80968, "network comparisons")
    checks = list(rows("exports/checks.csv"))
    (full,) = (
        r
        for r in checks
        if edit_key(r) == ("R01", "G922T")
        and r["mode"] == "additional"
        and r["cutoff"] == "70"
    )
    check(
        tuple(int(full[k]) for k in "left right evaluation_n x nx y ny".split()),
        (882, 956, 320, 40, 43, 131, 155),
        "R01 denominators",
    )
    first = [r for r in checks if r["mode"] == "half_min1" and r["selected_ten"] == "1"]
    check(
        (len(first), sum(int(r["repeats_ten"]) for r in first)), (24, 10), "split check"
    )
    return f"{counts.total():,}"


def measurement_audit():
    """Recount the public summary from intervals rather than summing overlapping pairs."""
    results = ROOT / "visibility" / "results"
    fragments = set()
    lost = set()
    unresolved = set()
    strict = set()
    loci = set()
    for row in rows("dual_intervals.csv", results):
        if row["library"] not in {"CI", "CII"}:
            continue
        if row["primary_gap"] != "1" or row["ends"] != "PP":
            continue
        key = (row["library"], row["fragment"])
        fragments.add(key)
        if row["tight"] == "1":
            strict.add(key)
        if row["unresolved"] == "1":
            unresolved.add(key)
        if row["erased"] == "1":
            lost.add(key)
            loci.add(row["locus"])
    check((len(lost), len(fragments), len(loci)), (29, 417, 18), "hybrid fragments")
    check((len(unresolved), len(lost & unresolved)), (1, 0), "unresolved fragments")
    check((len(lost & strict), len(strict)), (24, 349), "strict fragment filter")
    check(Counter(k[0] for k in lost), Counter(CI=16, CII=13), "libraries")
    follow = list(rows("follow.csv", results))
    check(
        (len(follow), sum(int(r["still_local"]) for r in follow)), (14, 10), "recheck"
    )
    screen = list(rows("screen.csv.gz", results))
    check(
        (len(screen), sum(bool(r["eligibility"]) for r in screen)),
        (790, 65),
        "edit list",
    )
    alerts = {
        (r["window"], r["version"], r["withheld"])
        for r in rows("selected.csv", results)
        if r["mode"] == "eligibility" and r["within_sign"] == "unresolved"
    }
    check(alerts, {("R06", "G1299T", "1300")}, "site warning")
    design = list(rows("design.csv", results))
    check(
        (len(design), sum(r["included"] == "0" for r in design)),
        (735, 296),
        "selection",
    )
    scores = {}
    for row in rows("pilot_libraries.csv", results):
        scores.setdefault(row["locus"], {})[row["library"]] = float(
            row["match_site_means"]
        )
    check(len(scores), 66, "four-site pilot")
    for group in scores.values():
        check(set(group), {"CI", "CII"}, "paired libraries")
    better = sum(sum(group.values()) > 0 for group in scores.values())
    check(better, 36, "positive pilot regions")
    key = f"{len(lost)} of {len(fragments)}"
    log = (ROOT / "PROGRESS.md").read_text(encoding="utf-8")
    for item in (
        key,
        f"{len(lost & strict)} of {len(strict)}",
        "R06",
        "296 of 735",
        f"{better} of {len(scores)}",
    ):
        if item not in log:
            raise ValueError(f"Missing evidence in research log: {item}")
    return key


def matched_measurements():
    """Tie the public status to the scored groups rather than a hand-typed count."""
    mouse = ROOT / "replication" / "results"
    human = ROOT / "fiber" / "results"
    review = (ROOT / "PROGRESS.md").read_text(encoding="utf-8")
    for mode, expected in (("pairs", 245), ("pairs_totals", 262)):
        groups = [
            r
            for r in rows("beyond_groups.csv", mouse)
            if r["filter"] == "primary" and r["fixed"] == mode
        ]
        locked = sum(int(r["histograms"]) == 1 for r in groups)
        check((locked, len(groups)), (expected, 264), "four-position alternatives")
    check("245 of 264" in review, True, "compression finding in log")
    kept = [
        r
        for r in rows("coverage.csv", human)
        if r["split"] == "test" and r["pass"] == "1"
    ]
    n = sum(int(r["matched"]) for r in kept)
    check((len(kept), n), (44, 5274), "held human panel")
    check(f"{n:,}" in review, True, "human sample in log")
    levels = {r["level"]: r for r in rows("observed.csv", human)}
    for k, size in [("site", 24109), ("pair", 6733582)]:
        check(
            (int(levels[k]["tests"]), int(levels[k]["passed"])),
            (size, 0),
            "human local tests",
        )
    new = [r for r in rows("holdout_coverage.csv", human) if r["pass"] == "1"]
    fresh = sum(int(r["matched"]) for r in new)
    check((len(new), fresh), (39, 4818), "additional panel")
    check(
        len({r["region"] for r in kept + new}), 83, "distinct evaluated human regions"
    )
    check(
        sum(
            int(r["pairs"])
            for r in rows("test_regions.csv", human)
            if r["setting"] == "primary"
        ),
        2616,
        "paired masks",
    )
    test = list(rows("holdout_regions.csv", human))
    check(
        {r["region"] for r in test},
        {r["region"] for r in new},
        "additional regions in evaluation",
    )
    for key, reported in (
        ("far_accuracy", "51.16%"),
        ("far_constant_accuracy", "51.02%"),
    ):
        share = sum(float(r[key]) for r in test) / len(test)
        check(f"{share:.2%}", reported, "assignment accuracy")
    (result,) = (
        r for r in rows("holdout.csv", human) if r["decision"] != "descriptive"
    )
    check(
        (
            result["contrast"],
            result["decision"],
            sum(float(r["far_log_vs_constant"]) > 0 for r in test),
        ),
        ("far_log_vs_constant", "unclear", 17),
        "frozen forecast decision",
    )
    check(
        float(result["lower"]) < 0 < float(result["upper"]),
        True,
        "interval spanning zero",
    )
    flags = {
        (r["region"], r["method"])
        for r in rows("precision.csv", human)
        if r["precision"] == "below"
    }
    check(
        flags,
        {
            ("1-30", "smfnet"),
            ("1-30", "distance"),
            ("1-30", "shape"),
            ("3-20", "smfnet"),
        },
        "precision recheck",
    )
    states = [
        r
        for r in rows("states.csv", human)
        if r["region"] == "1-30" and r["state"] == "LH"
    ]
    check(
        (len(states), sum(float(r["delta"]) > 0 for r in states)),
        (9, 9),
        "human sensitivity grid",
    )
    (chosen,) = (r for r in states if r["radius"] == "128" and r["threshold"] == "50")
    check((chosen["ref"], chosen["alt"]), ("14", "0"), "measured LH example")
    folds = list(rows("pool_folds.csv", human))
    for name, size, wins, relative in [
        ("initial", 44, 39, "0.75%"),
        ("new", 39, 35, "0.70%"),
    ]:
        base = both = 0
        score = Counter()
        for r in folds:
            if r["panel"] != name or r["beyond"] != "128":
                continue
            base += float(r["labels_shape"])
            both += float(r["both_shape"])
            score[r["region"]] += float(r["labels_shape"]) - float(r["both_shape"])
        check(
            (len(score), sum(s > 0 for s in score.values()), f"{1 - both / base:.2%}"),
            (size, wins, relative),
            "held-out spatial errors",
        )
    check(
        sum(
            int(r["used"])
            for r in rows("matched_regions.csv", human)
            if r["subset"] == "all"
        ),
        1820,
        "informative matched pairs",
    )
    return [f"{n:,}", f"{fresh:,}"]


def full_screen():
    folder = ROOT / "variants" / "results"
    expected = {
        r["window"] + "-" + r["version"]
        for r in rows("screen.csv.gz", ROOT / "visibility" / "results")
    }
    for setting, kept, n_windows, hh in [
        ("default", 719, 105, (27, 92)),
        ("full", 781, 107, (74, 98)),
    ]:
        trial = list(rows(setting + "/edits.csv", folder))
        check({r["region"] for r in trial}, expected, "all archived edits")
        check(
            Counter(r["changes"] for r in trial),
            Counter({"1": 742, "2": 48}),
            "edits by size",
        )
        counts = Counter()
        for r in trial:
            enough = (
                min(
                    int(r["left"]),
                    int(r["right"]),
                    int(r["outer_left"]) + int(r["outer_right"]),
                )
                >= 5
            )
            check(r["status"], "usable" if enough else "unresolved", "mask support")
            if enough:
                counts[r["region"]] = 1
        check(
            (len(counts), len({r["window"] for r in trial if r["region"] in counts})),
            (kept, n_windows),
            "eligible maps",
        )
        sums = Counter()
        masks = set()
        for r in rows(setting + "/patterns.csv", folder):
            masks.add((r["region"], r["state"]))
            for side in ("ref", "alt"):
                count = int(r[side])
                sums[r["region"], side] += count
                check(float(r["p_" + side]), count / 128, "branch fraction")
                check(
                    bool(r["outer_" + side]) and bool(r["sd_" + side]),
                    count >= 5,
                    "group size threshold",
                )
            if r["region"] == "R01-G922T" and r["state"] == "HH":
                check((int(r["ref"]), int(r["alt"])), hh, "R01 group counts")
        check(
            masks,
            {(k, s) for k in counts for s in ("LL", "LH", "HL", "HH")},
            "four groups per usable edit",
        )
        check(
            sums,
            Counter({(k, v): 128 for k in counts for v in ("ref", "alt")}),
            "group totals",
        )
    extra = {
        r["guard"]: (r["ref_hh"], r["alt_hh"], r["n"])
        for r in rows("additional.csv", folder)
        if (r["region"], r["radius"], r["threshold"], r["batch"])
        == ("R01-G922T", "192", "50", "additional")
    }
    check(
        extra, {"5": ("98", "239", "320"), "-1": ("202", "242", "320")}, "later batches"
    )
    choices = [
        r for r in rows("default/choices.csv", folder) if r["target"] == "pattern"
    ]
    n = sum(int(r["choices"]) for r in choices) + len(choices)
    check(
        (len(choices), n * 192, n * 64 + len(choices) * 256),
        (105, 149952, 76864),
        "draw budget",
    )
    w = [r for r in choices if r["window"].startswith("W")]
    check(
        (len(w), sum(r["profile_choice"] == r["later_choice"] for r in w)),
        (96, 56),
        "cheap ranking",
    )
    v = [r for r in rows("shrink_windows.csv", folder) if r["guard"] == "5"]
    check(
        (
            len(v),
            sum(int(r["edits"]) for r in v),
            sum(2 * float(r["alignment"]) > float(r["early"]) for r in v),
        ),
        (94, 285, 0),
        "spatial repeatability",
    )
    (u,) = (
        r
        for r in rows("shrink.csv", folder)
        if r["guard"] == "5" and r["test"] == "combined"
    )
    check(
        (u["decision"], f"{float(u['relative']):.2%}"),
        ("unclear", "0.35%"),
        "multiplier result",
    )
    return [str(len(expected)), "719", "71"]


def transfer():
    folder = ROOT / "transfer" / "results"
    data = list(rows("regions.csv", folder))
    for side, n, count, rate, status in [
        ("active", 348, 1146, "-0.32%", "inconclusive"),
        ("background", 372, 1424, "3.86%", "supported"),
    ]:
        kept = [
            r
            for r in data
            if r["group"] == side and r["mode"] == "complete" and int(r["scored"]) > 0
        ]
        base = sum(float(r["baseline"]) for r in kept)
        loss = sum(float(r["forecast"]) for r in kept)
        check(
            (len(kept), sum(int(r["scored"]) for r in kept), f"{1 - loss / base:.2%}"),
            (n, count, rate),
            "mouse transfer",
        )
        (result,) = (
            r
            for r in rows("summary.csv", folder)
            if r["group"] == side and r["mode"] == "complete"
        )
        check(result["decision"], status, "transfer decision")
        check(
            isclose((base - loss) / n, float(result["gain"]), abs_tol=1e-10),
            True,
            "mean gain",
        )


def hidden_patterns():
    """Read the edit-level tables independently of the report and plotting code."""
    folder = ROOT / "hidden/results"
    records = list(rows("primary.csv", folder))
    log = (ROOT / "PROGRESS.md").read_text(encoding="utf-8")
    total = sum(int(r["pairs"]) for r in records)
    check((len(records), total), (790, 2766818), "all-site comparison count")
    check(f"{total:,}" in log, True, "all-site count in the research log")
    example = next(r for r in records if r["edit"] == "W13-G913T")
    for name, places in (("check_mean", 2), ("check_peak", 1)):
        check(
            f"{100 * float(example[name]):.{places}f}" in log,
            True,
            "site summary in log",
        )
    gate = list(rows("gates.csv", folder))
    flagged = {r["edit"] for r in gate if r["pair_10"] == "1"}
    kept = {r["edit"] for r in gate if r["keep_sites"] == "1"}
    check(
        (len(kept), len(flagged), flagged - kept),
        (287, 118, {"W78-G597T"}),
        "pilot selection",
    )
    deep = [
        r
        for r in rows("diagnosis.csv", folder)
        if r["part"] == "extra" and r["edit"] in flagged
    ]
    repeats = sum(int(r["reproduced"]) for r in deep)
    check((repeats, len(deep)), (22, 44), "extra draw checks")
    check(sum(int(r["hidden_pairs"]) for r in records), 0, "hidden repeats")
    graph_rows = list(rows("links.csv", ROOT / "hidden/networks"))
    check(
        (len(graph_rows), len({r["edit"] for r in graph_rows})),
        (6, 5),
        "quiet pair graphs",
    )
    return [
        f"{len(kept)}",
        f"{len(kept & flagged)} of {len(flagged)}",
        f"{repeats} of {len(deep)}",
    ]


def documents():
    linked = 0
    for base in [
        ROOT,
        ROOT / "docs",
        ROOT / "activation",
        ROOT / "expression",
        ROOT / "exposure",
        ROOT / "mixtures",
        ROOT / "pairing",
        ROOT / "association",
        ROOT / "quartets",
        ROOT / "triples",
        ROOT / "resolution",
        ROOT / "ordering",
        ROOT / "shapes",
        ROOT / "field",
        ROOT / "orthogonal",
        ROOT / "reference",
        ROOT / "footprint_atlas",
        STUDY,
        ROOT / "support",
        ROOT / "whole",
        ROOT / "replication",
        ROOT / "fiber",
        ROOT / "transfer",
        ROOT / "variants",
        ROOT / "hidden",
        ROOT / "visibility",
        ROOT / "visibility" / "staging",
    ]:
        for path in base.glob("*.md"):
            text = path.read_text(encoding="utf-8")
            for link in re.findall(r"\]\(([^\s)]+)", text):
                ref = urlsplit(link)
                if ref.scheme or ref.netloc:
                    continue
                target = (
                    (path.parent / unquote(ref.path)).resolve() if ref.path else path
                )
                if not target.is_relative_to(ROOT) or not target.exists():
                    raise ValueError(f"Broken local link in {path.name}: {link}")
                if ref.fragment and target.suffix == ".md":
                    titles = re.findall(
                        r"^#+ (.+)$", target.read_text(encoding="utf-8"), re.M
                    )
                    slugs = [
                        re.sub(r"[^\w -]", "", s.lower()).replace(" ", "-")
                        for s in titles
                    ]
                    if ref.fragment not in slugs:
                        raise ValueError(f"Unknown heading in {path.name}: {link}")
                linked += 1
    return linked


if __name__ == "__main__":
    stats = (
        measured()
        + [predictions(), measurement_audit()]
        + matched_measurements()
        + full_screen()
        + hidden_patterns()
    )
    transfer()
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    for value in stats:
        if value not in readme:
            raise ValueError(f"Missing count in project overview: {value}")
    print(
        "Verified measured counts, all edit pairs, the mouse and human studies, the log and",
        documents(),
        "local links.",
    )
