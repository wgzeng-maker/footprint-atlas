"""Check published counts directly from tables, and validate local documentation links."""

import csv
import gzip
import re
from collections import Counter
from itertools import combinations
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


def documents():
    linked = 0
    for base in [
        ROOT,
        ROOT / "docs",
        STUDY,
        ROOT / "support",
        ROOT / "whole",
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
    stats = measured() + [predictions(), measurement_audit()]
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    for value in stats:
        if value not in readme:
            raise ValueError(f"Missing count in project overview: {value}")
    print(
        "Verified measured counts, all edit pairs, hybrid fragments, the research log and",
        documents(),
        "local links.",
    )
