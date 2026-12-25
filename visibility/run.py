"""Verify the review offline. --replay recomputes every study table in a temporary folder."""

import argparse
import gzip
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory

from records_io import ROOT, INPUT, OUTPUT, check, read_csv, write_csv


def fingerprint(path):
    # Compare contents, not timestamps or platform-specific compression.
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify_files(folder, expected):
    files = {
        x.name for x in folder.iterdir() if x.is_file() and not x.name.startswith(".")
    }
    check(
        files == set(expected),
        "Unexpected files in " + str(folder) + ": " + str(files ^ set(expected)),
    )
    for name, want in expected.items():
        check(
            fingerprint(folder / name) == want,
            "Contents changed in " + str(folder / name),
        )


def manifest():
    ledger = {"inputs": {}, "results": {}}
    for line in (ROOT / "contents.sha256").read_text(encoding="utf8").splitlines():
        expected, filename = line.split()
        folder, name = filename.split("/")
        check(name not in ledger[folder], "Duplicate entry")
        ledger[folder][name] = expected
    return ledger


def claims():
    # Recompute the headline count from event-level files rather than summary fields.
    from review import one

    lost = set()
    breaks = set()
    double = set()
    for e in read_csv(OUTPUT / "ont_events.csv.gz"):
        check(e["joined"] == "1", "Unexpected long event")
        key = (e["region"], e["read"], e["separator"])
        breaks.add(key)
        if "|" in e["separator"]:
            double.add(key)
        lost.add((e["region"], int(e["edit_position"])))
    check(
        (len(breaks), len(double), 3 * len(lost)) == (13902, 401, 52905),
        "Wrong long-read counts",
    )
    summary = one("ont_summary.csv", group="all")
    check(
        [
            int(summary[k])
            for k in (
                "breaks",
                "single_mark",
                "two_marks",
                "edits",
                "any_loss",
                "hidden_edits",
            )
        ]
        == [51496, 13501, 9940, 5526528, 776532, 52905],
        "Wrong substitution totals",
    )
    links = [r for r in read_csv(OUTPUT / "selected.csv") if r["mode"] == "eligibility"]
    alerts = {
        (r["window"], r["version"], r["withheld"])
        for r in links
        if r["within_sign"] == "unresolved"
    }
    check(
        len(links) == 32
        and sum(bool(r["withheld"]) for r in links) == 6
        and alerts == {("R06", "G1299T", "1300")},
        "Wrong prediction warnings",
    )
    design = list(read_csv(OUTPUT / "design.csv"))
    check(
        (
            len(design),
            sum(int(r["included"]) for r in design),
            sum(bool(r["gained"]) and not r["lost"] for r in design),
            sum(bool(r["lost"]) for r in design),
            sum(int(r["interrupted_rows"]) > 0 for r in design),
            sum(int(r["joined_breaks"]) > 0 for r in design),
        )
        == (735, 439, 170, 126, 75, 6),
        "Wrong ten-window design totals",
    )
    dual = one("dual_fragments.csv", subset="primary")
    check(
        [
            int(dual[k])
            for k in ("total", "exposed", "protected", "erased", "unresolved", "long70")
        ]
        == [2645, 755, 417, 29, 1, 0],
        "Wrong dual totals",
    )
    full = one("dual_comparisons.csv", subset="primary", type="loss")
    check(
        [
            int(full[k])
            for k in (
                "depth3",
                "shared",
                "native_kept",
                "union_kept",
                "native_opposite",
            )
        ]
        == [2110, 532, 505, 221, 0],
        "Wrong dual contrasts",
    )
    g = one("fragments.csv", subset="primary")
    pilot = one("pilot.csv", against="match_site_means")
    check(
        int(pilot["regions"]) == 66
        and int(pilot["positive"]) == 36
        and abs(float(pilot["gain"]) - 0.000147363) < 1e-9
        and float(pilot["lower"]) < 0 < float(pilot["upper"]),
        "Wrong natural allele results",
    )
    check(
        [
            int(g[k])
            for k in ("total", "exposed", "protected", "erased", "bracketed", "long70")
        ]
        == [2645, 474, 179, 14, 1, 0],
        "Wrong hybrid totals",
    )
    h = one("comparisons.csv", subset="primary", type="loss")
    check(
        [
            int(h[k])
            for k in (
                "depth3",
                "shared",
                "native_kept",
                "union_kept",
                "native_opposite",
            )
        ]
        == [420, 125, 111, 15, 0],
        "Wrong contrast totals",
    )


def replay(target):
    import baseline
    import comparisons
    import design
    import expanded
    import context_counts
    import intervals
    import long_reads
    import pilot
    import predictions
    from records_io import load

    data = load()
    print("Hybrid fragments and all comparable pairs ...", flush=True)
    narrow = intervals.analyze(data, target)
    comparisons.analyze(data, target)
    dual = load(rule="dual")
    pilot.analyze(dual, target)
    full = intervals.analyze(dual, target, expanded=True)
    expanded.analyze(data, dual, target, narrow, full)
    context_counts.describe(dual, full, target)
    comparisons.analyze(dual, target, expanded=True)
    print("Mouse reference windows and possible single substitutions ...", flush=True)
    long_reads.analyze(target)
    design.analyze(target)
    print(
        "Sequence contexts, archived predictions and measured baselines ...", flush=True
    )
    predictions.analyze(target)
    baseline.analyze(target)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--replay",
        action="store_true",
        help="Compare recalculated results to the full release",
    )
    p.add_argument(
        "--crosscheck",
        action="store_true",
        help="Independently count the observed breaks using only Python",
    )
    p.add_argument(
        "--fasta",
        type=Path,
        help="Rebuild and check the ONT context table from the published demo.fa",
    )
    p.add_argument(
        "--staging",
        type=Path,
        help="Check reconstruction from the mapped mouse files described in DATA.md",
    )
    args = p.parse_args()
    ledger = manifest()
    verify_files(INPUT, ledger["inputs"])
    verify_files(OUTPUT, ledger["results"])
    claims()
    print(
        f"Verified {len(ledger['inputs'])} inputs, {len(ledger['results'])} results and the review counts.",
        flush=True,
    )
    if args.crosscheck:
        from crosscheck import hybrid, long_reference, combined
        from design import recount

        hybrid()
        combined()
        recount()
        sizes = long_reference()
        check(sizes[2] == 9940, "Unexpected two-mark total")
        print("Independent counts agree on both panels.", flush=True)
    with TemporaryDirectory() as tmp:
        dest = Path(tmp)
        if args.fasta:
            from long_reads import get_sequences

            write_csv(
                dest / "contexts.csv.gz",
                "group region context",
                get_sequences(args.fasta),
            )
            check(
                fingerprint(dest / "contexts.csv.gz")
                == ledger["inputs"]["contexts.csv.gz"],
                "Sequence source mismatch",
            )
            print("Sequence contexts reproduced.", flush=True)
        if args.staging:
            from recover import recover

            recover(args.staging, dest / "rebuilt")
            for file in (
                "sites.csv.gz",
                "fragments.csv.gz",
                "dual_sites.csv.gz",
                "dual_fragments.csv.gz",
            ):
                check(
                    fingerprint(dest / "rebuilt" / file) == ledger["inputs"][file],
                    "Mapped fragment mismatch",
                )
            print("Both hybrid input tables reproduced.", flush=True)
        if args.replay:
            replay(dest / "results")
            verify_files(dest / "results", ledger["results"])
            print("All regenerated tables match the release.", flush=True)


if __name__ == "__main__":
    main()
