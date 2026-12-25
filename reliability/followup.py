"""Summarize paired estimation losses and same-region replication."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from decisions import BANDS, EST, LABELS
from project import OUT, panel
from records import FILES_BY_GROUP
from summaries import sample_stats


def losses(label):
    for name in ("up", "down", "all_joined", "any_split"):
        yield name, name, "n"
    for est in EST:
        field = est + "_n"
        yield est + "_defined", field, "n"
        for tag in ("ae", "bias", "outside"):
            yield est + "_" + tag, est + "_" + tag, field
        if est != "two_flanks" and label != "all":
            yield est + "_minus_paper", est + "_minus_paper", "n"


def distances():
    for name in ("up", "down", "width", "gain", "new", "empty"):
        yield name, name, "n"


def tabulate(group, mode, label, items, specs):
    stats = defaultdict(list)
    parts = [r["chrom"] for r in items]
    keys = set()
    for name, num, den in specs:
        stats[den].append((name, num))
        keys.update((num, den))
    rows = [{k: float(r[k]) for k in keys} for r in items]
    for den, fields in stats.items():
        for r in sample_stats(group, mode + "_" + label, den, rows, parts, fields):
            yield {"subset": label} | r | {"mode": mode}


def repeats(group, records, nregion):
    results = []
    for band in ("all", *BANDS):
        counts = Counter()
        for r in records:
            span = int(r["span"])
            actual = BANDS[int(span >= 70) + int(span >= 140)]
            if band in ("all", actual):
                counts[r["status"]] += 1
        if set(counts) - {"too_few", "undecided", "exact_only", "both", "reversed"}:
            raise AssertionError("Unrecognized outcome")
        selected = sum(counts.values())
        test = selected - counts["too_few"]
        agree = counts["exact_only"] + counts["both"]
        results.append(
            dict(
                group=group,
                band=band,
                regions=nregion,
                selected=selected,
                too_few=counts["too_few"],
                tested=test,
                majority=agree,
                exact_only=counts["exact_only"],
                both=counts["both"],
                reversed=counts["reversed"],
                undecided=counts["undecided"],
                fraction_all=agree / selected if selected else None,
                fraction_test=agree / test if test else None,
                fraction_needs_exact=counts["exact_only"] / test if test else None,
            )
        )
    return results


def review(group, out=OUT):
    def get(kind):
        return panel.read(out / (group + kind + ".csv.gz"))

    all_results = []
    errors = get("_errors")
    dist = get("_distance")
    checks = get("_repeat")
    score = get("")
    if len(set(r["region"] for r in checks)) != len(checks):
        raise AssertionError("Multiple selections per region")
    for mode in ("native", "donor", "context"):
        part = [r for r in score if r["mode"] == mode]
        target = sum(int(r["evaluated"]) for r in part)
        bands = [r for r in dist if r["mode"] == mode]
        if sum(int(r["n"]) for r in bands) != target:
            raise AssertionError("Distance totals do not match")
        totals = Counter()
        for name in BANDS:
            group_rows = [r for r in bands if r["band"] == name]
            for r in group_rows:
                totals.update({k: int(r[k]) for k in ["up", "down", "new"]})
            all_results.extend(tabulate(group, mode, name, group_rows, distances()))
        if totals["up"] + totals["down"] != sum(int(r["resolved"]) for r in part) or totals[
            "new"
        ] != sum(int(r["majority_gap"]) for r in part):
            raise AssertionError("Majority decisions changed")
        if mode == "native":
            continue
        numbers = {}
        for label in LABELS:
            group_rows = [r for r in errors if r["mode"] == mode and r["subset"] == label]
            numbers[label] = sum(int(r["n"]) for r in group_rows)
            if any(int(r["exact_mid_outside"]) for r in group_rows):
                raise AssertionError("Midpoint outside exact range")
            all_results.extend(tabulate(group, mode, label, group_rows, losses(label)))
        if (
            numbers["all"] != target
            or numbers["common"] != numbers["common_any_split"] + numbers["common_all_joined"]
        ):
            raise AssertionError("Common-set error totals do not add up")
    panel.save(out / (group + "_more_rates.csv"), all_results)
    panel.save(out / (group + "_repeats.csv"), repeats(group, checks, len(score) // 3))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--out", type=Path, default=OUT)
    review(**vars(cli.parse_args()))
