"""Descriptive region-based summaries, keeping pooled numerators visible."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from benchmark import FIELDS, GATES, MODES, UNKNOWN_NATIVE
from project import OUT, panel, seed
from records import DATA, FILES_BY_GROUP

RESAMPLES = 2000


def values(row):
    missing = UNKNOWN_NATIVE if row["mode"] == "native" else set()
    if {k for k, v in row.items() if v == ""} != missing:
        raise AssertionError("Unexpected missing summary")
    r = {
        k: (float(v) if "." in v or "e" in v else int(v or 0))
        for k, v in row.items()
        if k not in FIELDS and k != "mode"
    }
    r["cells"] = r["reads"] * r["pairs"]
    r["measurements"] = r["reads"] * r["sites"]
    r["rejected"] = r["paper"] - r["sharp"]
    r["no_proposal"] = r["reference"] - r["paper"] if row["mode"] != "native" else 0
    r["paper_correct"] = r["paper"] - r["paper_wrong"] if row["mode"] != "native" else 0
    r["more_than_brackets"] = r["sharp"] - r["two_flanks"]
    r["global_undefined"] = r["evaluated"] - r["global_defined"]
    if min(r.values()) < 0 or r["missed_separator"] + r["lost_double"] != r["paper_wrong"]:
        raise AssertionError("Invalid counts")
    if r["paper"] != r["joined_proposals"] + r["split_proposals"]:
        raise AssertionError("Unmatched proposals")
    return r


def specs(mode):
    yield "coverage", "observed", "measurements"
    yield "reads_ambiguous", "reads_ambiguous", "reads_offers"
    yield "more_than_brackets", "more_than_brackets", "paper"
    for k in GATES:
        yield k + "_kept", k, "paper"
        if mode != "native":
            yield k + "_error", k + "_wrong", k
    if mode != "native":
        for numerator, denom in [
            ("reference", "cells"),
            ("reads_wrong", "reads_offers"),
            ("no_proposal", "reference"),
            ("lost_double", "paper_wrong"),
            ("missed_separator", "paper_wrong"),
            ("correct_lost", "rejected"),
            ("sharp", "paper_correct"),
            ("global_miss", "global_defined"),
            ("two_miss", "evaluated"),
            ("exact_miss", "evaluated"),
            ("ref_join", "ref_double"),
        ]:
            name = numerator if numerator != "sharp" else "fraction_correct_kept"
            yield name, numerator, denom
    for k in (
        "ordered_width",
        "gap_width",
        "width",
        "positive_ordered",
        "positive_gap",
        "large_ordered",
        "large_gap",
        "gain_ordered",
        "gain_gap",
        "resolved",
        "majority_ordered",
        "majority_gap",
        "unsafe_two",
        "min_empty",
        "stable_population",
        "global_undefined",
    ):
        yield k, k, "evaluated"
    yield "extrema_outside", "extrema_outside", "global_defined"
    yield "tested", "evaluated", "pairs"


def sample_stats(group, mode, den, rows, chrom, names, rep=RESAMPLES):
    # Use the same resampled indices for all metrics with this denominator.
    ix = np.array([j for j, r in enumerate(rows) if r[den] > 0], int)
    m = len(ix)
    x = np.array([[rows[j][k] for _, k in names] for j in ix], float).reshape(m, len(names))
    y = np.array([rows[j][den] for j in ix], float)
    ids = np.asarray(chrom)[ix]
    numer = x.sum(0)
    denom = int(y.sum())
    all_chrom = np.unique(ids)
    if m:
        rate = x / y[:, None]
        mean = rate.mean(0)
        median = np.median(rate, axis=0)
        if m > 1:
            rng = np.random.default_rng(seed(f"bootstrap/{group}/{mode}/{den}"))
            # Batched IID draws of region indices. No resampling of overlapping pairs.
            totals = np.zeros((rep, len(names)))
            for first in range(0, rep, 100):
                t = min(rep - first, 100)
                draw = rng.integers(0, m, (t, m))
                weights = np.bincount(
                    (draw + m * np.arange(t)[:, None]).ravel(), minlength=t * m
                ).reshape(t, m)
                totals[first : first + t] = weights @ rate / m
            left, right = np.quantile(totals, [0.025, 0.975], axis=0)
        means = np.array([rate[ids == c].mean(0) for c in all_chrom])
        if len(all_chrom) > 1:
            loo = np.array([rate[ids != c].mean(0) for c in all_chrom])
    for q, (name, k) in enumerate(names):
        yield dict(
            group=group,
            mode=mode,
            metric=name,
            windows=m,
            numerator=k,
            denominator=den,
            total=numer[q],
            base=denom,
            pooled=numer[q] / denom if m else None,
            mean=mean[q] if m else None,
            median=median[q] if m else None,
            low=left[q] if m > 1 else None,
            high=right[q] if m > 1 else None,
            chromosomes=len(all_chrom),
            equal_chrom=means[:, q].mean() if m else None,
            loo_min=loo[:, q].min() if len(all_chrom) > 1 else None,
            loo_max=loo[:, q].max() if len(all_chrom) > 1 else None,
        )


def review(group, inputs=DATA, out=OUT):
    ledger = panel.read(inputs / (group + ".csv"))
    original = {r["region"]: r for r in ledger if r["status"] == "kept"}
    if len(original) != sum(r["status"] == "kept" for r in ledger) or len(ledger) != 900:
        raise AssertionError("Input ledger issue")
    summary = dict(
        total=len(ledger),
        status=dict(Counter(r["status"] for r in ledger)),
        source_hash=panel.sha(inputs / (group + ".bin.gz")),
        by_split=dict(Counter(r["source_split"] for r in original.values())),
        counts={
            k: sum(int(r[k]) for r in ledger)
            for k in (
                "input_rows",
                "rows",
                "shared_id",
                "duplicate_local",
                "duplicate_elsewhere",
                "discordant",
            )
        },
        omitted_kept=sum(int(r["omitted"]) for r in original.values()),
        totals={},
    )
    results = []
    records = panel.read(out / (group + ".csv.gz"))
    if len(records) != len(original) * len(MODES):
        raise AssertionError("Incorrect sample size")
    for mode in MODES:
        part = [r for r in records if r["mode"] == mode]
        if [r["region"] for r in part] != list(original):
            raise AssertionError("Scoring order changed")
        for r in part:
            meta = original[r["region"]]
            if (
                any(r[k] != meta[k] for k in FIELDS)
                or r["reads"] != meta["rows"]
                or r["sites"] != meta["eligible"]
            ):
                raise AssertionError("Wrong window")
        rows = [values(r) for r in part]
        chrom = [r["chrom"] for r in part]
        # Blanks for intrinsically unobserved targets on the native table.
        omit = UNKNOWN_NATIVE | {"no_proposal", "paper_correct"} if mode == "native" else set()
        summary["totals"][mode] = {k: sum(r[k] for r in rows) for k in rows[0] if k not in omit}
        by_denom = defaultdict(list)
        for name, num, den in specs(mode):
            by_denom[den].append((name, num))
        for den, fields in by_denom.items():
            results.extend(sample_stats(group, mode, den, rows, chrom, fields))
    panel.save(out / (group + "_rates.csv"), results)
    panel.dump(out / (group + "_totals.json"), summary)
    return results, summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--inputs", type=Path, default=DATA)
    cli.add_argument("--out", type=Path, default=OUT)
    review(**vars(cli.parse_args()))
