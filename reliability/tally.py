"""Summarize the thinning experiment, also checking against the first context run."""

from __future__ import annotations

import argparse
from pathlib import Path

from gaps import BREAKS, CUTOFFS, STRATA, TESTS
from project import OUT, panel
from records import FILES_BY_GROUP
from summaries import sample_stats

STATS = {
    "reference": ["claims", "padded_claims"],
    "offers": ["claims"],
    "claims": ["wrong", "hidden_split", "changed_size", "survives"],
    "evaluated": ["defined", "guaranteed_parent", "pad_miss"],
    "defined": ["miss", "reverse"],
    "guaranteed_parent": ["miss_sure", "reverse_sure"],
    "majority": ["reverse"],
}


def rate_rows(group, data):
    for mode in TESTS:
        for name in STRATA:
            records = [r for r in data if r["mode"] == mode and r["stratum"] == name]
            counts = [
                {
                    k: int(v)
                    for k, v in r.items()
                    if k not in ("region", "chrom", "mode", "stratum", "source_split", "group")
                }
                for r in records
            ]
            chrom = [r["chrom"] for r in records]
            for den, items in STATS.items():
                fields = [(k + "_of_" + den, k) for k in items]
                for r in sample_stats(
                    group, "thin_" + mode + "_" + name, den, counts, chrom, fields
                ):
                    yield r | dict(mode=mode, stratum=name)


def recurrence(group, gaps):
    total = [r for r in gaps if r["status_70"] == "joined"]
    for subset in ("all", "exact_only", "both"):
        rows = [r for r in total if subset == "all" or r["status"] == subset]
        result = {"group": group, "selection": subset, "count": len(rows)}
        for bp in BREAKS:
            result["fits_" + str(bp)] = sum(int(r["gap"]) >= bp for r in rows)
        for threshold in CUTOFFS:
            for status in ("too_few", "joined", "separate", "uncertain"):
                result[f"{status}_{threshold}"] = sum(
                    r[f"status_{threshold}"] == status for r in rows
                )
        robust = [r for r in rows if all(r[f"status_{t}"] == "joined" for t in CUTOFFS)]
        result["all_thresholds"] = len(robust)
        for bp in BREAKS:
            result["robust_and_gap_below_" + str(bp)] = sum(int(r["gap"]) < bp for r in robust)
        yield result


def review(group, out=OUT):
    def get(tag):
        return panel.read(out / (group + tag + ".csv.gz"))

    data = get("_thinned")
    baseline = {r["region"]: r for r in get("") if r["mode"] == "context"}
    mapping = dict(
        pairs="pairs",
        reference="reference",
        padded_offers="paper",
        padded_claims="sharp",
        evaluated="evaluated",
    )
    for r in data:
        if r["mode"] == "context" and r["stratum"] == "all":
            prior = baseline[r["region"]]
            for k, key in mapping.items():
                if r[k] != prior[key]:
                    raise AssertionError((r["region"], k, r[k], prior[key]))
    panel.save(out / (group + "_grid_rates.csv"), rate_rows(group, data))
    panel.save(out / (group + "_gap_totals.csv"), recurrence(group, get("_gaps")))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--out", type=Path, default=OUT)
    review(**vars(cli.parse_args()))
