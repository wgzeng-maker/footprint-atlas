"""Test transfer against simpler alternatives in both series and both mappings."""

import argparse
from pathlib import Path

from patches.tables import data, emit
from reuse import scores

OUT = Path(__file__).resolve().parent / "results"
ROLES = ("changed", "other", "promoter")
LABELS = ("series", "minute", "rep", "view", "role")
STEPS = tuple(range(1, 10))
COMPARISONS = {
    "transfer": ("independent", "unchanged", "pooled"),
    "update": ("independent", "unchanged", "average_update"),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    write = p.parse_args().write
    all_rows = [r for role in ROLES for r in data(OUT / (role + ".csv.gz"))]
    index = scores.collect(all_rows, LABELS, "background", "slot")
    estimates = list(scores.scores(index, LABELS, STEPS))
    primary = [
        r
        for r in estimates
        if r["view"] == "gapped" and r["minute"] == "480" and r["background"] == "both"
    ]
    tests = list(
        scores.evaluate(
            {
                k: v
                for k, v in index.items()
                if k[1] == "480" and k[3] in ("gapped", "relaxed")
            },
            LABELS,
            STEPS,
            COMPARISONS,
        )
    )
    emit("scores.csv.gz", estimates, write, OUT)
    emit("primary.csv", primary, write, OUT)
    emit("omit.csv", tests, write, OUT)
    emit("decision.csv", scores.combined(tests, ("role",)), write, OUT)


if __name__ == "__main__":
    main()
