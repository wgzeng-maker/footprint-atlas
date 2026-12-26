"""Apply the recorded block-eight check and retain the other replacements."""

import argparse
from itertools import product

import numpy as np

from patches.tables import data, require
from . import additional, forecast, limits, pairs, uncertainty


def read(rows):
    found = {}
    for r in rows:
        key = (
            r["group"],
            int(r["rep"]),
            r["view"],
            int(r["background"]),
            int(r["sites"]),
            int(r["slot"]),
        )
        h = np.array([[int(r["n" + a + b]) for b in "MUx"] for a in "MUx"])
        require(key not in found and h.min() >= 0 and h.sum() > 0, "Unexpected counts")
        found[key] = h
    return found


def evaluate(tables, key):
    # Each setting covers both backgrounds, both replicates, two endpoints
    # and two constructs. Sixteen two-sided intervals per setting.
    h = [np.stack([tables[(*key, k + j, k)] for k in pairs.STEPS]) for j in (-1, 0)]
    q = limits.inspect(*h)
    q.update(uncertainty.difference(*h, 0.05 / 16))
    for slot in pairs.STEPS:
        i = slot - 1
        yield dict(
            zip(("group", "rep", "view", "background"), key, strict=True),
            slot=slot,
            **{name: float(column[i]) for name, column in q.items()},
        )


def selection(rows):
    for row in rows:
        if row["slot"] != 8:
            continue
        sense = 1 if row["background"] == 1 else -1

        def test(prefix, suffix):
            return (
                row[prefix + "joint_low" + suffix] > 0
                and sense
                * row[prefix + "within_" + ("low" if sense == 1 else "high") + suffix]
                > 0
            )

        yield dict(
            group=row["group"],
            rep=row["rep"],
            view=row["view"],
            background=row["background"],
            observed=row["observed"],
            within=row["within"],
            reverse=row["reverse"],
            lo=row["both_within_low"],
            hi=row["both_within_high"],
            exposure=row["joint_sample_low"],
            sample_lo=row["within_sample_low"],
            sample_hi=row["within_sample_high"],
            point=row["observed"] > 0 and sense * row["within"] > 0,
            sites=test("sites_", ""),
            paired=test("both_", ""),
            sampling=row["joint_sample_low"] > 0
            and sense * row["within_sample_" + ("low" if sense == 1 else "high")] > 0,
        )


def results(raw):
    tables = read(raw)
    keys = product(additional.TAGS, pairs.REPS, pairs.VIEWS, pairs.BACKGROUNDS)
    rows = [r for key in keys for r in evaluate(tables, key)]
    require(len(rows) == 1296 and len(tables) == 12960, "Missing comparison")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    write = p.parse_args().write
    rows = results(data(pairs.OUT / "additional.csv.gz"))
    forecast.output("dose.csv.gz", rows, write)
    selected = list(selection(rows))
    forecast.output("holdout.csv", selected, write)
    for view in pairs.VIEWS:
        block = [r for r in selected if r["group"] == "dose1000" and r["view"] == view]
        print(
            view,
            "directions after gaps",
            sum(r["paired"] for r in block),
            "/ 4",
            "plus sampling",
            sum(r["sampling"] for r in block),
            "/ 4",
        )


if __name__ == "__main__":
    main()
