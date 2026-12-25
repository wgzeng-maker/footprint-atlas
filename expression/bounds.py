"""Adversarial missing-row bounds for held ranks and standardized contrasts.

All quantities here are finite-sample. The ranking functions stay fixed.
The mark-count comparison allows its common weights to change when missing
rows return. See METHODS.md for the two different arguments.
"""

import argparse
import csv
from pathlib import Path
from itertools import product

from activation.extract import require
from activation.tables import table

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"


def score_bounds(gain, a, b):
    """Worst-case range for a difference of AUROCs, fixed scoring rules."""
    require(0 <= a < 1 and 0 <= b < 1 and abs(gain) <= 1, "Invalid AUC input")
    kept = (1 - a) * (1 - b)
    return kept * gain - (1 - kept), kept * gain + (1 - kept)


def radius(width, overlap, missing, on, off):
    """Bound the change of an On minus Off mean under overlap weighting."""
    require(
        0 < overlap <= 1 and all(0 <= f < 1 for f in missing.values()),
        "Invalid overlap or missing fraction",
    )
    require(width > 0 and on != off, "Invalid contrast")
    # The positive and negative parts of the unnormalized weight change
    # each have total mass bounded by the sum of missing fractions.
    tv = min(1, sum(missing.values()) / overlap)
    retained = (1 - max(missing.values())) * overlap
    within = (missing[on] + missing[off]) / retained
    return width * (2 * tv + within)


def read(path):
    with path.open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def analysis():
    data = []
    for mode in ("dedup", "full"):

        def key(x):
            return x["rep"], x["dose"], x["sort"]

        def select(records):
            return [
                r for r in records if r["mode"] == mode and r["assay"] == "reporter"
            ]

        total = {key(x): int(x["rows"]) for x in select(read(ROOT / "manifest.csv"))}
        contrasts = select(read(OUT / "regions.csv"))
        std = {key(r): r for r in select(read(OUT / "standardized.csv"))}
        auc = {
            (r["rep"], r["dose"]): r
            for r in select(read(OUT / f"all_pairs_{mode}.csv"))
        }
        missing = {}
        for r in contrasts:
            for tag in ("on", "off"):
                k = r["rep"], r[tag], tag.upper()
                absent = 1 - int(r[tag + "_rows"]) / total[k]
                require(
                    missing.setdefault(k, absent) == absent, "Inconsistent denominators"
                )
        require(
            total.keys()
            == missing.keys()
            == std.keys()
            == set(product("12", "2345", ("ON", "OFF"))),
            "Missing library",
        )
        for r in contrasts:
            a, b = [(r["rep"], r[g], g.upper()) for g in ("on", "off")]
            # Conservative outward rounding for values read from ten-place tables.
            margin = 1e-9
            risk = radius(13, float(std[a]["overlap"]) - margin, missing, a, b)
            local = radius(
                13, float(r["overlap"]) - margin, {k: missing[k] for k in (a, b)}, a, b
            )
            common_delta = float(std[a]["between"]) - float(std[b]["between"])
            own = float(r["matched_delta"])
            lo = hi = None
            if r["on"] == r["off"]:
                gain = float(auc[r["rep"], r["on"]]["gain_auc"])
                lo, hi = score_bounds(gain, missing[a], missing[b])
                lo -= margin
                hi += margin
            data.append(
                dict(
                    mode=mode,
                    rep=r["rep"],
                    on=r["on"],
                    off=r["off"],
                    missing_on=missing[a],
                    missing_off=missing[b],
                    local_low=own - local - margin,
                    local_high=own + local + margin,
                    common_low=common_delta - risk - margin,
                    common_high=common_delta + risk + margin,
                    auc_gain_low=lo,
                    auc_gain_high=hi,
                )
            )
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = analysis()
    table("bounds", rows, args.write, directory=OUT)
    pos = [r for r in rows if r["on"] == r["off"]]
    neg = [r for r in rows if r["on"] != r["off"]]
    low = min(r["common_low"] for r in pos)
    high = max(r["common_high"] for r in neg)
    minimum = min(r["auc_gain_low"] for r in pos)
    print(
        f"Common-weight mark difference, lowest same-dose lower bound {low:+.3f}, highest cross-dose upper bound {high:+.3f}."
    )
    print(
        f"Smallest lower bound on the fixed all-pair ranking gain {100 * minimum:+.3f} points."
    )


if __name__ == "__main__":
    main()
