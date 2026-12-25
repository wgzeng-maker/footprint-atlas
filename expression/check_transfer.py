"""Reconcile training counts and matched versus cross-dose comparisons."""

import argparse
import csv
import gzip
from itertools import product
from pathlib import Path
from statistics import mean

from activation.extract import require
from activation.tables import table

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
WIDTH = {"whole": 53, "without_promoter": 42, "promoter": 11, "spike": 46}
TARGETS = ("low_on", "low_off", "both_low", "both_high")
MODES = ("dedup", "full")
METRICS = (
    "baseline_bits",
    "baseline_auc",
    "paired_bits",
    "paired_auc",
    "gain_bits",
    "gain_auc",
)


def load(mode):
    with gzip.open(ROOT / "regions.csv.gz", "rt", encoding="ascii", newline="") as f:
        size = {
            (x["assay"], x["rep"], x["dose"], x["sort"]): int(x["complete"])
            for x in csv.DictReader(f)
            if x["mode"] == mode
        }
    rows = {}
    with (OUT / f"transfer_{mode}.csv").open(encoding="ascii", newline="") as f:
        for x in csv.DictReader(f):
            a, r, h, c = x["area"], x["rep"], x["high"], x["contrast"]
            require(
                x["mode"] == mode
                and (a, r, h, c) not in rows
                and int(x["sites"]) == WIDTH[a],
                "Unexpected split",
            )
            assay = "spike" if a == "spike" else "reporter"
            on = "2" if c in ("low_on", "both_low") else h
            off = "2" if c in ("low_off", "both_low") else h
            require((on, off) == (x["on"], x["off"]), "Dose direction")
            n = sum(
                n
                for (key, rep, dose, label), n in size.items()
                if key == assay and rep != r and dose not in ("2", h)
            )
            require(
                n == int(x["train"])
                and size[assay, r, on, "ON"] == int(x["n_on"])
                and size[assay, r, off, "OFF"] == int(x["n_off"]),
                "Library counts",
            )
            y = {k: float(x[k]) for k in METRICS}
            require(
                abs(y["baseline_bits"] - y["paired_bits"] - y["gain_bits"]) < 1e-8,
                "Loss direction",
            )
            require(
                abs(y["paired_auc"] - y["baseline_auc"] - y["gain_auc"]) < 1e-8,
                "Rank direction",
            )
            rows[a, r, h, c] = y
    require(
        rows.keys() == set(product(WIDTH, "12", "45", TARGETS)), "Incomplete transfer"
    )
    # Balanced test loss is a sum of two terms, one per held group. If
    # predictions stay fixed, the two ways to pair all four groups must agree.
    for a, r, h in product(WIDTH, "12", "45"):
        for k in ("baseline_bits", "paired_bits"):
            cross, reverse, low, high = [rows[a, r, h, c][k] for c in TARGETS]
            require(
                abs(cross + reverse - low - high) < 1e-8,
                "Fixed prediction loss identity",
            )
    return rows


def summary(mode, rows):
    out = []
    for area, c in product(WIDTH, TARGETS):
        values = [rows[area, r, h, c] for r, h in product("12", "45")]
        group = dict(mode=mode, area=area, contrast=c, tests=len(values))
        for method in ("baseline", "paired"):
            group[method + "_wins"] = sum(
                x[method + "_auc"] > 0.5 and x[method + "_bits"] < 1 for x in values
            )
        group.update({key: mean(x[key] for x in values) for key in METRICS})
        out.append(group)
    return out


def decision(summaries):
    t = {(x["mode"], x["area"]): x for x in summaries if x["contrast"] == "low_on"}
    tests = []
    for a in WIDTH:
        if a == "spike":
            continue
        for m in ("baseline", "paired"):
            beats = all(
                t[k, a][m + "_auc"] > t[k, "spike"][m + "_auc"]
                and t[k, a][m + "_bits"] < t[k, "spike"][m + "_bits"]
                for k in MODES
            )
            passed = all(t[k, a][m + "_wins"] == 4 for k in MODES)
            pair = m == "paired"
            gain = all(
                t[k, a]["gain_bits"] >= 0.005 and t[k, a]["gain_auc"] >= 0.01
                for k in MODES
            )
            tests.append(
                dict(
                    area=a,
                    model=m,
                    all_above_chance=int(passed),
                    above_control=int(beats),
                    rescue=int(passed and beats),
                    gain_threshold=int(gain) if pair else None,
                    pair_rescue=int(passed and beats and gain) if pair else None,
                )
            )
    return tests


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    r = [row for k in MODES for row in summary(k, load(k))]
    d = decision(r)
    table("transfer_summary", r, args.write, directory=OUT)
    table("transfer_decision", d, args.write, directory=OUT)
    for x in r:
        if x["contrast"] == "low_on" and x["area"] == "whole":
            print(
                f"{x['mode']:5}  low-dose On against higher-dose Off   all-pair rank {x['paired_auc']:.1%}   {x['paired_bits']:.4f} bits"
            )
    print("All 128 matched and reversed comparisons checked.")


if __name__ == "__main__":
    main()
