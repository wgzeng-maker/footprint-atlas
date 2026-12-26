"""Recount the displayed evidence from the result tables without analysis dependencies."""

import csv
import gzip
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from statistics import fmean, median

ROOT = Path(__file__).resolve().parents[1]


def load(key, **kw):
    name = ROOT / key
    op = gzip.open if key.endswith(".gz") else open
    with op(name, "rt", encoding="ascii", newline="") as f:
        return [
            r for r in csv.DictReader(f) if all(r[k] == str(v) for k, v in kw.items())
        ]


def verify(test, reason):
    if not test:
        raise ValueError(reason)


def mouse():
    def panel(n):
        return load(
            "recheck/results/edits.csv.gz",
            edits=1,
            metric="within",
            selection="pilot",
            minimum=n,
        )

    def chosen(z):
        return {
            (r["edit"], r["left"], r["right"]) for r in z if r["outcome"] == "linked"
        }

    z = panel(5)
    verify(len(z) == 742 and sum(int(r["pairs"]) for r in z) == 2610262, "Archive size")
    need = {}
    for r in z:
        if r["outcome"] == "none":
            continue
        state = [r[k + "_stage"] for k in ("second", "third")]
        enough = all(state)
        sign = enough and all(
            float(r[k + "_delta"]) * float(r["pilot_delta"]) > 0
            for k in ("second", "third")
        )
        large = sign and "0" not in state
        linked = large and "1" not in state
        edited = linked and state == ["3", "3"]
        verify(linked == (r["outcome"] == "linked"), "Different repeat status")
        need[r["edit"]] = [1, enough, sign, large, linked, edited]
    print("Mouse single edits. Pilot, support, direction, size, linked, edited")
    print(*map(sum, zip(*need.values())))
    verify(list(map(sum, zip(*need.values()))) == [371, 366, 175, 57, 42, 29], "Pilot")
    h = [r for r in z if need.get(r["edit"], [0] * 6)[4]]
    regions = Counter(r["window"] for r in h)
    q = len({(r["window"], r["left"], r["right"]) for r in h})
    verify(
        (q, len(regions), regions["R04"] + regions["R01"]) == (28, 17, 23),
        "Concentration",
    )
    verify(
        [len(chosen(panel(n)) & chosen(z)) for n in (16, 32)] == [39, 14],
        "Site sensitivity",
    )
    for source in ("all", "320"):
        saved = load("recheck/results/extra_edits.csv.gz", minimum=5, source=source)
        h = [r for r in saved if need[r["edit"]][4]]
        verify(
            (
                len(h),
                sum(int(r["linked"]) for r in h),
                len({r["edit"].split("-")[0] for r in h}),
            )
            == (23, 21, 3),
            "Extra draws",
        )
    obs = load("recheck/results/reference.csv")
    active = [r for r in obs if int(r["n"]) >= 5]
    verify(
        (len(obs), len(active), len({r["window"] for r in active})) == (279, 275, 82),
        "Measured support",
    )
    verify(
        min(float(r["high"]) - float(r["low"]) for r in active) > 0.26, "Narrow window"
    )
    verify(
        median(F(int(r["both"]), int(r["rows"])) for r in active) == F(3, 5), "Coverage"
    )
    v = load("recheck/results/calibrated.csv.gz", draws=192)
    errors = {
        k: round(fmean(abs(float(r[k]) - float(r["target"])) * 100 for r in v), 2)
        for k in ("margins", "paired")
    }
    verify(errors == {"margins": 7.32, "paired": 5.71}, "Reference comparison")
    fixed = load("recheck/results/fixed_sites.csv.gz", draws=192)
    verify(
        len(fixed) == 275
        and all(r["attained_low"] == r["attained_high"] == "True" for r in fixed),
        "Missing completion",
    )
    verify(
        [round(fmean(float(r[k]) for r in fixed), 2) for k in ("low", "high")]
        == [-4.39, 4.36],
        "Fixed quota limits",
    )
    print("Measured originals, mean absolute error in points", errors)


def reporters():
    runs = sum(
        (
            load(p)
            for p in (
                "mixtures/time_libraries.csv",
                "swaps/libraries.csv",
                "swaps/timepoints.csv",
                "swaps/context.csv",
            )
        ),
        [],
    )
    verify(len(runs) == len(set(r["run"] for r in runs)) == 48, "Duplicated accession")
    verify(sum(int(r["pairs"]) for r in runs) == 23910500, "Read depth")
    verify(
        sum(int(r["bytes1"]) + int(r["bytes2"]) for r in runs) == 2520769590,
        "Download size",
    )
    z = load("swaps/results/limits.csv.gz", minute=480, view="gapped")
    verify(len(z) == 72 and min(float(r["observed"]) for r in z) > 0, "Changed block")
    print(
        "72 measured reporter comparisons. Site totals, original pairing, both pairings"
    )
    for event, check in [
        ("joint", [58, 60, 65]),
        ("within", [2, 36, 60]),
        ("reverse", [23, 47, 57]),
        ("excess", [0, 38, 66]),
    ]:
        hits = []
        for kind in ("sites", "original", "both"):
            k = kind + "_" + event
            hits.append(
                sum(float(r[k + "_low"]) > 0 or float(r[k + "_high"]) < 0 for r in z)
            )
        verify(hits == check, "Reporter bounds " + event)
        print(event, *hits)
    steps = load("swaps/results/steps.csv.gz", minute=480, view="gapped")
    verify(
        [
            sum(int(r[k + "_change_ahead"]) == 0 for r in steps)
            for k in ("slots", "near", "all")
        ]
        == [56, 45, 12],
        "Reporter ranks",
    )
    check = load("swaps/results/holdout.csv", group="dose1000")
    for v, n in [("gapped", 3), ("unique", 2)]:
        h = [r for r in check if r["view"] == v]
        verify(
            len(h) == 4
            and all(r["paired"] == "True" for r in h)
            and sum(r["sampling"] == "True" for r in h) == n,
            "Dose check",
        )
    links = load("swaps/results/edges.csv")
    verify(
        len(links) == 162
        and [
            (r["background"], r["slot"], r["target"])
            for r in links
            if r["pass_both"] == "True"
        ]
        == [("1", "9", "9")],
        "Primary links",
    )
    controlled = load(
        "swaps/results/baseline.csv.gz", series="main", baseline=0, comparison=480
    )
    verify(
        len(controlled) == 162
        and sorted(
            (r["background"], r["slot"], r["target"])
            for r in controlled
            if int(r["passed"])
        )
        == [("1", "4", "9"), ("1", "5", "7")],
        "Controlled links",
    )
    p = [
        r
        for r in load("swaps/results/resolution.csv.gz", view="gapped", sign=1, fold=2)
        if r["slot"] != r["target"]
    ]
    verify(
        len(p) == 144 and sum(float(r["upper"]) < 0.5 for r in p) == 140, "Resolution"
    )
    for k, expected in [("bridge", (624, 170)), ("same", (104, 3))]:
        a = [
            r
            for r in load(
                "reuse/results/structure.csv.gz",
                method="gapped",
                kind=k,
                minute=480,
                rep=1,
            )
            if r["target"] in ("1", "2")
        ]
        stats = tuple(sum(int(r[i]) for r in a) for i in ("count", "opposite"))
        verify(stats == expected, "Disagreement across libraries")
        print(k, "links and robust sign flips", *stats)


if __name__ == "__main__":
    mouse()
    reporters()
