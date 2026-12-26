"""Review the measured comparison and rebuild its finite conditional support offline."""

import csv
from functools import lru_cache
from math import isclose
from pathlib import Path

from footprint_atlas import resolution as test

BASE = Path(__file__).resolve().with_name("results")
RULES = {
    "peak": "Largest score",
    "balanced": "Balanced groups",
    "center": "Position only",
}


@lru_cache(maxsize=None)
def read(stem):
    with (BASE / (stem + ".csv")).open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def one(stem, **key):
    rows = [r for r in read(stem) if all(r[k] == v for k, v in key.items())]
    if len(rows) != 1:
        raise ValueError("Choose a measured human region such as 8-20")
    return rows[0]


def results():
    return {
        rule: one("human_summary", rule=rule, band="spaced", orientation="all")
        for rule in RULES
    }


def mouse(order="3"):
    return one("mouse", order=order, grid="gch", library="pooled", band="all")


def comparison(region, rule):
    key = dict(region=region, band="spaced", rule=rule)
    calls = one("human_choices", **key)
    local = one("human_local", **key)
    positions = tuple(int(calls[k]) for k in ("left", "middle", "right"))
    strata = [
        tuple(
            tuple(map(int, calls[side + "_" + tag].split("|")))
            for tag in ("ref", "alt")
        )
        for side in ("forward", "reverse")
    ]
    analysis = test.analyze(strata)
    z = analysis.distribution
    sign = int(local["direction"])
    num = tuple(sum(a[i][-1] for a in strata) for i in range(2))
    den = tuple(sum(a[i] for a in analysis.sizes) for i in range(2))
    expected = num[1] + z.mean_shift
    low = num[1] + z.start
    probabilities = {i + low: w / sum(z.weights) for i, w in enumerate(z.weights)}
    p = float(z.tail(sign)) if sign else 1.0
    if len(probabilities) != int(local["possible"]) or not isclose(
        p, float(local["p"]), rel_tol=1e-11
    ):
        raise ValueError("Results inconsistent with counts")
    return dict(
        sites=positions,
        strata=strata,
        num=num,
        den=den,
        expected=float(expected),
        p=p,
        sign=sign,
        probabilities=probabilities,
        minimum=float(z.endpoint(sign)) if sign else 1.0,
    )


def overview():
    g = mouse()
    print("CAN THESE READS DISTINGUISH A THREE-SITE CHANGE?")
    print("\nMeasured mouse fragments    66 regions, two strains")
    print(
        f" {int(g['called']):,} triples had complete reads on both versions in a library."
    )
    print(
        f" {g['variable']} still had a choice after fixing pairs and pooled pattern counts."
    )
    print(
        f" {g['allowed05']} could reach a single directional cutoff of 0.05 in either direction."
    )
    print("\nMeasured human molecules    236 regions, two natural DNA versions")
    print(" One triple per region and rule. At least 50 bases between sites.")
    print("                     Choice   Could pass   Passed    Overall p")
    for k, r in results().items():
        print(
            f" {RULES[k]:<18}{r['variable']:>7} {r['attainable']:>12} {r['passes']:>8} {float(r['p']):>12.3f}"
        )
    print("\n Choice = more than one possible count after fixing the summaries.")
    print(" Could pass = at least one of those counts reaches 0.05 / 708.")
    print(" Overall p tests whether early directions hold up across regions.")
    print("\nBetter populated groups left more choices. No rule identified a")
    print("three-site difference beyond pairs under this test.")
    print("The two experiments are separate from the simulated mouse edits.")
    print("\nInspect one region   python3 -S review.py resolution 8-20")


def show(region=None):
    if region is None:
        overview()
        return
    items = {k: comparison(region, k) for k in RULES}
    print("MEASURED HUMAN MOLECULES    " + region + "    Two natural DNA versions")
    print("Three protected calls on the same read. Site offsets are in bases.")
    print("Early reads chose the sites and direction. Counts below use other reads.")
    print("The test fixes each version's pairs and the pooled pattern counts")
    print("within each read orientation. It asks about information beyond pairs.")
    prior = {}
    for k, r in items.items():
        if r["sites"] in prior:
            print(f"\n{RULES[k]}    Same sites and counts as {prior[r['sites']]}.")
            continue
        prior[r["sites"]] = RULES[k]
        sign = {1: "more", -1: "fewer", 0: "tie"}[r["sign"]]
        print(
            f"\n{RULES[k]}    {', '.join(f'{v:+d}' for v in r['sites'])}    Early direction    {sign}"
        )
        a, b = [f"{y}/{n}" for y, n in zip(r["num"], r["den"], strict=True)]
        print(f" All three protected   Reference {a}    Alternative {b}")
        print(
            f" Expected alternative count with no extra difference    {r['expected']:.2f}"
        )
        if len(r["probabilities"]) == 1:
            print(" Only one count fits. The test cannot distinguish the versions.")
        else:
            print(" Possible alternative counts and their conditional probabilities")
            for n, p in r["probabilities"].items():
                mark = "   observed" if n == r["num"][1] else ""
                print(f" {n:>4}    {p:>12.5%}{mark}")
            if r["sign"]:
                print(
                    f" Best possible one-sided p    {r['minimum']:.5g}    Observed p    {r['p']:.5g}"
                )
            else:
                print(" Tied early score. No directional test.")
    print("\nStudy threshold   0.05 / 708. Matching choices reuse the same molecules.")
    print("A difference in raw counts can come from simpler patterns.")


if __name__ == "__main__":
    overview()
