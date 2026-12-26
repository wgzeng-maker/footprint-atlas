"""Identify how strongly a small subset of neighborhoods influences aggregate effects."""

from collections import defaultdict, Counter
from statistics import mean
import argparse
import numpy as np
from activation.tables import table
from footprint_atlas.core import check
from . import design, compare, run


def primary():
    return [
        dict(
            r,
            pairs=int(r["pairs"]),
            positive=int(r["positive"]),
            **{k: float(r[k]) for k in run.KEYS},
        )
        for r in design.read(compare.OUT / "edits.csv")
        if r["view"] == "primary"
    ]


def annotations():
    rows = design.read(
        design.HERE.parent / "hidden/results/primary.csv",
        "98f863b25177dc22e32141e4259e189e806fac453746ddf523978664678fcbd0",
    )
    return {
        r["edit"]: r
        for r in rows
        if r["window"].startswith("W") and r["changes"] == "1"
    }


def roles():
    tagged = defaultdict(list)
    for r in design.load():
        for col in design.ROLES:
            if r[col]:
                tagged[r["window"] + "-" + r[col]].append(r["panel"] + "_" + col)
    labels = annotations()
    for key in labels.keys() - tagged.keys():
        tagged[key] = ["pilot"]
    check(set(labels) == set(tagged) and len(labels) == 303, "Unmatched substitution")
    check(Counter(len(v) for v in tagged.values()) == {1: 299, 2: 4}, "Multiple roles")
    return tagged


def contrast(rows, name, signal, d):
    order = np.argsort(-d, kind="stable")
    n = len(rows)
    weight = np.array([r["weight"] for r in rows])

    def score(ids):
        return float(d[ids].sum() / weight[ids].sum() * 1e4)

    positive = d[d > 0].sum()
    trim = n // 10
    stats = dict(
        view=name,
        test=signal,
        n=n,
        wins=int((d > 0).sum()),
        untrimmed=score(order),
        trim=trim,
        trimmed=score(order[trim:-trim]),
    )
    for m in (5, 10):
        huge = d[order[:m]].sum()
        stats["net" + str(m)] = float(huge / d.sum()) if d.sum() else None
        stats["positive" + str(m)] = float(huge / positive) if positive else None
        stats["omit" + str(m)] = score(order[m:])
    stats["largest"] = "|".join(rows[j]["window"] for j in order[:10])
    return stats


def concentration(rows):
    windows = list(run.by_window(rows))
    check(
        len(windows) == 100 and sum(r["edits"] for r in windows) == 303, "Window count"
    )
    for left, right in (
        ("signal", "zero"),
        ("combined", "zero"),
        ("combined", "sites"),
        ("combined", "original"),
    ):
        d = np.array([r[left] - r.get(right, 0) for r in windows])
        yield contrast(windows, "primary", left + "_" + right, d)
    matched = design.read(compare.OUT / "matched_regions.csv")
    for panel in design.PANELS.values():
        for guard in ("5", "25", "50"):
            group = [
                dict(r, weight=float(r["weight"]))
                for r in matched
                if r["panel"] == panel
                and r["clean"] == "1"
                and r["guard"] == guard
                and r["recorded"] == "0"
            ]
            d = np.array([float(r["lead"]) - float(r["outside"]) for r in group])
            yield contrast(group, panel + "_" + guard, "lead_outside", d)


def grouping(rows):
    labels = roles()
    ann = annotations()
    sets = defaultdict(list)
    for r in rows:
        key = r["edit"]
        roles_here = labels[key]
        for role in roles_here:
            sets[role].append(r)
        sets["all"].append(r)
        if "central_A" not in roles_here:
            sets["omit_central_A"].append(r)
        if "paired_A" not in roles_here:
            sets["omit_paired_A"].append(r)
        if not any(s.endswith("_A") for s in roles_here):
            sets["omit_both_A"].append(r)
        sets[
            {"0": "rule_no", "1": "rule_yes", "": "unscored"}[ann[key]["prior"]]
        ].append(r)
    for role, entries in sorted(sets.items()):
        wins = list(run.by_window(entries))
        measure = {k: mean(t[k] for t in wins) for k in run.KEYS}
        scaled = {
            k: 1e4 * measure[k] / measure["weight"] for k in run.KEYS if k != "weight"
        }
        yield dict(
            role=role,
            edits=len(entries),
            repeated=sum(len(labels[r["edit"]]) > 1 for r in entries),
            windows=len(wins),
            signal_windows=sum(t["signal"] > 0 for t in wins),
            gain_windows=sum(t["combined"] > t["original"] for t in wins),
            numerator=measure["signal"],
            weight=measure["weight"],
            **scaled,
            increment=scaled["combined"] - scaled["original"],
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = primary()
    table("concentration", list(concentration(rows)), args.write, directory=compare.OUT)
    table("roles", list(grouping(rows)), args.write, directory=compare.OUT)
    print("303 single substitutions, 299 with one role and 4 with two roles.")


if __name__ == "__main__":
    main()
