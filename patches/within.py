"""Replay evaluations of the short label inside and beyond one anchor state."""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import reduce
from itertools import product
from pathlib import Path

from footprint_atlas.patch_law import Shift, anchor_shift, overall, exact_endpoint
from .evaluate import done
from .tables import OUT, data, emit, require

BUDGET = 319 * 2
CONTROLS = ("anchor", "sites")
SIZES = {"field": 236, "initial": 44, "additional": 39}


def split(code):
    return tuple(map(int, code.split(":")))


def decode(code):
    lo, *terms = split(code)
    law = Shift(lo, tuple(terms))
    require(law.low <= 0 <= law.high and law.weights[-lo] > 0, "Observed index absent")
    return law


def load_rows(directory):
    grid = defaultdict(dict)
    for row in data(directory / "within.csv.gz"):
        a, b = split(row["ref"]), split(row["alt"])
        sign = int(row["sign"])
        require(sign in (1, -1), "Direction")
        choice = (a, b) if sign > 0 else (b, a)
        require(decode(row["anchor"]) == anchor_shift(*choice), "Anchor law mismatch")
        holes = int(row["missing"])
        missing = int(row["ref_total"]) + int(row["alt_total"]) - sum(a + b)
        require(
            0 <= missing <= holes <= 8 and bool(holes) == bool(missing),
            "Missing calls and rows",
        )
        for name in CONTROLS:
            filled = row[name + "_filled"].split("|")
            require(
                1 <= len(filled) <= 2**holes and (holes or filled == [row[name]]),
                "Fill count",
            )
        key = (row["panel"], row["region"])
        require(row["orientation"] not in grid[key], "Repeated stratum")
        grid[key][row["orientation"]] = row
    for (panel, key), rows in grid.items():
        pair = rows["forward"], rows["reverse"]
        for k in (
            "left",
            "right",
            "threshold",
            "sites_count",
            "sign",
            "anchor_position",
            "anchor_signal",
        ):
            require(pair[0][k] == pair[1][k], "Inconsistent nominations")
        require(len(rows) == 2 and panel in SIZES, "Stratum identity")
        yield panel, key, pair


def describe(pair):
    row = pair[0]
    obs = [split(r[k]) for r in pair for k in ("ref", "alt")]
    n = sum(map(sum, obs))
    alt = sum(c[1] + c[3] for c in obs[1::2])
    ref = sum(c[1] + c[3] for c in obs[0::2])
    observed = alt if row["sign"] == "1" else ref
    return dict(
        left=row["left"],
        right=row["right"],
        sign=row["sign"],
        anchor=row["anchor_position"],
        missing=sum(int(r["missing"]) for r in pair),
        incomplete=sum(int(r["ref_total"]) + int(r["alt_total"]) for r in pair) - n,
        n=n,
        disagree=sum(q[1] + q[2] for q in obs),
        observed=observed,
    )


def infer(pair, name):
    exact = reduce(Shift.add, (decode(r[name]) for r in pair))
    fills = [[decode(s) for s in r[name + "_filled"].split("|")] for r in pair]
    options = tuple(set(a.add(b) for a, b in product(*fills)))
    return exact, options


def region(panel, key, name, info, q, options):
    low = min(z.p for z in options)
    high = max(z.p for z in options)
    exp = info["observed"] - q.excess
    return done(
        panel=panel,
        region=key,
        control=name,
        **info,
        feasible_min=info["observed"] + q.low,
        feasible_max=info["observed"] + q.high,
        expected=exp,
        excess=q.excess,
        possible=sum(x > 0 for x in q.weights),
        best=q.best,
        attainable=int(q.best * BUDGET <= Fraction(1, 20)),
        complete_p=q.p,
        low=low,
        high=high,
        adjusted=min(1, high * BUDGET),
        flag=int(high * BUDGET <= Fraction(1, 20)),
    )


def combine(panel, name, results):
    require(len(results) == SIZES[panel], "Incomplete panel")
    records, cases = zip(*results, strict=True)
    laws, options = zip(*cases, strict=True)
    complete = reduce(Shift.add, laws)
    low, nlo = exact_endpoint(options, False)
    high, nhi = exact_endpoint(options, True)
    a, b = overall(options)
    require(a <= low <= high <= b, "Attained tails outside stochastic envelope")
    threshold = Fraction(1, 120)
    return done(
        panel=panel,
        control=name,
        regions=len(records),
        rows=sum(r["n"] for r in records),
        incomplete=sum(r["incomplete"] for r in records),
        mismatches=sum(r["disagree"] for r in records),
        variable=sum(q.low < q.high for q in laws),
        attainable=sum(r["attainable"] for r in records),
        flagged=sum(r["flag"] for r in records),
        residual=sum(q.excess for q in laws),
        complete=complete.p,
        checked_low=nlo,
        checked_high=nhi,
        any_lower=low,
        any_upper=high,
        robust=int(high <= threshold),
    )


def replay(directory, write):
    rows = []
    panels = defaultdict(list)
    for panel, key, pair in load_rows(directory):
        info = describe(pair)
        for name in CONTROLS:
            q, options = infer(pair, name)
            result = region(panel, key, name, info, q, options)
            rows.append(result)
            panels[panel, name].append((result, (q, options)))
    emit("residuals.csv", rows, write, directory)
    emit(
        "panels.csv",
        [
            combine(panel, name, panels[panel, name])
            for panel in SIZES
            for name in CONTROLS
        ],
        write,
        directory,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=OUT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    replay(args.results, args.write)


if __name__ == "__main__":
    main()
