"""Check which chosen pairs are interpretable on the original measured molecules."""

import argparse
import csv
from functools import lru_cache
from fractions import Fraction

from activation.tables import table
from activation.extract import require
from footprint_atlas import link_evidence as links, cooccurrence
from .reporters import RESULTS


def expand(values):
    return list(map(int, values.split("|")))


def pooled(values):
    x = expand(values)
    return [u + v for u, v in zip(x[:4], x[4:], strict=True)]


def describe(values):
    a, b, c, d = pooled(values)
    return links.gap([a, b, 0, c, d, 0, 0, 0, 0]).observed


@lru_cache(None)
def measured(values):
    cells = expand(values)
    assoc = links.gap(cells)
    odds = cooccurrence.limits([cells[i] for i in (0, 1, 3, 4, 2, 5, 6, 7, 8)])
    if assoc.guaranteed and odds.guaranteed:
        require(
            (assoc.lower > 0) == (odds.lower > Fraction(1, 2))
            and (assoc.upper < 0) == (odds.upper < Fraction(1, 2)),
            "Conflicting directions",
        )
    flip = links.tipping(cells)
    if assoc.observed:
        require(
            (flip.required is None) == (assoc.lower > 0 or assoc.upper < 0),
            "Tipping point disagrees with sign",
        )
    return assoc, odds, flip


def fetch(name):
    with (RESULTS / (name + ".csv")).open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def compute(r):
    obs, odds, flip = measured(r["original"])
    sim = describe(r["reference"])
    alt = describe(r["alternative"])
    within = (
        obs.lower <= sim <= obs.upper
        if sim is not None and obs.lower is not None
        else None
    )
    sign = None
    if obs.guaranteed:
        sign = 1 if obs.lower > 0 else -1 if obs.upper < 0 else 0
    out = dict(
        total=obs.total,
        incomplete=flip.incomplete,
        required=flip.required,
        witness=None if flip.witness is None else "|".join(map(str, flip.witness)),
        complete=obs.complete,
        observed=obs.observed,
        low=obs.lower,
        high=obs.upper,
        guaranteed=int(obs.guaranteed),
        sign=sign,
        concordance=odds.observed,
        odds_low=odds.lower,
        odds_high=odds.upper,
        original=sim,
        edited=alt,
        inside=None if within is None else int(within),
    )
    return {k: float(v) if isinstance(v, Fraction) else v for k, v in out.items()}


def run():
    records = []
    for row in fetch("pair_effects"):
        if row["kind"] in ("and", "or"):
            u, v = expand(row["sites"])
            records.append(
                dict(
                    edit=row["edit"],
                    label=row["direction"],
                    source=row["source"],
                    left=u,
                    right=v,
                    selected=int(row["selected"]),
                    **compute(row),
                )
            )
    for row in fetch("all_pairs"):
        records.append(
            dict(
                edit=row["edit"],
                label="any_pair",
                source="reserve",
                left=int(row["left"]),
                right=int(row["right"]),
                selected=int(row["passes"]),
                **compute(row),
            )
        )
    return records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = run()
    table("observed", rows, args.write, RESULTS)
    print("Rows per screen. Reuse of positions, windows and original measurements.")
    for name in ("more", "less", "any_pair"):
        s = [
            r
            for r in rows
            if r["label"] == name and (r["source"] == "first" or name == "any_pair")
        ]
        print(
            name,
            len(s),
            "determined",
            sum(r["sign"] in (-1, 1) for r in s),
            "in range",
            sum(r["inside"] == 1 for r in s),
            "undefined",
            sum(r["inside"] is None for r in s),
        )
    print(
        next(r for r in rows if r["label"] == "any_pair" and r["edit"] == "R01-G922C")
    )


if __name__ == "__main__":
    main()
