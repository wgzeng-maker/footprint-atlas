"""Recount the two public measurement sets from the local verified caches.

Reads the public-data extractions and frozen forecasts. Does not query a model.
No raw sequence, coordinates, read-level calls or hashes leave the cache.
"""

import argparse
from pathlib import Path
from fractions import Fraction
import sys
import numpy as np

from footprint_atlas.patch_bounds import effect
from footprint_atlas.patch_search import Windows, SPANS, choose
from footprint_atlas.patch_ties import sensitivity
from resolution.gather import inputs
from .tables import ORDER, ROOT, OUT, data, pack, emit, require


def identity(c):
    return dict(
        family=c.family,
        left=c.left,
        right=c.right,
        rule=c.tags,
        grid=c.searched,
        tied=c.tied,
    )


def assess(c, groups):
    """Represent abstention by an unresolved event with no direction."""
    if c.event is None:
        require(not c.sign, "Abstention direction")
        return [f"{len(x)}:0:{len(x)}" for pair in groups for x in pair]
    return [pack(c.event.sample(x)) for pair in groups for x in pair]


def check_site(original, c, pos, x, split):
    require(
        c.left == int(original["left"])
        and int(original["signal"]) == c.difference * 16,
        "Different single-position nomination",
    )
    j = np.flatnonzero(pos == c.left).item()
    for side in ("forward", "reverse"):
        for v, ix in zip(("wt", "alt"), getattr(split, side), strict=True):
            column = x[ix, j]
            counts = (int((column == 0).sum()), int((column == 1).sum()), 0, 0)
            require(
                counts == tuple(map(int, original[f"{side}_{v}"].split("|"))),
                "Different single-position calls",
            )


def field(cache):
    sites = {
        row["region"]: row
        for row in data(ROOT / "field/results/nominated.csv")
        if row["question"] == "site"
    }
    for i, (region, pos, x, split) in enumerate(inputs(cache), 1):
        groups = [
            tuple(x[ix] for ix in side)
            for side in (split.pilot, split.forward, split.reverse)
        ]
        pilot = groups[0]
        choices = choose(pos, *pilot)
        check_site(sites.pop(region), choices[0], pos, x, split)
        bounds = sensitivity(pos, *pilot, groups[1:], choices)
        for c in choices:
            code = assess(c, groups)
            lo, hi = bounds[c.family]
            if c.event is not None:
                forced = [tuple(c.event.sample(x)[0] for x in pair) for pair in groups]
                require(
                    effect(forced[:1], 1) == (Fraction(c.difference),) * 2,
                    "Pilot mismatch",
                )
                a, b = effect(forced[1:], c.sign)
                require(lo <= a <= b <= hi, "Rule outside tied range")
            yield dict(
                region=region,
                sites=len(pos),
                **identity(c),
                signal=round(c.difference * 16),
                tie_low=str(lo),
                tie_high=str(hi),
                **dict(zip(ORDER, code, strict=True)),
            )
        if i % 50 == 0:
            print("Pilot panel", i, flush=True)
    require(not sites, "Missing regions")


def sources(cache):
    sys.path.insert(0, str(ROOT / "fiber"))
    from panel import panel, logits
    from holdout import independent, profile

    seen, regions = set(), set()
    for group, rows, expected in (
        ("initial", panel(cache, False), 44),
        ("additional", independent(cache), 39),
    ):
        passed = 0
        for region, stats, item in rows:
            if not stats["pass"]:
                continue
            passed += 1
            keys = item["keys"]
            require(
                not seen.intersection(keys)
                and len(set(keys)) == len(keys)
                and region not in regions,
                "Reused molecule or region",
            )
            regions.add(region)
            seen.update(keys)
            z = (
                logits(cache, region, item)[0]
                if group == "initial"
                else profile(cache, region, item)
            )
            require(z.shape == (2, 1024) and np.isfinite(z).all(), "Profile mismatch")
            # Select on sequence alone, before examining coverage on individual rows.
            ref, alt = item["seqs"]
            cols = np.array(
                [
                    i
                    for i, (a, b) in enumerate(
                        zip(ref[512:1536], alt[512:1536], strict=True)
                    )
                    if a == b and a in "AT" and abs(i - 512) > 32
                ]
            )
            p = np.exp(-np.logaddexp(0.0, -z[:, cols]))
            pref = item["calls"][:, cols]
            groups = [
                tuple(pref[(item["rev"] == s) & (item["version"] == v)] for v in (0, 1))
                for s in (0, 1)
            ]
            require(all(len(x) > 0 for g in groups for x in g), "Empty orientation")
            yield group, region, cols - 512, p, groups
        require(passed == expected, "Profile panel size")
    require(len(seen) == 10092, "Unexpected molecule total")


def forecasts(cache):
    for i, (panel, region, pos, p, groups) in enumerate(sources(cache), 1):
        for name in ("site", "short", "long"):
            scan = Windows(pos, SPANS[name])
            for mode, delta in scan.prediction(p).items():
                if mode == "mean" and name == "site":
                    continue
                chosen = scan.pick(name, delta)
                opposite = scan.mirror(chosen) if chosen.event else None
                require(opposite is not None, "No mirror candidate on this panel")
                mirror = scan.pick(name, delta, opposite)
                for target, c in (("selected", chosen), ("mirror", mirror)):
                    values = assess(c, groups)
                    yield dict(
                        panel=panel,
                        region=region,
                        sites=len(pos),
                        rank=mode,
                        target=target,
                        **identity(c),
                        score=format(c.difference, ".10g"),
                        direction=chosen.sign,
                        **dict(zip(ORDER[2:], values, strict=True)),
                    )
        if i % 20 == 0:
            print("Profile panel", i, flush=True)


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--field", type=Path)
    a.add_argument("--profiles", type=Path)
    a.add_argument("--results", type=Path, default=OUT)
    a.add_argument("--write", action="store_true")
    args = a.parse_args()
    if not (args.field or args.profiles):
        a.error("Supply a field or profile cache path")
    if args.field:
        emit("nominations.csv.gz", field(args.field), args.write, args.results)
    if args.profiles:
        emit("profiles.csv.gz", forecasts(args.profiles), args.write, args.results)


if __name__ == "__main__":
    main()
