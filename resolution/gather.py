"""Replay the locked selection on a local copy of the public human data."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

from activation.tables import table
from footprint_atlas.core import check
from . import selection as screen

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SOURCE = ROOT / "field" / "results"


def packed(h):
    return "|".join(map(str, h))


def recount(data, split, columns):
    values = []
    for group in (split.pilot, split.forward, split.reverse):
        for ix in group:
            v = data[ix][:, columns]
            counts = [0] * 8
            for u, b, c in v.tolist():
                if min(u, b, c) >= 0:
                    counts[4 * u + 2 * b + c] += 1
            check(
                tuple(counts) == screen.hist(data[ix], columns),
                "Selected counts differ",
            )
            values.append(counts)
    return values


def inputs(cache):
    sys.path[:0] = [str(ROOT / "field"), str(ROOT / "fiber")]
    from run import SELECTION
    from signals import divide
    from extract import readback, digest
    from panel import select
    from forecast import D

    ledger = (SOURCE / "regions.csv").read_bytes()
    hashes = json.loads((SOURCE / "ledgers.json").read_text())
    check(
        sha256(ledger).hexdigest() == hashes["regions"],
        "Earlier regional screen changed",
    )
    eligible = {
        r["region"]: r
        for r in csv.DictReader(ledger.decode().splitlines())
        if r["status"] == "scored"
    }
    raw = (cache / "fresh.json").read_bytes()
    check(
        sha256(raw).hexdigest() == SELECTION and len(eligible) == 236,
        "Unexpected region selection",
    )
    keys = set()
    for key, c, center, a, b in json.loads(raw):
        if key not in eligible:
            continue
        match = eligible.pop(key)
        data = readback(cache, key)
        check(str(data["site_sha"]) == digest(f"{c}:{center}:{a}:{b}"), "Stale cache")
        stats, item = select(data)
        check(
            stats["pass"] and len(item["keys"]) == int(match["matched"]),
            "Unexpected read subset",
        )
        check(not keys.intersection(item["keys"]), "Molecule reused across regions")
        keys.update(item["keys"])
        split = divide(item["version"], item["rev"], item["keys"])
        check(split is not None, "Insufficient rows in stratum")
        a = np.concatenate((*split.pilot, *split.forward, *split.reverse))
        check(
            sorted(a.tolist()) == list(range(len(item["keys"]))), "Read split overlaps"
        )
        calls = item["calls"]
        pos = np.flatnonzero(
            (D > 32) & (calls[np.concatenate(split.pilot)] >= 0).all(0)
        )
        check(len(pos) == int(match["pilot_sites"]), "Different eligible grid")
        yield key, pos - 512, calls[:, pos], split
    check(not eligible and len(keys) == 28445, "Source inventory changed")


def screen_all(cache, exe):
    totals = []
    rows = []
    for i, (key, pos, x, split) in enumerate(inputs(cache), 1):
        pilot = [x[r] for r in split.pilot]
        results = screen.scan(exe, pos, *pilot)
        # A small real-data cross-check on every region. The pilot never sees later calls.
        chosen = np.linspace(0, len(pos) - 1, 9, dtype=int)
        small = [v[:, chosen] for v in pilot]
        check(
            screen.scan(exe, pos[chosen], *small) == screen.oracle(pos[chosen], *small),
            "Regional cross-check failed",
        )
        for name, (n, live, variable, locations) in results.items():
            totals.append(
                dict(
                    region=key,
                    band=name,
                    sites=len(pos),
                    triples=n,
                    populated=live,
                    variable=variable,
                    reads=len(x),
                )
            )
            for rule, indices in locations.items():
                a, b, c, d, e, f = recount(x, split, indices)
                p, q, r = map(int, pos[list(indices)])
                rows.append(
                    dict(
                        region=key,
                        band=name,
                        rule=rule,
                        left=p,
                        middle=q,
                        right=r,
                        pilot_ref=packed(a),
                        pilot_alt=packed(b),
                        forward_ref=packed(c),
                        forward_alt=packed(d),
                        reverse_ref=packed(e),
                        reverse_alt=packed(f),
                    )
                )
        if i % 20 == 0:
            print(
                "Checked",
                i,
                "regions and",
                sum(v["triples"] for v in totals),
                "triples.",
                flush=True,
            )
    check(sum(v["triples"] for v in totals) == 5508814579, "Failed full search")
    return totals, rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    with screen.binary() as path:
        screen.check_reference(path)
        totals, rows = screen_all(args.cache, path)
    table("human_grid", totals, args.write, HERE / "results")
    table("human_choices", rows, args.write, HERE / "results")
    print("Verified", len(rows), "nominations from pilot reads alone.", flush=True)


if __name__ == "__main__":
    main()
