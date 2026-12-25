"""Recount the three exploratory tests from compact tables or full extracted reads."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from run import SELECTION, RESULTS, encode, decode, HERE
from signals import check, divide

sys.path.insert(0, str(HERE.parent))
from footprint_atlas import confirmation as confirm  # noqa: E402

SIDES = ("forward", "reverse")
LABELS = ("wt", "alt")


def nominations(cache, eligible):
    sys.path.insert(0, str(HERE.parent / "fiber"))
    from extract import digest, readback
    from forecast import D
    from panel import select

    raw = (cache / "fresh.json").read_bytes()
    check(sha256(raw).hexdigest() == SELECTION, "Unexpected selection")
    for key, c, center, a, b in json.loads(raw):
        if key not in eligible:
            continue
        data = readback(cache, key)
        check(str(data["site_sha"]) == digest(f"{c}:{center}:{a}:{b}"), "Stale cache")
        _, item = select(data)
        split = divide(item["version"], item["rev"], item["keys"])
        calls = item["calls"]
        pos = np.flatnonzero(
            (D > 32) & (calls[np.concatenate(split.pilot)] >= 0).all(0)
        )
        check(len(pos) == int(eligible[key]["pilot_sites"]), "Pilot geometry mismatch")
        gathered = calls[:, pos]
        p = pos - 512
        for choice in confirm.nominate(p, *(gathered[u] for u in split.pilot)):
            values = dict(region=key, **choice)
            for side in SIDES:
                for label, index in zip(LABELS, getattr(split, side), strict=True):
                    table = confirm.cells_at(p, gathered[index], choice)
                    values[f"{side}_{label}"] = "|".join(map(str, table))
            yield values


def row_test(row):
    trials = []
    direction = int(row["signal"])
    for strand in SIDES:
        tables = [tuple(map(int, row[strand + "_" + v].split("|"))) for v in LABELS]
        trials.append(confirm.test_counts(row["question"], *tables))
    return confirm.direction_test(trials, direction), [
        confirm.direction_test([t], direction) for t in trials
    ]


def test_panel(regional):
    events = [confirm.strict_win(t) for t in regional]
    # The two orientation contributions were combined within each region.
    whole = confirm.combine((event, 1) for event in events)
    return dict(
        regions=len(regional),
        variable=sum(t.variable for t in regional),
        wins=whole.index,
        expected=float(whole.expected),
        p=float(whole.tail(1)),
        adjusted=float(min(1, 3 * whole.tail(1))),
        passes=3 * whole.tail(1) <= Fraction(1, 20),
    )


def analyze(rows, eligible):
    family = len(eligible) * len(confirm.QUESTIONS)
    grouped = {k: {} for k in confirm.QUESTIONS}
    local = []
    for r in rows:
        question = r["question"]
        code = r["region"]
        check(
            code in eligible and code not in grouped[question],
            "Invalid or duplicate nomination",
        )
        check((r["right"] == "") == (question == "site"), "Wrong arity")
        check(int(r["n"]) == 16 and abs(int(r["signal"])) <= 16, "Unexpected pilot")
        check(
            all(32 < abs(int(r[i])) <= 512 for i in ("left", "right") if r[i]),
            "Inside the mask",
        )
        t, strands = row_test(r)
        grouped[question][code] = t
        local.append(
            dict(
                region=code,
                question=question,
                forward=strands[0].direction,
                reverse=strands[1].direction,
                **confirm.score(t, family),
            )
        )
    check(len(local) == family, "Missing nominations")
    panels = []
    influences = []
    largest = min(eligible, key=lambda r: (-float(eligible[r]["agreement"]), r))
    for question, tests in grouped.items():
        data = [r for r in local if r["question"] == question]
        panels.append(
            dict(
                question=question,
                **test_panel(list(tests.values())),
                forward_and_reverse=sum(
                    x["forward"] == x["reverse"] == 1 for x in data
                ),
                mixed=sum(x["forward"] * x["reverse"] == -1 for x in data),
                attainable=sum(r["attainable"] for r in data),
                local_hits=sum(r["passes"] for r in data),
                lowest_local_p=min(r["p"] for r in data),
            )
        )
        for omitted in ["largest"] + sorted(
            {r["chromosome"] for r in eligible.values()}
        ):
            keep = [
                t
                for key, t in tests.items()
                if (
                    key != largest
                    if omitted == "largest"
                    else eligible[key]["chromosome"] != omitted
                )
            ]
            influences.append(dict(question=question, omit=omitted, **test_panel(keep)))
    return {"local": local, "global": panels, "omit_location": influences}


def gather(cache, folder):
    regions = decode((folder / "regions.csv").read_bytes())
    eligible = {r["region"]: r for r in regions if r["status"] == "scored"}
    blob = (
        encode(list(nominations(cache, eligible)))
        if cache
        else (folder / "nominated.csv").read_bytes()
    )
    rows = decode(blob)
    extra = analyze(rows, eligible)
    return dict(nominated=blob, **{k: encode(r) for k, r in extra.items()})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path)
    p.add_argument("--folder", type=Path, default=RESULTS)
    p.add_argument(
        "--write",
        action="store_true",
        help="Write new location tables beside the ranking results",
    )
    a = p.parse_args()
    if a.write and not a.cache:
        p.error("Need original measurements to write new tables")
    data = gather(a.cache, a.folder)
    for label, content in data.items():
        path = a.folder / (label + ".csv")
        if a.write:
            with path.open("xb") as f:
                f.write(content)
        else:
            check(path.read_bytes() == content, "Mismatch in " + label)
    print(data["global"].decode().strip())


if __name__ == "__main__":
    main()
