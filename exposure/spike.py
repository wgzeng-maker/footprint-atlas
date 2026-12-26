"""Test the downstream mark difference against an identical segment in control cells."""

import argparse
import csv
import gzip
from itertools import product
from statistics import mean

import numpy as np

from activation.extract import require
from activation.tables import table
from expression import source
from . import controls, spike_source, within
from .run import OUT, keyed
from .panel_reads import SHORT_GRID
from .reads import OFFSET

GRID = SHORT_GRID - OFFSET


def unpack(r, ref):
    keys = [(r["gsm"], r["mode"], r["assay"], str(pos)) for pos in GRID]
    called, marked = (
        np.array([int(z) for z in r[k].split("|")]) for k in ("called", "marks")
    )
    n = int(r["rows"])
    require(
        all(
            int(ref[q]["rows"]) == n
            and int(ref[q]["called"]) == c
            and int(ref[q]["protected"]) == c - y
            for q, c, y in zip(keys, called, marked, strict=True)
        ),
        "Position total",
    )
    code, cnt = controls.decode(r)
    site, _, match = controls.blocks(code, cnt)
    m = int(cnt.sum())
    inc = marked - np.rint(site * m).astype(int)
    require(
        n >= m > 0 and np.all((0 <= inc) & (inc <= called - m)),
        "Inconsistent partial calls",
    )
    y = marked[:7].sum()
    return controls.Block(
        dict(
            rows=m,
            total=n,
            down=float(site[:7].mean()),
            lo=float(y / (7 * n)),
            hi=float((y + 7 * n - called[:7].sum()) / (7 * n)),
        ),
        match,
        site,
    )


def samples():
    with gzip.open(
        source.ROOT / "positions.csv.gz", "rt", encoding="ascii", newline=""
    ) as f:
        ref = keyed(list(csv.DictReader(f)), ("gsm", "mode", "assay", "position"))
    inputs = spike_source.inputs()
    data = {}
    for r, z in zip(spike_source.stored(), inputs, strict=True):
        require(
            all(
                r[k] == z[k]
                for k in ("gsm", "mode", "dose", "rep", "sort", "assay", "rows")
            ),
            "Manifest",
        )
        key = r["mode"], r["assay"], int(r["rep"]), int(r["dose"]), r["sort"]
        data[key] = unpack(r, ref)
    require(len(data) == 64, "Sample count")
    return data


def adjusted(four, k, limit):
    parts = [b.match[k] for b in four]
    masses, means = map(np.array, zip(*parts, strict=True))
    groups = np.array(
        [np.rint(b.values["rows"] * p) for b, p in zip(four, masses, strict=True)]
    )
    shared = masses.min(0)
    shared[groups.min(0) < limit] = 0
    w = float(shared.sum())
    if w == 0:
        return dict(shared=w, reporter=None, spike=None, adjusted=None, usable=0)
    a, b, c, d = means @ (shared / w)
    same = float(a - b - c + d)
    if limit == 1:
        u, v = controls.standardize(parts)
        require(abs(u - w) < 1e-12 and abs(v - same) < 1e-12, "Weighting")
    return dict(
        shared=w,
        reporter=float(a - b),
        spike=float(c - d),
        adjusted=same,
        usable=int(w >= 0.5),
    )


def contrast(four):
    a, b, c, d = four
    r = a.sites - b.sites
    s = c.sites - d.sites
    diff = r - s
    x, y, z, t = (u.values for u in four)
    leave = (diff[:7].sum() - diff[:7]) / 6
    return (
        dict(
            reporter=float(r[:7].mean()),
            spike=float(s[:7].mean()),
            adjusted=float(diff[:7].mean()),
            lower=x["lo"] - y["hi"] - z["hi"] + t["lo"],
            upper=x["hi"] - y["lo"] - z["lo"] + t["hi"],
            core=float(diff[7:10].mean()),
            adjacent=float(diff[10:].mean()),
            min_leave_one=float(leave.min()),
            max_leave_one=float(leave.max()),
            omit_first_three=float(diff[3:7].mean()),
            usable=1,
        ),
        r,
        s,
    )


def decision(rows):
    out = []
    for mode, width, minimum in product(source.MODES, (0, 3, 7), (1, 10, 30)):
        if width == 0 and minimum != 1:
            continue
        same = [
            r
            for r in rows
            if (r["mode"], r["width"], r["minimum"]) == (mode, width, minimum)
            and r["on"] == r["off"]
        ]
        require(len(same) == 8, "Eight matched-dose comparisons")
        complete = all(r["adjusted"] is not None for r in same)
        support = all(r["usable"] for r in same)
        rep = [
            mean(r["adjusted"] for r in same if r["rep"] == j) if complete else None
            for j in source.REPS
        ]
        positive = sum(r["adjusted"] is not None and r["adjusted"] > 0 for r in same)
        out.append(
            dict(
                mode=mode,
                width=width,
                minimum=minimum,
                rep1=rep[0],
                rep2=rep[1],
                **{
                    k: mean(r[k] for r in same) if complete else None
                    for k in ("reporter", "spike", "adjusted")
                },
                min_shared=min(r["shared"] for r in same),
                positive=positive,
                covered=sum(r["usable"] for r in same),
                passes=int(complete and support and positive == 8 and min(rep) > 0.02),
            )
        )
    return out


def analysis():
    data = samples()
    raw, conditions, positions, summaries = [], [], [], []
    for m, j, on, off in product(source.MODES, source.REPS, source.DOSES, source.DOSES):
        key = dict(mode=m, rep=j, on=on, off=off)
        four = [
            data[m, q, j, d, label]
            for q in ("reporter", "spike")
            for d, label in ((on, "ON"), (off, "OFF"))
        ]
        z, r, s = contrast(four)
        raw.append(dict(**key, **z))
        summaries.append(dict(**key, width=0, minimum=1, shared=1.0, **z))
        if on == off:
            for pos, v, w in zip(GRID, r, s, strict=True):
                positions.append(
                    dict(
                        mode=m,
                        rep=j,
                        dose=on,
                        position=int(pos),
                        reporter=float(v),
                        spike=float(w),
                        adjusted=float(v - w),
                    )
                )
        for width in (3, 7):
            for assay, a, b in (
                ("reporter", four[0], four[1]),
                ("spike", four[2], four[3]),
            ):
                item = within.score(within.two(a, b, width))
                require(
                    abs(item["difference"] - z[assay]) < 1e-12, "Two-sample comparison"
                )
                conditions.append(dict(**key, assay=assay, width=width, **item))
            for threshold in (1, 10, 30):
                summaries.append(
                    dict(
                        **key,
                        width=width,
                        minimum=threshold,
                        **adjusted(four, width, threshold),
                    )
                )
    return dict(
        spike_raw=raw,
        spike_positions=positions,
        spike_within=conditions,
        spike_shared=[r for r in summaries if r["width"]],
        spike_decision=decision(summaries),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    results = analysis()
    for name, rows in results.items():
        table(name, rows, args.write, directory=OUT)
    print(
        "On minus Off at the same dose. Downstream marked fraction, in percentage points."
    )
    print(
        "Mode      Match     Test    Spike  Difference  Minimum overlap    Pairs positive  Rule"
    )
    for r in results["spike_decision"]:
        if r["minimum"] == 1:
            print(
                f"{r['mode']:<9} {r['width']:3}   {r['reporter'] * 100:+7.2f} {r['spike'] * 100:+7.2f} {r['adjusted'] * 100:+10.2f}     {r['min_shared']:10.1%}           {r['positive']} / 8     {'pass' if r['passes'] else 'hold'}"
            )


if __name__ == "__main__":
    main()
