"""Audit the origins of agreement shifts, without refitting or changing any display."""

import argparse
from collections import defaultdict
from fractions import Fraction as F

from footprint_atlas.compact_evidence import ranges, sufficient, product
from triage.flags import data, emit, require, unpack, OUT as SOURCE
from triage.direct import counts, extras
from .study import OUT


def flag(sets, sign):
    bands = [ranges(a, b) for a, b in sets]
    threshold = sufficient(bands, sign, 10)
    if threshold == "none":
        return None
    each = [sufficient([row], sign, 10) for row in bands]
    independent = [(product(b) - product(a)) * sign for a, b in sets]
    return dict(
        threshold=threshold,
        each_both=int(all(k == "both" for k in each)),
        direction=sufficient(bands, sign, 0),
        independent=int(min(independent) >= F(1, 10)),
        opposite=int(max(independent) < 0),
    )


def scores():
    raw = unpack()
    extra = extras(raw)
    short = {
        (r["edit"], int(r["left"]), int(r["right"]))
        for r in data(OUT / "selected.csv.gz")
        if r["cutoff"] == "10" and r["signed"] == "1"
    }
    for r in data(SOURCE / "pairs.csv.gz"):
        edit = r["edit"]
        w, tag = edit.split("-")
        i, j, s = int(r["left"]), int(r["right"]), 1 if int(r["b"]) > 0 else -1
        info = dict(
            edit=edit, left=i, right=j, sign=s, shown=int((edit, i, j) in short)
        )
        observed = flag(
            [[counts(raw[w][t], i, j, a, 64) for t in ("WT", tag)] for a in (64, 128)],
            s,
        )
        require(observed, "Lost flag")
        yield dict(**info, stage="checks", **observed)
        if (w, tag) in extra and (w, "WT") in extra:
            n = min(extra[w, t][0] for t in ("WT", tag))
            observed = flag(
                [[counts(extra[w, t][1], i, j, 0, n) for t in ("WT", tag)]], s
            )
            if observed:
                yield dict(**info, stage="extra", **observed)


def run(write=False):
    rows = list(scores())
    summary = []
    for group in "RW":
        for stage in ("checks", "extra"):
            for shown in (0, 1):
                g = [
                    r
                    for r in rows
                    if r["edit"].startswith(group)
                    and r["stage"] == stage
                    and (not shown or r["shown"])
                ]
                by = defaultdict(list)
                for r in g:
                    by[r["edit"], r["sign"]].append(r)
                out = dict(
                    group=group,
                    stage=stage,
                    display_only=shown,
                    hits=len(g),
                    targets=len(by),
                )
                for k in ("sites", "original", "edited", "either", "both"):
                    out[k] = sum(r["threshold"] == k for r in g)
                for k in ("each_both", "independent", "opposite"):
                    out[k] = sum(r[k] for r in g)
                out["direction_sites"] = sum(r["direction"] == "sites" for r in g)
                out["target_sites"] = sum(
                    any(r["threshold"] == "sites" for r in z) for z in by.values()
                )
                out["target_both"] = sum(
                    all(r["threshold"] == "both" for r in z) for z in by.values()
                )
                summary.append(out)
                print(",".join(str(t) for t in out.values()))
    emit("info.csv", summary, write, OUT)
    emit("info_links.csv.gz", rows, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
