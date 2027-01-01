"""Keep pair-specific evidence of molecule span. Preserve overlap constraints within each row."""

import argparse
from collections import Counter
from dataclasses import replace
from fractions import Fraction as F
from statistics import mean, median

from triage.flags import emit, require, data
from .study import OUT
from .sensitivity import breakpoints, first, one, ideal, record
from .originals import Window, options, panels


def bracket(w, source):
    grid = list(map(int, source["sites"].split("|")))
    sites = sorted({p for e in w.links for p in (e.i, e.j)})
    indices = [grid.index(p) for p in sites]
    pairs = [(sites.index(e.i), sites.index(e.j)) for e in w.links]
    spans = Counter()
    groups = Counter()
    raw = bytes.fromhex(source["calls"])
    for i in range(0, len(raw), len(grid)):
        bases = raw[i : i + len(grid)]
        calls = [bases[k] for k in indices]
        visible = [p for p, v in zip(grid, bases, strict=True) if v]
        mask = 0
        for j, (left, right) in enumerate(pairs):
            if visible and visible[0] <= sites[left] and visible[-1] >= sites[right]:
                spans[j] += 1
                mask |= 1 << j
            else:
                require(not (calls[left] and calls[right]), "Removed readable row")
        groups[tuple(sorted({q & mask for q in options(calls, pairs)}))] += 1
    return Window(
        w.key, [replace(e, n=spans[j]) for j, e in enumerate(w.links)], groups
    )


def cohorts():
    original = [w for d, w in panels() if d == 64]
    src = {
        r["window"]: r for r in data(OUT.parents[1] / "footprint_atlas/mouse.csv.gz")
    }
    selected = [bracket(w, src[w.key]) for w in original]
    return original, selected


def run(write=False):
    original, selected = cohorts()
    sizes = {w.key: w.links[0].n for w in original}
    pairs = []
    for w in selected:
        for e in w.links:
            pairs.append(
                dict(
                    window=w.key,
                    left=e.i,
                    right=e.j,
                    originals=sizes[w.key],
                    spanning=e.n,
                    readable=e.seen,
                    agree=e.agrees,
                    paired_outside=int(
                        not e.target(0) <= e.paired <= e.target(e.missing)
                    ),
                    product_outside=int(
                        not e.target(0) <= e.independent <= e.target(e.missing)
                    ),
                )
            )
    summaries = []
    for scope, windows in (("all", original), ("span", selected)):
        for tag in ("both", "R", "W"):
            active = [w for w in windows if tag == "both" or w.key.startswith(tag)]
            links = [e for w in active for e in w.links]
            observed = mean(mean(e.delta(e.y) for e in w.links) for w in active)
            lo, hi = map(mean, zip(*(w.extremes() for w in active), strict=True))
            summaries.append(
                dict(
                    cohort=scope,
                    panel=tag,
                    regions=len(active),
                    pairs=len(links),
                    retention=str(
                        median(F(e.n, sizes[w.key]) for w in active for e in w.links)
                    ),
                    width=str(median(F(e.missing, e.n) for e in links)),
                    paired_outside=sum(
                        not e.target(0) <= e.paired <= e.target(e.missing)
                        for e in links
                    ),
                    product_outside=sum(
                        not e.target(0) <= e.independent <= e.target(e.missing)
                        for e in links
                    ),
                    readable=f"{float(10000 * observed):.9f}",
                    minimum=f"{float(10000 * lo):.9f}",
                    maximum=f"{float(10000 * hi):.9f}",
                )
            )
    emit("span.csv", summaries, write, OUT)
    emit("span_pairs.csv", pairs, write, OUT)

    steps = breakpoints(selected)
    box = first(steps, lambda t: sum(ideal(w, t, 1) for w in selected) >= 0)
    idx = first(steps, lambda t: one(selected, t, 1)[0] >= 0)
    require(idx and box and idx >= box, "Need an interior crossing")
    require(
        one(selected, steps[idx - 1], 1)[0] < 0 <= one(selected, steps[idx], 1)[0],
        "Check joint crossing",
    )
    record(
        selected,
        [
            ("five_rounded", F(1, 20)),
            ("floor", steps[0]),
            ("ten", F(1, 10)),
            ("twenty", F(1, 5)),
            ("box", steps[box]),
            ("previous", steps[idx - 1]),
            ("tie", steps[idx]),
            ("unrestricted", F(1)),
        ],
        write,
        "span_",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
