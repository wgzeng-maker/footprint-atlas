"""Ask if the site totals plus either version's pairing could settle a comparison."""

import argparse
from collections import Counter
from itertools import product

from footprint_atlas import coupling, pair_evidence
from patches.tables import data, emit, require
from .audit import OUT

ROLES = ("sites", "original", "alternative", "either", "both", "uncertain")


def role(group):
    sites, orig, alt, both = group
    if sites:
        require(orig and alt and both, "Non-nested intervals")
        return "sites"
    if not both:
        require(not orig and not alt, "Non-nested intervals")
        return "uncertain"
    if orig and alt:
        return "either"
    return "original" if orig else "alternative" if alt else "both"


def reporters():
    p = coupling.table(OUT.parents[1] / "swaps/results/eight_hours.csv")
    for (edit, i, j), samples in sorted(p.rows.items()):
        b, k = edit.split("-")
        start = 274 + 37 * (int(k.split("to")[1]) - 1)
        if (i, j) != (start, start + 21):
            continue
        for sample, t in sorted(samples.items()):
            values = pair_evidence.compare(*t, both_orders=True)
            for name, ranges in zip(pair_evidence.EVENTS, values, strict=True):
                sign = [0 if v is None else (v[0] > 0) - (v[1] < 0) for v in ranges]
                require(len(set(sign) - {0}) <= 1, "Contradictory signs")
                yield dict(
                    edit=edit,
                    background=b,
                    sample=sample,
                    left=i,
                    right=j,
                    measure=name,
                    direction=sign[-1],
                    keep=role(sign),
                )


def tally(rows):
    for event in pair_evidence.EVENTS:
        h = Counter(r["keep"] for r in rows if r["measure"] == event)
        require(h.total() == 72, "Expected 72 contrasts per event")
        yield dict(measure=event, n=h.total(), **{k: h[k] for k in ROLES})


def mouse():
    cases = data(OUT / "edits.csv.gz")
    deeper = data(OUT / "extra_edits.csv.gz")
    for minimum, event in product(("5", "16", "32"), pair_evidence.EVENTS):
        h = [
            r
            for r in cases
            if r["selection"] == "pilot"
            and r["edits"] == "1"
            and r["minimum"] == minimum
            and r["metric"] == event
            and r["outcome"] == "linked"
        ]
        z = [r for r in h if r["second_keep"] == r["third_keep"] == "both"]
        by = {r["edit"]: r for r in z}
        counts = Counter(r["window"] for r in z)
        w, n = (
            min(counts.items(), key=lambda item: (-item[1], item[0]))
            if counts
            else ("", 0)
        )
        d = [
            r
            for r in deeper
            if event == "within"
            and r["edit"] in by
            and r["minimum"] == minimum
            and r["source"] == "all"
        ]
        require(
            all(
                (r["left"], r["right"])
                == (by[r["edit"]]["left"], by[r["edit"]]["right"])
                for r in d
            ),
            "Did not retain the same pair",
        )
        yield dict(
            minimum=minimum,
            measure=event,
            linked=len(h),
            both=len(z),
            positions=len({(r["window"], r["left"], r["right"]) for r in z}),
            windows=len(counts),
            most=w,
            most_edits=n,
            extra=len(d) if event == "within" else "",
            extra_both=sum(r["keep"] == "both" and r["direction"] == "1" for r in d)
            if event == "within"
            else "",
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    h = list(reporters())
    emit("keep_reporters.csv", h, a.write, OUT)
    emit("keep_summary.csv", tally(h), a.write, OUT)
    emit("keep_mouse.csv", mouse(), a.write, OUT)


if __name__ == "__main__":
    main()
