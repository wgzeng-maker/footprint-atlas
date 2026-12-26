"""The same local readout across selected public collections, with explicit denominators."""

import argparse
from itertools import product

import numpy as np

from footprint_atlas.mark_links import link_strength, overlap
from mixtures.source import DOSES
from patches.tables import data, require

from . import compare, forecast, holdout, limits, pairs, times, uncertainty

LEVELS = {
    "main": times.TIMES,
    "control": pairs.LEVELS["control"],
    "dose": DOSES,
    "pilot": (0, 1440),
    "rtetr": (1440,),
    "label": ("3.25", 15, 30),
}
META = ("series", "level", "rep", "view", "background", "slot")
MODELS = ("separate", "frozen", "matched", "peer_frozen", "peer_matched")
SLOT = 8


def groups():
    for s, at in LEVELS.items():
        yield from product([s], at, pairs.REPS, pairs.VIEWS, pairs.BACKGROUNDS)


def external(s, t):
    if s == "main":
        return "untreated" if t == 0 else f"minute{t}"
    if s == "dose":
        return f"dose{t}"
    if s == "pilot":
        return "pilot" if t == 0 else "induced"
    if s == "label":
        return "label3" if t == "3.25" else f"label{t}"
    require(s == "rtetr" and t == 1440, "Unexpected series")
    return "rtetr"


def load():
    """Return before and after tables for each block, in design order."""
    original = pairs.load()
    more = holdout.read(
        data(pairs.OUT / "additional.csv.gz")
        + data(pairs.OUT / "timepoints.csv.gz")
        + data(pairs.OUT / "context.csv.gz")
    )
    result = {}
    for key in groups():
        s, t, r, v, b = key

        def at(n, slot):
            if t in pairs.LEVELS.get(s, ()):
                return original[(*key, n)].at(*pairs.edge(slot))
            return more[external(s, t), r, v, b, n, slot]

        result[key] = tuple(
            np.stack([at(k + d, k) for k in pairs.STEPS]) for d in (-1, 0)
        )
    require(len(result) == 384 and len(more) == 25920, "Incomplete panel")
    return result


def endpoints(h, name):
    prefix = name + "_"
    z = compare.Joint.given(h)
    require((z.x > 0).all() and (z.y > 0).all(), "Empty conditional group")
    return {
        prefix + k: v
        for k, v in dict(
            total=z.total,
            readable=z.n,
            left=h[:, 1, :2].sum(1),
            right=h[:, :2, 1].sum(1),
            joint=h[:, 1, 1],
            odds=z.log_odds,
        ).items()
    }


def forecasts(before, after, other_before, other_after):
    """Every forecast sees both target margins. Only the matched methods see edited links from the peer."""
    a, b = compare.Joint.given(before), compare.Joint.given(after)
    w, z = link_strength(other_before), link_strength(other_after)

    def given(h, odds):
        return overlap(h.x, h.y, odds) / h.x

    # The two middle estimates hold the target pre-change conditional fixed.
    # The last two estimate both terms using the other replicate.
    return dict(
        separate=b.y - a.y,
        frozen=given(b, a.log_odds) - a.z / a.x,
        matched=given(b, z) - a.z / a.x,
        peer_frozen=given(b, w) - given(a, w),
        peer_matched=given(b, z) - given(a, w),
    )


def study(tables):
    for key, (x, y) in tables.items():
        s, t, r, v, b = key
        z = {**endpoints(x, "before"), **endpoints(y, "after")}
        q = limits.inspect(x, y)
        q.update(forecasts(x, y, *tables[s, t, 3 - r, v, b]))
        # For the chosen slot and a particular processing view, 8 main
        # collections x 2 replicates x 2 backgrounds x 2 versions.
        # Outside the time course, cover 8 conditional proportions per level.
        alpha = 0.05 / (64 if s == "main" else 8)
        lo, hi = uncertainty.envelope(x, "within", alpha)
        low, high = uncertainty.envelope(y, "within", alpha)
        q.update(sample_low=low - hi, sample_high=high - lo)
        for i, slot in enumerate(pairs.STEPS):
            yield dict(
                zip(META, (*key, slot), strict=True),
                **{
                    k: int(a[i]) if a.dtype.kind in "iu" else float(a[i])
                    for k, a in z.items()
                },
                **{k: float(a[i]) for k, a in q.items()},
            )


def intervals(row):
    for stage in ("sites", "original", "both"):
        yield stage, (row[stage + "_within_low"], row[stage + "_within_high"])
    yield "sample", (row["sample_low"], row["sample_high"])


def difference(a, b):
    """Background 1 minus 2 for the conditional change in the same collection."""
    val = {
        k: a[k] - b[k] for k in ("within", "reverse", "observed", "log_odds", *MODELS)
    }
    second = dict(intervals(b))
    for tag, (lower, upper) in intervals(a):
        val[tag + "_low"] = lower - second[tag][1]
        val[tag + "_high"] = upper - second[tag][0]
    return val


def contrasts(records):
    lookup = {tuple(row[k] for k in META): row for row in records}
    for s, t, r, v, b in groups():
        if b != 1:
            continue
        for k in pairs.STEPS:

            def gap(level):
                return difference(
                    lookup[s, level, r, v, 1, k], lookup[s, level, r, v, 2, k]
                )

            z = gap(t)
            change = {}
            # Subtract the same baseline once. Do not pair a dose-series or
            # drug-control measurement with an untreated sample from elsewhere.
            if s == "main":
                start = gap(0)
                change["net"] = z["within"] - start["within"]
                for tag in ("sites", "original", "both", "sample"):
                    for end, opposite in (("low", "high"), ("high", "low")):
                        change[f"net_{tag}_{end}"] = (
                            z[f"{tag}_{end}"] - start[f"{tag}_{opposite}"] if t else 0.0
                        )
            else:
                change["net"] = ""
                for tag in ("sites", "original", "both", "sample"):
                    for end in ("low", "high"):
                        change[f"net_{tag}_{end}"] = ""
            yield dict(series=s, level=t, rep=r, view=v, slot=k, **z, **change)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    write = p.parse_args().write
    rows = list(study(load()))
    gaps = list(contrasts(rows))
    require(len(rows) == 2 * len(gaps) == 3456, "Incomplete course")
    forecast.output("course.csv.gz", rows, write)
    forecast.output("contrasts.csv.gz", gaps, write)
    forecast.output(
        "block8.csv",
        (r for r in rows if r["slot"] == SLOT and r["view"] == "gapped"),
        write,
    )
    forecast.output(
        "backgrounds.csv",
        (r for r in gaps if r["slot"] == SLOT and r["view"] == "gapped"),
        write,
    )


if __name__ == "__main__":
    main()
