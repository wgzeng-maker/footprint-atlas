"""Measure what becomes identifiable by restoring the original and changed reads."""

import argparse
import numpy as np

from footprint_atlas.mark_links import odds_interval, overlap
from footprint_atlas.pair_limits import changes
from . import compare, forecast, pairs


def inspect(x, y):
    a, b = map(compare.Joint.given, (x, y))
    q = overlap(b.x, b.y, a.log_odds)
    delta = q - a.z
    small, large = odds_interval(x)
    low, high = odds_interval(y)
    result = dict(
        observed=b.z - a.z,
        product=b.x * b.y - a.x * a.y,
        fixed=delta,
        residual=b.z - q,
        before_within=a.z / a.x,
        after_within=b.z / b.x,
        within=b.z / b.x - a.z / a.x,
        reverse=b.z / b.y - a.z / a.y,
        excess=b.excess() - a.excess(),
        log_odds=b.log_odds - a.log_odds,
        strength_low=low - large,
        strength_high=high - small,
    )
    for label, info in changes(x, y).items():
        for event in ("joint", "excess", "within"):
            v = getattr(info, event)
            result[label + "_" + event + "_low"] = v.low
            result[label + "_" + event + "_high"] = v.high
    for label, info in changes(x.swapaxes(-1, -2), y.swapaxes(-1, -2)).items():
        result[label + "_reverse_low"] = info.within.low
        result[label + "_reverse_high"] = info.within.high
    return result


def study(data):
    for key in compare.settings():
        slots = [pairs.edge(k) for k in pairs.STEPS]

        def grab(offset):
            return np.stack(
                [
                    data[(*key, k + offset)].at(*edge)
                    for k, edge in zip(pairs.STEPS, slots, strict=True)
                ]
            )

        vals = inspect(grab(-1), grab(0))
        for i in range(len(slots)):
            yield dict(
                **compare.describe(key),
                slot=i + 1,
                **{name: float(column[i]) for name, column in vals.items()},
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = list(study(pairs.load()))
    forecast.output("limits.csv.gz", rows, args.write)


if __name__ == "__main__":
    main()
