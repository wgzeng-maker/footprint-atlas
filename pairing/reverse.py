"""Bound the two inclusive tails of the same score under opposite hypotheses."""

import argparse
from math import isqrt

from activation.tables import table
from . import envelope as e, proof


def bounds(z, count):
    """All probabilities are enclosed using integers measured in units of 10^-22.

    Exact sum S in log-grid units relative to the observed likelihood.
    Given each original outcome, the spread index J is a sum of independent
    bounded increments. Its mean belongs to [S-c,S] under the null and [S,S+c]
    under the alternative. In either direction Hoeffding's upper bound for
    m grid units is at most exp(-8) < 1/2000.
    """
    e.require(count >= 0, "Negative number of rounded factors")
    m = isqrt(4 * count)
    m += int(m * m < 4 * count)
    allowance = e.up(count * (z.base + 1), 8 * z.base**2)
    eps = e.UNIT // 2000 if count else 0

    def through(masses, stop):
        """Sum values at integer indices no greater than stop."""
        return sum(masses[: max(0, stop - z.first + 1)])

    old = proof.certificate(z, count)
    lower = max(
        old["tail_lower"], sum(z.spread_null) - through(z.spread_null, m - 1) - eps
    )
    upper = min(
        old["tail_upper"], e.UNIT - through(z.spread_null, -m - allowance - 1) + eps
    )
    low = max(
        0,
        through(z.ordinary_alt, -count),
        e.UNIT - (sum(z.spread_alt) - through(z.spread_alt, -m)) - eps,
    )
    high = min(
        e.UNIT,
        e.UNIT - sum(z.ordinary_alt) + through(z.ordinary_alt, 0),
        through(z.spread_alt, m + allowance) + eps,
    )
    e.require(
        0 <= lower <= upper <= e.UNIT and 0 <= low <= high <= e.UNIT,
        "Tail bounds inverted",
    )
    return dict(
        grid=z.base,
        groups=count,
        margin=m,
        bias_cap=allowance,
        units=e.UNIT,
        null_low=lower,
        null_high=upper,
        forecast_low=low,
        forecast_high=high,
        power_low=old["lower"],
        power_high=old["upper"],
    )


def results():
    inputs = proof.data()
    groups = {
        (r["selection"], r["condition"], r["library"], r["locus"]): r
        for r in proof.read(proof.OUT / "groups.csv")
    }
    numbers = {
        (r["condition"], r["library"]): r
        for r in proof.read(proof.OUT / "strains.csv")
        if r["selection"] == "primary"
    }
    previous = {
        (r["condition"], r["library"]): r
        for r in proof.read(proof.OUT / "proof.csv")
        if r["selection"] == "primary"
    }
    for mode, base in (("site", 400), ("total", 160)):
        for lib, z, active in proof.distributions(
            inputs, "primary", mode, base, groups
        ):
            row = bounds(z, active)
            numeric = numbers[mode, lib]
            for short, key in (("null", "tail"), ("forecast", "reverse")):
                e.require(
                    row[short + "_low"] / e.UNIT <= float(numeric[key + "_high"]) + 1e-8
                    and row[short + "_high"] / e.UNIT
                    >= float(numeric[key + "_low"]) - 1e-8,
                    "Numeric and integer tail ranges are disjoint",
                )
            old = previous[mode, lib]
            e.require(
                row["power_low"] <= int(old["upper"])
                and row["power_high"] >= int(old["lower"]),
                "Changed power",
            )
            yield dict(condition=mode, library=lib, **row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = []
    for r in results():
        rows.append(r)
        print(
            r["condition"],
            r["library"],
            *(
                f"{s} {r[s + '_low'] / e.UNIT:.6f} to {r[s + '_high'] / e.UNIT:.6f}"
                for s in ("null", "forecast", "power")
            ),
            flush=True,
        )
    table("reverse", rows, args.write, directory=proof.OUT)


if __name__ == "__main__":
    main()
