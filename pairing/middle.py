"""Compare the two forecasts, a fixed midpoint and a constant on the same pairs."""

import argparse
from collections import defaultdict
from statistics import mean
import numpy as np
from activation.tables import table
from footprint_atlas.core import check
from . import links, study

MODELS = ("base", "full", "midpoint", "half")


def scores(records):
    groups = defaultdict(list)
    for r in records:
        if r["support"]:
            a, b, q = r["base"], r["full"], r["measured"]
            f = (a + b) / 2
            loss = f * f + q * (1 - 2 * f)
            groups[r["rule"], r["window"], r["chrom"]].append(
                (r["base_loss"], r["full_loss"], (b - a) ** 2, loss)
            )
    for (rule, name, chrom), rows in sorted(groups.items()):
        data = [mean(column) for column in zip(*rows, strict=True)]
        yield entry(rule, name, chrom, len(rows), *data)
    for r in links.read("all_links"):
        yield entry(
            "all",
            r["window"],
            r["chrom"],
            int(r["scored"]),
            *[float(r[k]) for k in ("base", "full", "gap_squared", "midpoint")],
        )


def entry(rule, name, chrom, n, base, full, g2, mid):
    check(abs(mid - (base + full) / 2 + g2 / 4) < 2e-10, "Midpoint identity")
    return dict(
        rule=rule,
        window=name,
        chrom=chrom,
        scored=n,
        base=base,
        full=full,
        midpoint=mid,
        half=0.25,
        gap_squared=g2,
    )


def summarize(windows):
    for r in links.read("link_scores"):
        if r["top"] == "1":
            continue
        rule = r["rule"]
        selected = [w for w in windows if w["rule"] == rule]
        check(
            len(selected) == 100
            and sum(x["scored"] for x in selected) == int(r["scored"]),
            "Pair count",
        )
        chrom = np.array([s["chrom"] for s in selected])
        fits = {k: np.array([w[k] for w in selected]) for k in MODELS}
        for name, column in zip(("base", "full"), ("before", "after"), strict=True):
            check(abs(fits[name].mean() - float(r[column])) < 2e-10, "Score mismatch")
        resamples = study.stratified(chrom)
        for base, other in (
            ("base", "midpoint"),
            ("full", "midpoint"),
            ("half", "midpoint"),
            ("half", "base"),
            ("half", "full"),
        ):
            gains = fits[base] - fits[other]
            ci = np.quantile(gains[resamples].mean(1), [0.025, 0.975])
            yield dict(
                rule=rule,
                base=base,
                alternative=other,
                before=float(fits[base].mean()),
                after=float(fits[other].mean()),
                gain=float(gains.mean()),
                low=float(ci[0]),
                high=float(ci[1]),
                wins=int((gains > 0).sum()),
                chr8=float(gains[chrom == "chr8"].mean()),
                chr16=float(gains[chrom == "chr16"].mean()),
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    windows = list(scores(links.records()))
    contrasts = list(summarize(windows))
    check(len(windows) == 300 and len(contrasts) == 15, "Incomplete panels")
    table("middle_windows", windows, args.write, directory=study.RESULTS)
    table("middle", contrasts, args.write, directory=study.RESULTS)
    for r in contrasts:
        if r["alternative"] == "midpoint":
            print(
                f"{r['rule']:8} {r['base']:5} vs midpoint     gain {r['gain']:+.5f}    ({r['low']:+.5f}, {r['high']:+.5f})    {r['wins']} / 100"
            )


if __name__ == "__main__":
    main()
