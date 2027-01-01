"""Deletion checks at fixed training, two losses, and distance bands for displayed pairs."""

from collections import defaultdict
import argparse
from fractions import Fraction as F
from statistics import mean

from .study import OUT
from .control_scores import METHODS
from triage.flags import data, require, emit


def bands(prefix, absolute):
    raw = {
        (r["window"], r["left"], r["right"]): r
        for r in data(OUT / "original_pairs.csv")
        if r["depth"] == "64"
    }
    grouped = defaultdict(list)
    for r in data(OUT / (prefix + "_pairs.csv")):
        k = r["window"]
        row = raw[k, r["left"], r["right"]]
        y = F(int(row["agree"]), int(row["readable"]))
        estimates = {**r, "direct": row["paired"], "product": row["independent"]}
        band = "near" if int(r["right"]) - int(r["left"]) < 50 else "far"
        grouped[k, band].append(
            {
                a: abs((F(estimates[a]) - y) * 100) ** (1 if absolute else 2)
                for group in METHODS
                for a in group
            }
        )
    for (k, label), values in grouped.items():
        yield dict(
            window=k,
            scope=label,
            pairs=len(values),
            **{f: mean(x[f] for x in values) for f in values[0]},
        )


def effect(rows, a, b):
    # Remove whole test regions without refitting. Sort by benefit to see
    # the minimum deletions capable of erasing a positive average gain.
    x = [(F(r[a]), F(r[b])) for r in rows]
    d = sorted((u - v for u, v in x), reverse=True)
    delta = sum(d)
    n = 0
    while delta > 0 and n < len(d):
        delta -= d[n]
        n += 1
    loo = [
        100 * (1 - (sum(v for _, v in x) - b0) / (sum(u for u, _ in x) - a0))
        for a0, b0 in x
        if sum(u for u, _ in x) > a0
    ]
    before = mean(u for u, v in x)
    after = mean(v for u, v in x)
    return dict(
        base=a,
        added=b,
        windows=len(x),
        pairs=sum(int(r["pairs"]) for r in rows),
        before=f"{float(before):.8f}",
        after=f"{float(after):.8f}",
        gain_percent=f"{float(100 * (1 - after / before)):.6f}",
        wins=sum(z > 0 for z in d),
        remove=n if n < len(d) else "",
        min_omission=f"{float(min(loo)):.6f}" if loo else "",
        max_omission=f"{float(max(loo)):.6f}" if loo else "",
    )


def run(write=False):
    out = []
    for prefix in ("control", "tree"):
        for absolute in (False, True):
            raw = data(
                OUT / (prefix + ("_absolute.csv" if absolute else "_windows.csv"))
            )
            subset = list(bands(prefix, absolute))
            require(sum(r["pairs"] for r in subset) == 78, "Missing pair band")
            for scope in ("display", "grid", "near", "far"):
                rows = [r for r in raw + subset if r["scope"] == scope]
                for base, add in METHODS:
                    summary = effect(rows, base, add)
                    out.append(
                        dict(
                            model=prefix,
                            loss="absolute" if absolute else "squared",
                            scope=scope,
                            **summary,
                        )
                    )
    emit("influence.csv", out, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
