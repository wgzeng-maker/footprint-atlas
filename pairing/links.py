"""Audit the preselected links, retaining failed comparisons and partial support."""

import argparse
from collections import defaultdict
import csv
from fractions import Fraction
from math import comb
from statistics import mean
import numpy as np

from activation.tables import table
from footprint_atlas import cooccurrence as co, data
from footprint_atlas.core import check
from . import study
from .nominate import SCALE, TARGET

FAMILY = 2 * 2 * TARGET * 100
CUTOFF = Fraction(1, 20 * FAMILY)


def read(name):
    with (study.RESULTS / f"{name}.csv").open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def tails(counts, mid):
    """One-sided conditional probabilities at a specified pairing probability."""
    a, b, c, d = counts
    n = a + b + c + d
    left = c + d
    right = b + d
    low = max(0, left + right - n)
    high = min(left, right)
    check(0 < mid < 1, "Interior midpoint required")
    p = mid.numerator
    q = mid.denominator - p
    weights = [
        comb(left, k) * comb(n - left, right - k) * p ** (k - low) * q ** (high - k)
        for k in range(low, high + 1)
    ]
    return Fraction(sum(weights[: d - low + 1]), sum(weights)), Fraction(
        sum(weights[d - low :]), sum(weights)
    )


def compare(counts, baseline, extra):
    m = co.limits(counts)
    n = sum(counts[:4])
    mid = (baseline + extra) / 2

    def gain(q):
        return (extra - baseline) * (2 * q - 2 * mid)

    ready = n >= 20 and m.observed is not None
    result = dict(
        total=sum(counts),
        called=n,
        informative=m.informative,
        support=int(ready),
        measured=float(m.observed) if m.observed is not None else None,
        guaranteed=int(m.guaranteed),
        minimum=float(m.lower) if m.lower is not None else None,
        maximum=float(m.upper) if m.upper is not None else None,
    )
    lo = hi = winner = None
    if m.guaranteed:
        a, b = sorted((gain(m.lower), gain(m.upper)))
        lo, hi = float(a), float(b)
        winner = "full" if a > 0 else "base" if b < 0 else "unresolved"
    observed = loss = full_loss = large = None
    p1 = p2 = Fraction(1)
    if ready:
        y = m.observed
        observed = float(gain(y))
        loss = float(baseline**2 + y * (1 - 2 * baseline))
        full_loss = float(extra**2 + y * (1 - 2 * extra))
        if baseline != extra:
            smaller, larger = tails(counts[:4], mid)
            p1, p2 = (larger, smaller) if extra > baseline else (smaller, larger)
        large = "full" if p1 <= CUTOFF else "base" if p2 <= CUTOFF else "unresolved"
    return dict(
        result,
        gain=observed,
        base_loss=loss,
        full_loss=full_loss,
        gain_lo=lo,
        gain_hi=hi,
        robust=winner,
        p_full=float(p1) if ready else None,
        p_base=float(p2) if ready else None,
        sampling=large,
    )


def tabulate(x):
    codes = x.astype(int, copy=True)
    codes[codes < 0] = 2
    table = np.bincount(3 * codes[:, 0] + codes[:, 1], minlength=9)
    return [int(table[i]) for i in (0, 1, 3, 4, 2, 5, 6, 7, 8)]


def records():
    blocks = {w.name: w for w in data.files("archive") if w.name.startswith("W")}
    used = defaultdict(set)
    for r in read("nominations"):
        name = r["window"]
        block = blocks[name]
        positions = block.positions["WT"]
        measurements = block.measured["WT"]
        left, right = int(r["left"]), int(r["right"])
        keys = used[name, r["rule"]]
        check(
            len(keys) == 2 * (int(r["rank"]) - 1)
            and not {left, right} & keys
            and right - left >= 50,
            "Overlapping selected links",
        )
        keys.update([left, right])
        ij = np.searchsorted(positions, [left, right])
        check(np.array_equal(positions[ij], [left, right]), "Position lost")
        x = measurements[:, ij]
        counts = tabulate(x)
        known = measurements >= 0
        span = known[:, positions < left].any(1) & known[:, positions > right].any(1)
        base, extra = [Fraction(int(r[z]), SCALE) for z in ("base", "full")]
        result = compare(counts, base, extra)
        check(result["called"] == int(r["joint"]), "Call support")
        narrower = compare(tabulate(x[span]), base, extra)
        num = {k: counts[i] for i, k in enumerate(co.COMPLETE + co.PARTIAL)}
        yield dict(
            window=name,
            chrom=r["chrom"],
            rule=r["rule"],
            rank=int(r["rank"]),
            left=left,
            right=right,
            base=float(base),
            full=float(extra),
            gap=float(abs(extra - base)),
            **num,
            **result,
            **{
                f"span_{k}": narrower[k]
                for k in (
                    "total",
                    "called",
                    "measured",
                    "guaranteed",
                    "minimum",
                    "maximum",
                    "robust",
                )
            },
        )
    check(
        len(used) == 200 and all(len(v) == 2 * TARGET for v in used.values()),
        "Incomplete nominations",
    )


def summarize(rows):
    for base in ("blind", "coverage", "all"):
        sets = [1, 5] if base != "all" else [0]
        for cap in sets:
            if base == "all":
                names = read("all_links")
                chrom = [r["chrom"] for r in names]
                gains = np.array([float(r["gain"]) for r in names])
                loss = np.mean([float(r["base"]) for r in names])
                share = mean(float(r["better"]) for r in names)
                n = sum(int(r["eligible"]) for r in names)
                measured = sum(int(r["scored"]) for r in names)
                extra = {}
                gap = mean(float(r["gap"]) for r in names)
            else:
                subset = [r for r in rows if r["rule"] == base and r["rank"] <= cap]
                windows = defaultdict(list)
                for r in subset:
                    if r["support"]:
                        windows[r["window"]].append(r)
                names = sorted(windows)

                def values(key):
                    return np.array([mean(r[key] for r in windows[w]) for w in names])

                gains = values("gain")
                loss = values("base_loss").mean()
                chrom = [windows[k][0]["chrom"] for k in names]
                gap = values("gap").mean()
                share = mean(
                    mean(float(r["gain"] > 0) for r in windows[w]) for w in names
                )
                n = len(subset)
                measured = sum(r["support"] for r in subset)
                extra = {
                    k + z: sum(r[k] == z for r in subset if r["support"])
                    for k in ("robust", "span_robust", "sampling")
                    for z in ("full", "base")
                }
            ci = np.quantile(gains[study.stratified(chrom)].mean(1), [0.025, 0.975])
            yield dict(
                rule=base,
                top=cap,
                selected=n,
                scored=measured,
                windows=len(names),
                gap=float(gap),
                before=float(loss),
                after=float(loss - gains.mean()),
                gain=float(gains.mean()),
                relative=float(gains.mean() / loss),
                low=float(ci[0]),
                high=float(ci[1]),
                chr8=float(gains[np.array(chrom) == "chr8"].mean()),
                chr16=float(gains[np.array(chrom) == "chr16"].mean()),
                wins=int((gains > 0).sum()),
                fraction_better=float(share),
                **{
                    k + "_" + z: extra.get(k + z)
                    for k in ("robust", "span_robust", "sampling")
                    for z in ("full", "base")
                },
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = list(records())
    summary = list(summarize(rows))
    check(len(rows) == 1000 and len(summary) == 5, "Incomplete panel")
    table("links", rows, args.write, directory=study.RESULTS)
    table("link_scores", summary, args.write, directory=study.RESULTS)
    for r in summary:
        print(
            r["rule"],
            r["top"],
            r["scored"],
            "scored, change in loss %.5f" % r["gain"],
            "robust to gaps",
            r["robust_full"],
            "sampling",
            r["sampling_full"],
        )


if __name__ == "__main__":
    main()
