"""Exact pooled single-mark fractions with coherent completions of entire rows."""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import numpy as np

from boundaries import spans
from project import OUT, coordinates, panel, pinned
from records import DATA, FILES_BY_GROUP, read

COHORTS = ("all", "three", "covered85", "covered95", "complete", "witnessed")


class Automaton:
    """A bit at single + stride*multiple represents an attainable count pair."""

    def __init__(self, p, cutoff=70):
        p = coordinates(p)
        if len(p) < 3 or not isinstance(cutoff, int) or cutoff < 2:
            raise ValueError("Need three columns and an integer size threshold >=2")
        self.p = p
        self.cutoff = cutoff
        mid = (p[1:] + p[:-1]) / 2
        # Run framed by zeros i,j reaches from mid[i] through mid[j-1].
        # The explicit consecutive-zero transition takes precedence.
        self.latest = [-1] + (np.searchsorted(mid, mid + 1 - cutoff, side="right") - 1).tolist()
        # Runs have disjoint interiors of width >= cutoff-1 and use at least
        # one column each. An event needs two runs. Keep separate bit lanes.
        self.stride = 1 + min(len(p) // 2, int((p[-1] - p[0]) // (cutoff - 1)))

    def counts(self, row):
        # Only the read/validate layer supplies rows. Input is int8 .tolist().
        # State for the most recent zero i: no long predecessor, fresh long
        # predecessor (1 zero), or older long predecessor (2+ zeros).
        # Cache the unshifted union and the transition for a new long run.
        nodes = []
        start = 1
        stride = self.stride
        for j, c in enumerate(row):
            if c == 1:
                continue
            none = start
            fresh = older = 0
            latest = self.latest[j]
            for i, reset, recent, all_bits, extend in nodes:
                if i == j - 1:
                    none |= reset
                    older |= recent
                elif i <= latest:
                    fresh |= extend
                else:
                    none |= all_bits
            if c == 0:
                start = 0
                nodes.clear()
            nodes.append(
                (
                    j,
                    none,
                    fresh | older,
                    none | fresh | older,
                    none | (fresh << 1) | (older << stride),
                )
            )
        # The terminal suffix consists only of possible ones. It has no
        # accessible right flank, so it cannot add another bracketed event.
        result = start
        for node in nodes:
            result |= node[3]
        if not result:
            raise AssertionError("No completion")
        return result

    def unpack(self, bits):
        options = []
        while bits:
            flag = bits & -bits
            multi, single = divmod(flag.bit_length() - 1, self.stride)
            if multi + single >= self.stride:
                raise AssertionError("Count overflow")
            options.append((single, multi))
            bits ^= flag
        return tuple(options)


def counts(x, p, cutoff=70):
    out = np.zeros((len(x), 2), int)
    for r, a, b, c, d, size in spans(x, p):
        if size >= cutoff:
            out[r, int(c != b + 1)] += 1
    return out


def region(w):
    dp = Automaton(w.p)
    observed = counts(w.x, w.p)
    zero = counts(np.maximum(w.x, 0), w.p)
    one = counts(np.where(w.x < 0, 1, w.x), w.p)
    coverage = (w.x >= 0).sum(1)
    samples = (
        np.ones(len(w.x), bool),
        coverage >= 3,
        coverage * 100 >= 85 * len(w.p),
        coverage * 100 >= 95 * len(w.p),
        coverage == len(w.p),
        observed.sum(1) > 0,
    )
    options = []
    decoded = {}
    cache = {}
    for r, row in enumerate(w.x):
        key = row.tobytes()
        bits = cache.get(key)
        if bits is None:
            bits = dp.counts(row.tolist())
            cache[key] = bits
        if bits not in decoded:
            decoded[bits] = dp.unpack(bits)
        region_set = decoded[bits]
        if tuple(zero[r]) not in region_set or tuple(one[r]) not in region_set:
            raise AssertionError("A uniform fill was omitted")
        s, m = observed[r]
        if any(a < s or b < m for a, b in region_set):
            raise AssertionError("A fully bracketed event was lost")
        options.append(region_set)
    for name, mask in zip(COHORTS, samples, strict=True):
        x = Counter(options[r] for r in np.flatnonzero(mask))
        t = dict(
            rows=mask.sum(),
            regions=int(mask.any()),
            measured=coverage[mask].sum(),
            cells=mask.sum() * len(w.p),
        )
        for tag, values in (("observed", observed), ("zero", zero), ("one", one)):
            t[tag + "_s"], t[tag + "_m"] = values[mask].sum(0)
        yield name, x, t


def optimize(hist, direction):
    """Exact rational optimization. At a tie, prefer the larger denominator."""
    if direction not in (-1, 1):
        raise ValueError("Choose min (-1) or max (+1)")
    # Start from an attainable denominator if one exists.
    total = sum(freq * max(a + b for a, b in opts) for opts, freq in hist.items())
    if total == 0:
        return (0, 0, 0)
    a0, d0 = 0, 1
    steps = 0
    visited = set()
    while True:
        if (a0, d0) in visited:
            raise AssertionError("Repeated iteration")
        visited.add((a0, d0))
        total = count = 0
        steps += 1
        for opts, freq in hist.items():
            _, n, a = max((direction * (d0 * s - a0 * (s + m)), s + m, s) for s, m in opts)
            total += n * freq
            count += a * freq
        if total == 0:
            # At t=0 for minimization, empty supports can tie the target
            # while all nonempty supports have strictly positive ratios.
            if steps != 1 or direction != -1:
                raise AssertionError("Lost positive denominator")
            a0, d0 = 1, 1
            continue
        if count * d0 == a0 * total:
            return count, total - count, steps
        a0, d0 = count, total


def share(s, m):
    return s / (s + m) if s + m else None


def metrics(hist):
    out = dict(options=len(hist), fixed=sum(v for opts, v in hist.items() if len(opts) == 1))
    for key, f in (("min", min), ("max", max)):
        for idx, name in enumerate(("single", "multi", "total")):
            out[key + "_" + name] = sum(
                v * f((a, b, a + b)[idx] for a, b in opts) for opts, v in hist.items()
            )
    for key, sign in (("low", -1), ("high", 1)):
        a, b, n = optimize(hist, sign)
        out.update({key + "_s": a, key + "_m": b, key + "_steps": n, key: share(a, b)})
    if out["max_total"]:
        out["loose_low"] = share(out["min_single"], out["max_multi"]) if out["max_multi"] else 1.0
        out["loose_high"] = share(out["max_single"], out["min_multi"]) if out["max_single"] else 0.0
        if not out["loose_low"] <= out["low"] <= out["high"] <= out["loose_high"]:
            raise AssertionError("Nesting error")
    else:
        out["loose_low"] = out["loose_high"] = None
    return out


def scan(group, inputs=DATA, out=OUT, limit=None):
    pinned()
    hist = {k: Counter() for k in COHORTS}
    sums = {k: Counter() for k in COHORTS}
    for n, w in enumerate(read(inputs / (group + ".bin.gz"))):
        if limit is not None and n >= limit:
            break
        if w.info["group"] != group:
            raise ValueError("Wrong archive")
        for name, distribution, counts in region(w):
            hist[name].update(distribution)
            sums[name].update(counts)
        if n % 300 == 299:
            print(group, n + 1, "regions complete", flush=True)
    table = []
    for name in COHORTS:
        summary = dict(group=group, cohort=name) | dict(sums[name]) | metrics(hist[name])
        for tag in ("observed", "zero", "one"):
            summary[tag] = share(summary[tag + "_s"], summary[tag + "_m"])
        if summary["rows"] != sum(hist[name].values()):
            raise AssertionError("Wrong cohort")
        table.append(summary)
    if limit is None:
        prev = panel.read(out / (group + "_boundary_rates.csv"))
        check = next(
            v for v in prev if v["mode"] == "long70_min1" and v["metric"] == "single_of_breaks"
        )
        if (
            int(check["total"]) != table[0]["observed_s"]
            or int(check["base"]) != table[0]["observed_s"] + table[0]["observed_m"]
        ):
            raise AssertionError("Observed event count changed")
    panel.save(out / (group + "_whole_read.csv"), table)
    panel.save(
        out / (group + "_supports.csv.gz"),
        (
            dict(
                group=group, cohort=key, reads=count, options="|".join(f"{s}+{m}" for s, m in opts)
            )
            for key in COHORTS
            for opts, count in sorted(hist[key].items())
        ),
    )
    print(group, "attainable counts verified for", table[0]["rows"], "rows", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=tuple(FILES_BY_GROUP))
    cli.add_argument("--inputs", type=Path, default=DATA)
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--limit", type=int)
    args = cli.parse_args()
    if args.limit is not None and (args.limit < 1 or args.out.resolve() == OUT.resolve()):
        cli.error("Use separate output")
    scan(**vars(args))
