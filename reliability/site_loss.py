"""Exact frequency of losing a model sign guarantee under one-column random loss."""

from __future__ import annotations

import argparse
import math
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import accumulate
from pathlib import Path

import numpy as np

from archived import LINKS, decode
from edit_check import labels
from logic import APART, TOGETHER
from project import OUT, ROOT, panel, pinned
from records import DATA, read
from witness import Moves

MAP = ROOT / "support/provenance/recount.csv"
MAP_HASH = "aac43e856dcde48ba5bdb21de8454ee30bf9e7166e1a6360e0c4ce718d65e7cf"


def weights(n, q):
    """Integer numerators of the Binomial(n, q) law. Denominator is q.denominator**n."""
    x, y = q.numerator, q.denominator - q.numerator
    return [math.comb(n, i) * x**i * y ** (n - i) for i in range(n + 1)]


def law(moves, q):
    """Smallest achievable share under a random mask, conditional on nonempty groups.

    Switch, remove and add concern disjoint sets of draws. Each adverse
    move is weakly beneficial for minimizing f/(f+g). If only favorable
    rows exist and all could drop out, keep one to retain a defined share.
    """
    n, m, r = map(len, moves.groups)
    dist = Counter()
    cuts = [weights(t, q) for t in (n, m, r)]
    for x, wx in enumerate(cuts[0]):
        if not wx:
            continue
        for y, wy in enumerate(cuts[1]):
            if not wy:
                continue
            f = moves.f - x - y
            for z, wz in enumerate(cuts[2]):
                if not wz:
                    continue
                g = moves.g + x + z
                ratio = Fraction(f, f + g) if f + g else Fraction(1)
                dist[ratio] += wx * wy * wz
    denom = q.denominator ** (n + m + r)
    if sum(dist.values()) != denom:
        raise AssertionError("Lost probability mass")
    return dist, denom


def chance(high, low, q):
    """Probability a tie or reversal is possible. The hidden values are unrestricted."""
    if q is None:
        return None
    if not isinstance(q, Fraction) or not 0 <= q <= 1:
        raise ValueError("Supply a rational probability between 0 and 1")
    if not (high.f + high.g and low.f + low.g and high.f * low.f > high.g * low.g):
        raise ValueError("The original sign must be strict and both groups nonempty")
    a, n = law(high, q)
    b, m = law(low, q)
    ratios = sorted(b)
    cdf = [0, *accumulate(b[t] for t in ratios)]
    total = sum(w * cdf[bisect_right(ratios, 1 - v)] for v, w in a.items())
    return Fraction(total, n * m)


def mapped():
    if panel.sha(MAP) != MAP_HASH:
        raise ValueError("Different earlier window map")
    names = {r["window"]: r["region"] for r in panel.read(MAP)}
    regions = set(names.values())
    events = {w.key: w for w in read(DATA / "active.bin.gz") if w.key in regions}
    if len(names) != 110 or len(events) != len(names):
        raise AssertionError("A mapped region is missing or duplicated")
    return {key: events[r] for key, r in names.items()}


def process(row, w, sites):
    p = np.asarray(panel.unpack(row["positions"]))
    if not np.array_equal(p, w.p):
        raise AssertionError("Model and measured grids differ")
    i, j = np.searchsorted(p, (int(row["left"]), int(row["right"])))
    prior = (w.x[:, i] >= 0) & (w.x[:, j] >= 0)
    groups = (w.x[prior], w.x)
    counts = [(len(x), (x < 0).sum(0)) for x in groups]
    cells = [decode(row[v], len(p)) for v in ("original", "edited")]
    a = [labels(x, p, i, j) for x in cells]
    high = int(float(row["delta"]) > 0)
    meta = {k: row[k] for k in ("window", "version", "changes", "left", "right")}
    out = []
    if sorted(int(s["site"]) for s in sites) != [
        int(pos) for k, pos in enumerate(p) if k not in (i, j)
    ]:
        raise AssertionError("Non-anchor column inventory changed")
    for s in sites:
        pos = int(s["site"])
        k = int(np.searchsorted(p, pos))
        qs = [Fraction(int(missing[k]), n) if n else None for n, missing in counts]
        checks = qs + [Fraction(1, 10), Fraction(1, 4)]
        if s["minimum"]:
            pair = []
            for v, x in enumerate(cells):
                alt = x.copy()
                alt[:, k] = 1 - alt[:, k]
                b = labels(alt, p, i, j)
                pair.append(Moves(a[v], b, TOGETHER if v == high else APART))
            if chance(pair[high], pair[1 - high], Fraction(1)) != 1:
                raise AssertionError("Inconsistent complete-mask result")
            fail = [chance(pair[high], pair[1 - high], q) for q in checks]
        else:
            # Even allowing every mark at this site to vary cannot erase the sign.
            fail = [None if q is None else Fraction(0) for q in checks]
        if bool(s["minimum"]) != (s["conditional"] == "0"):
            raise AssertionError("Loss and sign guarantees disagree")
        out.append(
            meta
            | dict(
                region=w.key,
                site=pos,
                where=s["where"],
                minimum=s["minimum"],
                visible_rows=counts[0][0],
                visible_missing=int(counts[0][1][k]),
                all_rows=counts[1][0],
                all_missing=int(counts[1][1][k]),
                q_visible=qs[0],
                q_all=qs[1],
                loss_visible=fail[0],
                loss_all=fail[1],
                loss_10=fail[2],
                loss_25=fail[3],
            )
        )
    return out


def decimal(row):
    return {k: float(v) if isinstance(v, Fraction) else v for k, v in row.items()}


def summary(rows):
    first = rows[0]
    minimum = min((r for r in rows if r["minimum"]), key=lambda r: (int(r["minimum"]), r["site"]))
    r = {
        k: first[k]
        for k in (
            "window",
            "version",
            "changes",
            "left",
            "right",
            "region",
            "visible_rows",
            "all_rows",
        )
    }
    r.update(
        min_site=minimum["site"],
        minimum=minimum["minimum"],
        min_missing=minimum["visible_missing"],
        min_loss=minimum["loss_visible"],
    )
    for key in ("visible", "all", "10", "25"):
        field = "loss_" + key
        chosen = max(
            (v for v in rows if v[field] is not None),
            key=lambda v: (v[field], -v["site"]),
            default=None,
        )
        for source, dest in (("site", "site_"), (field, "max_loss_")):
            r[dest + key] = chosen[source] if chosen else None
        if key == "visible":
            r.update(
                missing=chosen["visible_missing"] if chosen else None,
                min_is_max=minimum[field] == chosen[field] if chosen else None,
                chosen_minimum=chosen["minimum"] if chosen else None,
            )
    return r


def scan(out=OUT):
    pinned()
    current = mapped()
    sites = defaultdict(list)
    for s in panel.read(out / "edit_sites.csv.gz"):
        sites[s["window"], s["version"]].append(s)
    rows, summaries = [], []
    for v in panel.read(LINKS):
        data = process(v, current[v["window"]], sites[v["window"], v["version"]])
        rows.extend(map(decimal, data))
        summaries.append(decimal(summary(data)))
    if len(rows) != 2124 or len(summaries) != 32:
        raise AssertionError("Check contrast set")
    panel.save(out / "loss_sites.csv.gz", rows)
    panel.save(out / "loss_links.csv", summaries)
    print("Checked random masking at", len(rows), "sites across", len(summaries), "comparisons.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    scan(**vars(parser.parse_args()))
