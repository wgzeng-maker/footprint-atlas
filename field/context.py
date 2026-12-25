"""Exclude the nominated position and use intact molecules for its neighborhood."""

import argparse
from fractions import Fraction
from math import gcd, comb
from pathlib import Path
import sys
import numpy as np

from locations import confirm, SIDES, LABELS
from run import RESULTS, HERE, encode, decode
from signals import divide, check


def histogram(x, mask):
    n = int(mask.sum())
    return "|".join(map(str, np.bincount(x[:, mask].sum(1), minlength=n + 1)))


def collect(cache):
    sys.path.insert(0, str(HERE.parent / "fiber"))
    from panel import select
    from extract import readback
    from forecast import D

    for row in decode((RESULTS / "nominated.csv").read_bytes()):
        if row["question"] != "site":
            continue
        key = row["region"]
        center = int(row["left"])
        x = readback(cache, key)
        _, item = select(x)
        split = divide(item["version"], item["rev"], item["keys"])
        d = np.abs(np.arange(1024) - (512 + center))
        targets = (
            np.array([v in "AT" for v in str(x["sequence"])[512:1536]])
            & (D > 32)
            & (d > 0)
            & (d <= 15)
        )
        held = np.concatenate(split.forward + split.reverse)
        mask = targets & (item["calls"][held] >= 0).all(0)
        data = dict(
            region=key,
            offset=center,
            pilot=int(row["signal"]),
            targets=int(targets.sum()),
            complete=int(mask.sum()),
        )
        for side in SIDES:
            for version, ix in zip(LABELS, getattr(split, side), strict=True):
                data[side + "_" + version] = histogram(item["calls"][ix], mask)
        yield data


def total(hist):
    return sum(i * n for i, n in enumerate(hist))


def subset(a, b):
    """Exact law for the sum over an alternative subset, with no row independence inside a molecule.

    A term at x^k represents k protected positions. Pack coefficients in blocks
    of N+1 bits. Each is <= 2^N (the number of subsets), so carries cannot reach
    another coefficient. Choosing a row adds its complete count at once.
    """
    check(
        len(a) == len(b) and all(type(n) is int and n >= 0 for n in a + b),
        "Invalid histogram",
    )
    n = sum(a) + sum(b)
    size = sum(b)
    check(0 < size < n, "Need both versions")
    stride = n + 1
    dp = [1] + [0] * size
    seen = 0
    for value, (u, v) in enumerate(zip(a, b, strict=True)):
        for _ in range(u + v):
            seen += 1
            for k in range(min(size, seen), max(0, size - n + seen) - 1, -1):
                if k:
                    dp[k] += dp[k - 1] << (value * stride)
    num = dp[-1]
    coef = []
    while num:
        coef.append(num & ((1 << stride) - 1))
        num >>= stride
    check(sum(coef) == comb(n, size), "Lost a subset")
    g = gcd(*coef)
    return tuple(c // g for c in coef), total(b)


def directional(arms, signal):
    # Unlike the original binary tests, gaps in the support can occur.
    pmf = (1,)
    observed = 0
    for u, v in arms:
        dist, k = subset(u, v)
        observed += k
        nonzero = [(i, n) for i, n in enumerate(dist) if n]
        joint = [0] * (len(dist) + len(pmf) - 1)
        for i, w in enumerate(pmf):
            if w:
                for j, c in nonzero:
                    joint[i + j] += w * c
        pmf = joint
    if signal < 0:
        pmf = pmf[::-1]
        observed = len(pmf) - 1 - observed
    den = sum(pmf)
    e = total(pmf)
    win = int(observed * den > e)
    tail = Fraction(sum(pmf[observed:]), den)
    chance = sum(n for j, n in enumerate(pmf) if j * den > e)
    best = Fraction(next(c for c in reversed(pmf) if c), den)
    event = (
        confirm.Test(0, (den - chance, chance), win)
        if chance
        else confirm.Test(0, (1,), 0)
    )
    return event, tail, best


def analyze(rows):
    ranks = {
        r["region"]: r["slot"] for r in decode((RESULTS / "ranks.csv").read_bytes())
    }
    motivating = {
        r["region"]
        for r in decode((RESULTS / "local.csv").read_bytes())
        if r["passes"] == "True"
    }
    check(
        {r["region"] for r in rows} == set(ranks) and len(rows) == len(ranks) == 236,
        "Unexpected context panel",
    )
    family = 4 * len(rows)
    events = {}
    local = []
    for r in rows:
        key = r["region"]
        m = int(r["complete"])
        signal = int(r["pilot"])
        check(
            0 <= m <= int(r["targets"]) <= 30 and abs(int(r["offset"])) > 32,
            "Invalid neighborhood",
        )
        usable = m >= 3 and signal != 0
        data = dict(
            region=key,
            slot=ranks[key],
            motivating=key in motivating,
            complete=m,
            scored=usable,
        )
        arms = []
        for side in SIDES:
            a, b = [tuple(map(int, r[side + "_" + k].split("|"))) for k in LABELS]
            check(
                len(a) == len(b) == m + 1 and min(sum(a), sum(b)) >= 8,
                "Incorrect denominator",
            )
            arms.append((a, b))
            data[side] = (total(b) / sum(b) - total(a) / sum(a)) / m if m else ""
        data["difference"] = (data["forward"] + data["reverse"]) / 2 if m else ""
        if usable:
            evt, tail, best = directional(arms, signal)
            events[key] = evt
            data.update(
                win=bool(evt.index),
                p=float(tail),
                adjusted=float(min(1, tail * family)),
                attainable=best * family <= Fraction(1, 20),
                passes=tail * family <= Fraction(1, 20),
            )
        local.append(data)
    deleted = ["none", "three"] + sorted(
        set(key.split("-")[0] for key in ranks), key=int
    )
    output = []
    for omit in deleted:
        subset_ = [
            r
            for r in local
            if r["scored"]
            and (
                not r["motivating"]
                if omit == "three"
                else r["region"].split("-")[0] != omit
            )
        ]
        panel = confirm.combine((events[r["region"]], 1) for r in subset_)
        output.append(
            dict(
                omit=omit,
                scored=len(subset_),
                wins=panel.index,
                expected=float(panel.expected),
                p=float(panel.tail(1)),
                attainable=sum(r["attainable"] for r in subset_),
                hits=sum(r["passes"] for r in subset_),
            )
        )
    return dict(
        context_local=encode(
            local, fields=list(dict.fromkeys(k for r in local for k in r))
        ),
        context_total=encode(output),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out and not args.cache:
        p.error("Need the original rows to export")
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    data = (
        encode(list(collect(args.cache)))
        if args.cache
        else (RESULTS / "context.csv").read_bytes()
    )
    tables = dict(context=data, **analyze(decode(data)))
    for key, blob in tables.items():
        path = (args.out or RESULTS) / (key + ".csv")
        if args.out:
            path.write_bytes(blob)
        else:
            check(blob == path.read_bytes(), "Unexpected data in " + key)
    print("\n".join(tables["context_total"].decode().splitlines()[:3]))


if __name__ == "__main__":
    main()
