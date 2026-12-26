"""Can changes in the mixture of nearby patterns reproduce a downstream mean?"""

import argparse
from itertools import product
from statistics import mean

import numpy as np
from activation.extract import require
from activation.tables import table
from expression import source as costa
from expression.model import basis
from footprint_atlas.mixture import compare, COLUMNS
from . import controls, model, panel
from .run import OUT

NUMERIC = (
    "difference",
    "shared",
    "within",
    "unmatched",
    "sparse",
    "within_lo",
    "within_hi",
    "sparse30",
    "lo30",
    "hi30",
)


def observations(d, count, k):
    """Return pattern sizes and conditional means in code order."""
    p, y = d
    require(len(p) == len(y) == 1 << k and abs(p.sum() - 1) < 1e-12, "Summary size")
    for f, z in zip(p, y, strict=True):
        n = int(round(count * f))
        require(abs(n - count * f) < 1e-8, "Pattern size")
        yield n, (min(1.0, float(z)) if n else None)


def two(a, b, k):
    left, right = [observations(x.match[k], x.values["rows"], k) for x in (a, b)]
    return [(*u, *v) for u, v in zip(left, right, strict=True)]


def score(rows):
    a = compare(rows, 10)
    b = compare(rows, 30)
    require(
        abs(a["difference"] - a["within"] - a["unmatched"]) < 1e-10, "Decomposition"
    )
    return a | dict(
        compatible=int(a["compatible"]),
        sparse30=b["sparse"],
        lo30=b["within_lo"],
        hi30=b["within_hi"],
    )


def sums(rows):
    return dict(
        comparisons=len(rows),
        positive=sum(x["within"] > 0 for x in rows),
        forced=sum(not x["compatible"] for x in rows),
        **{k: mean(r[k] for r in rows) for k in NUMERIC},
    )


def by_reporter(data):
    out, aggregates, example = [], [], []
    for c, rep, m, k in product(model.ORDER, (1, 2), controls.RULES, (3, 7)):
        key = dict(contrast=c, rep=rep, method=m, width=k)
        z = {}
        for bg, n in panel.DESIGNS:
            a, b = [data[g, rep, m, bg, n] for g in model.CONTRASTS[c]]
            obs = two(a, b, k)
            r = score(obs)
            require(
                abs(r["difference"] - (a.values["down"] - b.values["down"])) < 1e-10,
                "Panel means",
            )
            out.append(dict(**key, background=bg, sites=n, **r))
            z[bg, n] = r
            if (c, rep, m, k, bg, n) == ("alpha6", 1, "gapped", 3, 0, 7):
                example = [
                    dict(zip(COLUMNS, (f"{j:03b}", *o), strict=True))
                    for j, o in enumerate(obs)
                ]
        for which, ns in (("high", controls.HIGH), ("zero", (0,))):
            subset = [z[g, n] for g, n in product(range(3), ns)]
            aggregates.append(dict(**key, subset=which, **sums(subset)))
    return out, aggregates, example


def project(hist, k):
    bits, _ = basis(11)
    # In the expression archive a protected call is one. Both axes here use marks.
    y = 7 - bits[:, :7].sum(axis=1)
    x = (1 - bits[:, 7 : 7 + k]) @ (1 << np.arange(k - 1, -1, -1))
    pop = np.bincount(x, weights=hist, minlength=1 << k)
    total = np.bincount(x, weights=hist * y, minlength=1 << k)
    return list(
        observations(
            (
                pop / pop.sum(),
                np.divide(total, 7 * pop, where=pop > 0, out=np.zeros_like(total)),
            ),
            int(pop.sum()),
            k,
        )
    )


def sorted_groups():
    h = costa.counts()
    source = {
        (m, r, d, g, k): project(hist, k)
        for (m, region, d, r, g), (_, hist) in h.items()
        if region == "promoter"
        for k in (3, 4)
    }
    out = []
    for m, r, a, b, k in product(
        costa.MODES, costa.REPS, costa.DOSES, costa.DOSES, (3, 4)
    ):
        left = source[m, r, a, "ON", k]
        right = source[m, r, b, "OFF", k]
        u = score([(*x, *y) for x, y in zip(left, right, strict=True)])
        out.append(dict(mode=m, rep=r, on=a, off=b, width=k, **u))
    return out


def analysis():
    profiles, _, _ = controls.prepare()
    out, avg, example = by_reporter(profiles)
    return dict(
        within=out, by_reporter=avg, example=example, sorted_within=sorted_groups()
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = analysis()
    for name, rows in data.items():
        table(name, rows, args.write, directory=OUT)
    print("Average contribution in percentage points within the same nearby pattern.")
    print("5-8 binding sites. Shared weight uses the smaller fraction of each pattern.")
    print("                 Three positions              Seven positions")
    print("Contrast        Overall   Same   Shared       Overall   Same   Shared")
    for c in model.ORDER:
        kept = [
            r
            for r in data["by_reporter"]
            if r["method"] == "gapped" and r["contrast"] == c and r["subset"] == "high"
        ]
        print(f"{c:<12}", end="")
        for k in (3, 7):
            x, y, z = (
                mean(r[name] for r in kept if r["width"] == k)
                for name in ("difference", "within", "shared")
            )
            print(f"   {100 * x:+6.2f} {100 * y:+6.2f}   {z:5.1%}   ", end="")
        print()


if __name__ == "__main__":
    main()
