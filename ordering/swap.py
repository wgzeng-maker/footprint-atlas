"""Hold the fitted scores fixed while changing probes, and compare against a simple flank rule."""

import argparse
from collections import defaultdict
from itertools import product
from statistics import mean

from activation.extract import require
from activation.tables import table
from . import flanks as f
from . import RESULTS
from .reporters import METHODS, SAMPLES, TIMES, WIDTHS


def loss_limits(score, lo, hi):
    """Best and worst absolute error for an interval containing the true rate."""
    return max(0, lo - score, score - hi), max(abs(lo - score), abs(hi - score))


def improvement(target, rival, model):
    lo, hi = loss_limits(target, *rival)
    a, b = loss_limits(target, *model)
    return (lo - b, hi - a)


def evaluate(a, b=None):
    def value(key):
        return a[key] if b is None else a[key] - b[key]

    def interval(name):
        if b is None:
            return a[name + "_low"], a[name + "_high"]
        return a[name + "_low"] - b[name + "_high"], a[name + "_high"] - b[
            name + "_low"
        ]

    target = value("tf")
    scores = {
        k: abs(value(k) - target)
        for k in (*f.MODELS, "broken", *f.PROBES, "one_product", "two_product")
    }
    scores["linked"] = scores["product"] - scores["full"]
    scores["fixed_link"] = scores["one_product"] - scores["one_open"]
    for base, choice in (("inner", "full"), ("edges", "one_open")):
        x, y = improvement(target, interval(base), interval(choice))
        scores[choice + "_gain_low"] = x
        scores[choice + "_gain_high"] = y
    return scores


def fit_models(data):
    return {
        (m, v, n): {
            name: f.fit(
                [
                    s
                    for (w, _, b, _, series, r, method, layout), s in data.items()
                    if w != n
                    and b
                    and (series, r) == SAMPLES[0]
                    and (m, v) == (method, layout)
                ],
                name,
                0.1,
            )
            for name in f.MODELS
        }
        for m, v, n in product(METHODS, f.LAYOUTS, WIDTHS)
    }


def calculate(data, params, method, train, layout, n, t, b, j, s, r):
    tag = (n, t, b, j)
    sample = data[*tag, s, r, method, layout]
    fit = params[method, train, n]
    row = f.detailed(sample, fit, data[*tag, *SAMPLES[0], method, layout])
    for name, rule in (("one_product", "one_open"), ("two_product", "two_open")):
        row[name] = float(sample.x["product"] @ f.RULES[rule])
    if j == 1:
        frozen = data[*tag, s, r, method, "nearest"]
        require(
            f.point(frozen, fit) == f.point(sample, fit),
            "Different values on identical probes",
        )
    return row


def run():
    data = f.prepare()
    params = fit_models(data)
    summary = []
    for m, train, layout, (s, r) in product(METHODS, f.LAYOUTS, f.LAYOUTS, SAMPLES[1:]):
        samples = defaultdict(lambda: defaultdict(list))
        for n, t in product(WIDTHS, TIMES):
            for j in range(1, n + 1):
                a, b = [
                    calculate(data, params, m, train, layout, n, t, k, j, s, r)
                    for k in (1, 2)
                ]
                d = max(
                    max(
                        data[n, t, k, j, s, r, m, "nearest"].tag[z]
                        for z in ("left", "right")
                    )
                    for k in (1, 2)
                )
                strata = ["all", "near" if d <= 10 else "far"]
                if j == 1:
                    strata.append("first")
                for name in strata:
                    samples["difference", name][n, t].append(evaluate(a, b))
                    samples["levels", name][n, t].extend((evaluate(a), evaluate(b)))
        for (endpoint, group), blocks in samples.items():
            item = dict(
                method=m,
                train=train,
                layout=layout,
                series=s,
                rep=r,
                metric=endpoint,
                group=group,
                designs=len(blocks),
                observations=sum(map(len, blocks.values())),
            )
            summary.append(dict(**item, **f.summarize(list(blocks.values()))))
    require(len(summary) == 192, "Missing cross-comparisons")
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = run()
    table("swap", rows, args.write, RESULTS)
    keys = (
        "inner",
        "outer",
        "product",
        "full",
        "one_open",
        "fixed_link",
        "full_gain_low",
        "full_gain_high",
    )
    print(
        "Gapped, equal weight to each of the three checks. Scores and gains in points."
    )
    print(*keys)
    for train, layout in product(f.LAYOUTS, f.LAYOUTS):
        for group in ("all", "first", "near", "far"):
            selected = [
                z
                for z in rows
                if z["metric"] == "difference"
                and (z["method"], z["train"], z["layout"], z["group"])
                == ("gapped", train, layout, group)
            ]
            print(
                train,
                layout,
                group,
                selected[0]["observations"],
                *(round(100 * mean(y[k] for y in selected), 2) for k in keys),
            )


if __name__ == "__main__":
    main()
