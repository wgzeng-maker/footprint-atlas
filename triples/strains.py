"""What is still testable in the B6 and CAST comparison after fixing every pair?"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from math import isclose, log, prod

from activation.tables import table
from footprint_atlas.core import check
from pairing import laws, ordering
from pairing.strains import forecasts, observe
from visibility.records_io import LIBS, VERSIONS
from . import margins as m
from .study import RESULTS
from . import ordering as products

RULES = ("primary", "strict", "additional")


def pooled_prob(models):
    a, b = models
    return laws.exact_weights(
        [Fraction(x, sum(a)) + Fraction(y, sum(b)) for x, y in zip(a, b, strict=True)]
    )


def independent(groups, weights, trial):
    """A second enumeration allocates the pooled histograms directly."""
    a, b = groups
    other = laws.distribution(a, b, *weights, "pair")
    check(
        trial.configurations == other.count == trial.law.count,
        "Two-table count differs",
    )
    for key in ("observed", "information", "inverse"):
        check(
            isclose(getattr(other, key), getattr(trial.law, key), abs_tol=1e-10),
            "Conditional score disagrees",
        )


def exact(trials, cap=50000):
    """Exact joint likelihood ordering when there are few distinct factors."""
    items = [d for d in trials if d.law.changes]
    if prod(len(d.factors) for d in items) > cap:
        return {}
    h = Counter({1: 1})
    actual = 1
    for d in items:
        g = Counter()
        for u, n in h.items():
            for m0, v in d.factors:
                g[u * v] += n * m0
        h = g
        actual *= d.actual
    a = sum(h.values())
    b = sum(k * v for k, v in h.items())
    size = a
    good = 0
    for k in sorted(h, reverse=True):
        accept = min(size, h[k] * 20)
        good += accept * k
        size -= accept
        if not size:
            break
    check(actual in h and size == 0, "Invalid likelihood ranking")
    return dict(
        power=good / (20 * b),
        tail=sum(n for k, n in h.items() if k >= actual) / a,
        reverse=sum(k * n for k, n in h.items() if k <= actual) / b,
        lr=log(a * actual / b),
    )


def report(trials):
    ls = [t.law for t in trials]
    out = ordering.summarize(ls, resolution=60000)
    small = exact(trials)
    brute = products.summarize(trials)
    check(
        not small or small == brute,
        "Two-list likelihood and direct enumeration disagree",
    )
    out["exact"] = int(bool(brute))
    if brute:
        check(
            isclose(brute["lr"], out["log_lr"], abs_tol=1e-9),
            "Exact likelihood disagrees",
        )
        for name, klo, khi in (
            ("power", "numeric_low", "numeric_high"),
            ("tail", "tail_low", "tail_high"),
            ("reverse", "reverse_low", "reverse_high"),
        ):
            z = brute[name]
            check(
                out[klo] - 1e-8 <= z <= out[khi] + 1e-8,
                "Exact calculation outside numerical bracket",
            )
            out[klo] = out[khi] = z
        check(
            brute["power"] <= out["decimal_upper"] + 1e-12,
            "Power exceeds integer ceiling",
        )
    out["tables_vary"] = sum(t.configurations > 1 for t in trials)
    out["variable_totals"] = out["groups"] - out["unique"]
    out["max_count"] = max(t.configurations for t in trials)
    out["mean_log_lr"] = out["log_lr"] / len(ls)
    return out


def run(regions, rule):
    by = defaultdict(dict)
    records = []
    libs = (2, 3) if rule == "additional" else (0, 1)
    for region, cols, models in regions:
        weights = tuple(laws.exact_weights(w) for w in models)
        shared = pooled_prob(weights)
        choice = m.choose(weights)
        tables = []

        def add(task, lib, variant, trial, omitted=None, readers=0):
            check((region.k, variant, lib) not in by[task, lib], "Duplicate comparison")
            by[task, lib][region.k, variant, lib] = trial
            law = trial.law
            records.append(
                dict(
                    selection=rule,
                    task=task,
                    library=lib,
                    locus=region.k,
                    version=variant,
                    omit=None if omitted is None else omitted + 1,
                    reads=readers,
                    configurations=trial.configurations,
                    distinct_totals=law.count,
                    varying=int(law.changes),
                    log_lr=law.observed,
                    information=law.information,
                )
            )

        for j in libs:
            name = LIBS[j]
            h = observe(region, cols, j, rule == "strict")[:2]
            tables.append(h)
            n = sum(map(sum, h))
            for i, (hist, label) in enumerate(zip(h, VERSIONS, strict=True)):
                for key, prob, order in [
                    ("pattern", weights[i], 2),
                    ("shared", shared, 2),
                    ("other", weights[1 - i], 2),
                    ("fourth", weights[i], 3),
                ]:
                    add(
                        key,
                        name,
                        label,
                        m.absolute(hist, prob, order),
                        readers=sum(hist),
                    )
            full = m.difference([h], weights)
            independent(h, weights, full)
            if rule == "primary":
                check(full.configurations == 1, "Earlier strict allocation changed")
            add("contrast", name, "both", full, readers=n)
            add(
                "contrast_fourth",
                name,
                "both",
                m.difference([h], weights, 3),
                readers=n,
            )
            for k in range(4):
                p = tuple(m.project(w, k) for w in weights)
                t = tuple(m.project(x, k) for x in h)
                one = m.difference([t], p)
                independent(t, p, one)
                add("omit" + str(k + 1), name, "both", one, k, n)
                if k == choice:
                    add("chosen", name, "both", one, k, n)
        if rule != "additional":
            n = sum(sum(h) for pair in tables for h in pair)
            add("borrow", "common", "both", m.difference(tables, weights), readers=n)
            p = tuple(m.project(w, choice) for w in weights)
            t = [tuple(m.project(x, choice) for x in h) for h in tables]
            add("borrow_chosen", "common", "both", m.difference(t, p), choice, n)

    for key in dict.fromkeys(k for k, n in by if n != "common"):
        for j in libs:
            by[key, "pooled"].update(by[key, LIBS[j]])
    summaries = []
    for (key, lib), group in by.items():
        info = report(list(group.values()))
        summaries.append(dict(selection=rule, task=key, library=lib, **info))
        if lib in ("pooled", "common"):
            print(
                f"{rule:11} {key:16} {info['tables_vary']:3d} tables vary, {info['varying']:3d} scores vary, log ratio {info['log_lr']:+.5f}, upper {info['decimal_upper']:.4f}, power {info['numeric_low']:.4f} to {info['numeric_high']:.4f}, tail {info['tail_low']:.4f} to {info['tail_high']:.4f}",
                flush=True,
            )
    return summaries, records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    regions = list(forecasts())
    overview = []
    groups = []
    for label in RULES:
        rows, items = run(regions, label)
        overview.extend(rows)
        groups.extend(items)
    table("strain_tests", overview, args.write, RESULTS)
    table("strain_groups", groups, args.write, RESULTS)


if __name__ == "__main__":
    main()
