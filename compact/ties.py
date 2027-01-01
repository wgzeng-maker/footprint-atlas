"""Sensitivity to every minimum display in R and to losing readable pairs in R and W."""

import argparse
from fractions import Fraction as F
from itertools import combinations
from math import prod
from statistics import median
from triage.flags import emit, require, unpack
from triage.direct import extras
from .extra import further, again
from .study import OUT, exact, supports, targets


def choices(needs, display, quality):
    """Enumerate subsets only after fixing the *size* and the possible/required sets."""
    required = display.required
    flexible = display.possible - required
    left = len(display.selected) - len(required)
    masks = {
        p: sum(1 << k for k, g in enumerate(needs.values()) if p in g)
        for p in display.possible
    }
    full = (1 << len(needs)) - 1
    fixed = 0
    for p in required:
        fixed |= masks[p]
    found = []
    for optional in combinations(sorted(flexible), left):
        mask = fixed
        for p in optional:
            mask |= masks[p]
        if mask == full:
            found.append(required.union(optional))
    require(
        found
        and frozenset.union(*found) == display.possible
        and frozenset.intersection(*found) == required,
        "Different set of minimums",
    )
    best = min(found, key=lambda g: (-sum(quality[p] for p in g), sorted(g)))
    require(
        tuple(sorted(best)) == display.selected,
        "Coverage preference or last tie differs",
    )
    return found


def rates(full, observed, n, display):
    pairs = full.intersection(display)

    def best(g):
        p = min(g, key=lambda p: (-observed[p], p))
        return p, observed[p]

    (i, j), x = best(pairs)
    (k, t), y = best(full)
    require(0 <= x <= y <= n, "Invalid readability")
    return dict(
        original=n, chosen=x, chosen_i=i, chosen_j=j, full=y, full_i=k, full_j=t
    )


def score(rows, group):
    items = [r for r in rows if r["edit"].startswith(group)]

    def rates(key):
        return [F(r[key], r["original"]) for r in items]

    d = dict(
        group=group,
        targets=len(items),
        lost=sum(r["chosen"] < r["full"] for r in items),
    )
    for k in ("chosen", "full"):
        group_rates = rates(k)
        d[k + "_half"] = sum(x >= F(1, 2) for x in group_rates)
        d[k + "_three_quarters"] = sum(x >= F(3, 4) for x in group_rates)
        d[k + "_twenty"] = sum(r[k] >= 20 for r in items)
        d[k + "_median"] = str(median(group_rates))
        d[k + "_lowest"] = str(min(group_rates))
    return d


def run(write=False):
    pool = extras(unpack())
    summaries = []
    details = []
    readable = []
    for w, n, links, quality in supports():
        needs = targets(links, 10, True)
        display = exact(needs, quality)
        for (k, s), g in needs.items():
            readable.append(
                dict(edit=k, sign=s, **rates(g, quality, n, display.selected))
            )
        if w[0] != "R":
            continue
        alternatives = choices(needs, display, quality)
        later = {}
        for (k, s), pairs in needs.items():
            tag = k.split("-")[1]
            values = {p: again(further(pool, w, tag, *p), s) for p in pairs}
            evaluable = {v[0] != "" for v in values.values()}
            require(len(evaluable) == 1, "Unequal follow-up eligibility")
            if True in evaluable:
                later[k, s] = values
        for h, scope in enumerate(("pooled", "halves")):
            passing = {
                t: {p for p, v in values.items() if v[h]} for t, values in later.items()
            }

            def count(options):
                return sum(not pairs.isdisjoint(options) for pairs in passing.values())

            totals = [count(g) for g in alternatives]
            each = []
            for (k, s), pairs in passing.items():
                hits = sum(not pairs.isdisjoint(g) for g in alternatives)
                each.append(
                    dict(
                        window=w,
                        edit=k,
                        sign=s,
                        scope=scope,
                        displays=len(alternatives),
                        hits=hits,
                        chosen=int(not pairs.isdisjoint(display.selected)),
                        pairs=len(pairs),
                    )
                )
            details.extend(each)
            out = dict(
                window=w,
                scope=scope,
                displays=len(alternatives),
                evaluable=len(later),
                every=sum(r["hits"] == r["displays"] for r in each),
                minimum=min(totals),
                chosen=count(display.selected),
                maximum=max(totals),
                possible=sum(r["hits"] > 0 for r in each),
                all_pairs=sum(bool(v) for v in passing.values()),
                expected=str(F(sum(totals), len(alternatives))),
            )
            require(
                out["every"]
                <= out["minimum"]
                <= out["chosen"]
                <= out["maximum"]
                <= out["possible"]
                <= out["all_pairs"],
                "Inconsistent display rates",
            )
            summaries.append(out)
    totals = []
    for scope in ("pooled", "halves"):
        rows = [r for r in summaries if r["scope"] == scope]
        d = dict(scope=scope, displays=prod(r["displays"] for r in rows))
        for k in (
            "evaluable",
            "every",
            "minimum",
            "chosen",
            "maximum",
            "possible",
            "all_pairs",
        ):
            d[k] = sum(r[k] for r in rows)
        d["expected"] = str(sum(F(r["expected"]) for r in rows))
        totals.append(d)
    require(
        [(d["evaluable"], d["chosen"], d["all_pairs"]) for d in totals]
        == [(75, 37, 51), (75, 31, 42)],
        "Unexpected additional results",
    )
    for name, rows in (
        ("ties", totals),
        ("ties_windows", summaries),
        ("ties_directions", details),
        ("readability", [score(readable, k) for k in "RW"]),
        ("readable_pairs", readable),
    ):
        emit(name + ".csv", rows, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
