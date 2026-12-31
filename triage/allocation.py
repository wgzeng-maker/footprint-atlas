"""Diagnose regional quotas, equal budgets and which alternate letter was tried first."""

import argparse
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction as F
from .flags import OUT, data, emit, require, ENDPOINTS

METHODS = ("loss", "absolute", "alpha", "all", "motif")


def source(choices, method):
    if method == "absolute":
        return min(choices, key=lambda r: (-abs(Decimal(r["loss"])), r["edit"]))
    return next(
        r for r in choices if r[method if method == "alpha" else "first"] == "1"
    )


def priority(group, method):
    if method == "all":
        return (max(F(r["first16"]) for r in group),)
    chosen = source(group, method)
    if method == "motif":
        return int(chosen["prior"]), Decimal(chosen["loss"])
    return (F(chosen["first16"]),)


def bill(groups, method, keys):
    n = len(groups)
    windows = len({w for w, p in groups})
    m = sum(map(len, groups.values()))
    pilot = 0 if method == "motif" else 16 * ((m if method == "all" else n) + windows)
    follow = 128 * (sum(len(groups[key]) for key in keys) + len({w for w, p in keys}))
    return pilot, follow


def choose(groups, method, policy, limit):
    order = sorted(
        sorted(groups), key=lambda k: priority(groups[k], method), reverse=True
    )
    qty = Counter(w for w, p in order)
    counts = Counter()
    picked = set()
    for key in order:
        if policy == "regions" and 2 * counts[key[0]] >= qty[key[0]]:
            continue
        if policy == "global" and len(picked) == limit:
            break
        if (
            policy == "fixed_draws"
            and sum(bill(groups, method, picked | {key})) > limit
        ):
            break
        picked.add(key)
        counts[key[0]] += 1
    return picked


def report(groups, flags, original, method, policy, picked):
    first = {k: source(r, method)["edit"] for k, r in groups.items()}
    calls = {a["edit"]: k for k, r in groups.items() for a in r}
    changed = sum(first[k] != source(r, "loss")["edit"] for k, r in groups.items())
    targets = {x for x in calls if int(flags[x]["pair10"]) > 0}
    previous = {x for x, k in calls.items() if k in original}
    selected = {x for x, k in calls.items() if k in picked}
    fixed = {x for x in targets if x != source(groups[calls[x]], "loss")["edit"]}
    held = (
        {x for x in targets if first[calls[x]] != x}
        if method not in ("all", "motif")
        else (targets if method == "motif" else set())
    )
    p, f = bill(groups, method, picked)
    more = {k: sum(int(flags[x][k]) > 0 for x in selected) for k in ENDPOINTS}
    return dict(
        method=method,
        policy=policy,
        swaps=changed,
        locations=len(picked),
        windows=len({w for w, i in picked}),
        versions=len(selected),
        pilot=p,
        follow=f,
        draws=p + f,
        **more,
        primary_alt=len(fixed & selected),
        unpiloted=len(held),
        unpiloted_kept=len(held & selected),
        recovered=len(targets & (selected - previous)),
        lost=len(targets & (previous - selected)),
    )


def run(write=False):
    groups = defaultdict(list)
    for r in data(OUT / "pilots.csv"):
        if r["window"].startswith("R"):
            groups[r["window"], int(r["offset"])].append(r)
    flags = {r["edit"]: r for r in data(OUT / "flags.csv.gz")}
    original = choose(groups, "loss", "regions", None)
    total = sum(bill(groups, "loss", original))
    metrics = []
    detail = [
        dict(edit=r["edit"], flag=int(int(flags[r["edit"]]["pair10"]) > 0))
        for items in groups.values()
        for r in items
    ]
    for method in METHODS:
        for policy in ("regions", "global", "fixed_draws"):
            chosen = choose(
                groups,
                method,
                policy,
                total if policy == "fixed_draws" else len(original),
            )
            if policy == "fixed_draws":
                require(sum(bill(groups, method, chosen)) <= total, "Overspent")
            else:
                require(len(chosen) == len(original), "Unequal position budget")
            metrics.append(report(groups, flags, original, method, policy, chosen))
            keep = {r["edit"] for k in chosen for r in groups[k]}
            for r in detail:
                r[f"{method}_{policy}"] = int(r["edit"] in keep)
    emit("allocation.csv", metrics, write, OUT)
    emit("decisions.csv", detail, write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
