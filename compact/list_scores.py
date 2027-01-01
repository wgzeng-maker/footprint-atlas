"""Evaluate equal-size readout sets on original calls and a separate simulated target."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import log2
from statistics import mean
from .study import OUT, targets, supports
from .control_scores import METHODS
from .extra import further
from triage.flags import data, emit, require, unpack
from triage.direct import extras


NAMES = ("display", "coverage", "original", "totals", "peak", "matched")


def lists():
    groups = defaultdict(lambda: defaultdict(list))
    for r in data(OUT / "nominees.csv"):
        groups[r["window"]][r["method"]].append((int(r["left"]), int(r["right"])))
    require(
        len(groups) == 37
        and all(
            set(g) == set(NAMES) and len({len(v) for v in g.values()}) == 1
            for g in groups.values()
        ),
        "List sizes",
    )
    return groups


def balance():
    rows = data(OUT / "nominees.csv")
    by = {(r["window"], r["rank"]): r for r in rows if r["method"] == "display"}
    values = defaultdict(list)
    for r in rows:
        if r["method"] != "matched":
            continue
        d = by[r["window"], r["rank"]]

        def f(a):
            return [
                int(a["right"]) - int(a["left"]),
                log2(int(a["right"]) - int(a["left"])),
                100 * int(a["readable"]) / int(a["n"]),
                100 * int(a["lower"]) / 128,
                100 * int(a["higher"]) / 128,
            ]

        for name, y, z in zip(
            ("distance", "log_distance", "depth", "lower", "higher"),
            f(d),
            f(r),
            strict=True,
        ):
            values[name].append((y, z))
    for k, g in values.items():
        diff = [abs(a - b) for a, b in g]
        yield dict(
            feature=k,
            n=len(g),
            display=f"{mean(a for a, b in g):.6f}",
            matched=f"{mean(b for a, b in g):.6f}",
            mean_gap=f"{mean(diff):.6f}",
            maximum_gap=f"{max(diff):.6f}",
        )


def overlap(groups):
    needs = {
        w: targets(edges, 10, True)
        for w, n, edges, quality in supports()
        if w in groups
    }
    for panel in ("all", "R", "W"):
        windows = [k for k in groups if panel == "all" or k.startswith(panel)]
        for a, b in combinations(NAMES, 2):

            def total(tag):
                return sum(
                    bool(set(groups[k][tag]) & g)
                    for k in windows
                    for g in needs[k].values()
                )

            yield dict(
                panel=panel,
                first=a,
                second=b,
                overlap=sum(
                    len(set(groups[k][a]) & set(groups[k][b])) for k in windows
                ),
                budget=sum(len(groups[k][a]) for k in windows),
                targets=sum(len(needs[k]) for k in windows),
                first_shown=total(a),
                second_shown=total(b),
            )


def observed(groups, model):
    lookup = {
        (r["window"], int(r["left"]), int(r["right"])): r
        for r in data(OUT / ("nominees_" + model + ".csv"))
    }
    for w, g in groups.items():
        for name, pairs in g.items():
            cases = [lookup[w, i, j] for i, j in pairs]

            def mse(k):
                def error(z):
                    score = F(z[k])
                    if k == "product":
                        score /= 4096
                    if k == "direct":
                        score /= 64
                    return 10000 * (score - F(int(z["agree"]), int(z["readable"]))) ** 2

                return mean(map(error, cases))

            for a, b in METHODS:
                before, after = mse(a), mse(b)
                yield dict(
                    window=w,
                    chrom=cases[0]["chrom"],
                    model=model,
                    base=a,
                    method=name,
                    pairs=len(cases),
                    before=f"{float(before):.9f}",
                    after=f"{float(after):.9f}",
                    gain=f"{float(before - after):.9f}",
                )


def measured_summary(rows):
    by = defaultdict(dict)
    for r in rows:
        for panel in ("all", r["chrom"]):
            by[r["model"], r["base"], panel, r["method"]][r["window"]] = r
    for (model, base, panel, method), g in by.items():
        display = by[model, base, panel, "display"]
        require(g.keys() == display.keys(), "Different regions")
        d = [F(display[k]["gain"]) - F(r["gain"]) for k, r in g.items()]
        loo = [(sum(d) - x) / (len(d) - 1) for x in d]
        before, after, gain = [
            mean(F(r[k]) for r in g.values()) for k in ("before", "after", "gain")
        ]
        yield dict(
            model=model,
            base=base,
            panel=panel,
            method=method,
            regions=len(g),
            before=f"{float(before):.8f}",
            after=f"{float(after):.8f}",
            gain=f"{float(gain):.8f}",
            display_minus=f"{float(mean(d)):.8f}",
            display_wins=sum(x > 0 for x in d),
            ties=d.count(0),
            low_omit=f"{float(min(loo)):.8f}",
            high_omit=f"{float(max(loo)):.8f}",
        )


def simulated(groups):
    pool = extras(unpack())
    for w, g in groups.items():
        tags = sorted(
            t
            for k, t in pool
            if k == w and t != "WT" and "+" not in t and (k, "WT") in pool
        )
        for t in tags:
            p = int(t[1:-1])
            size = min(pool[w, t][0], pool[w, "WT"][0])
            for method, pairs in g.items():
                for i, j in pairs:
                    allowed = min(abs(i - p), abs(j - p)) > 5
                    if allowed:
                        n, x, y = further(pool, w, t, i, j)
                        require(n == size, "Unequal depth")
                        flag = x * y > 0 and 20 * min(abs(x), abs(y)) >= n
                    else:
                        x, y, flag = "", "", False
                    yield dict(
                        window=w,
                        edit=w + "-" + t,
                        method=method,
                        left=i,
                        right=j,
                        eligible=int(allowed),
                        n=size,
                        half1=x,
                        half2=y,
                        both=int(flag),
                    )


def simulated_summary(rows):
    by = defaultdict(lambda: defaultdict(list))
    for r in rows:
        by[r["method"], r["window"]][r["edit"]].append(r)
    results = defaultdict(dict)
    for (method, w), group in by.items():

        def score(z):
            return (
                F(40000 * z["half1"] * z["half2"], z["n"] ** 2)
                if z["eligible"]
                else F(0)
            )

        slots = sum(map(len, group.values()))
        valid = sum(r["eligible"] for g in group.values() for r in g)
        flagged = sum(any(r["both"] for r in g) for g in group.values())
        # All edits have the same slot count in a given region.
        value = mean(mean(map(score, g)) for g in group.values())
        results[method][w] = dict(
            edits=len(group),
            slots=slots,
            eligible=valid,
            flags=flagged,
            retained=F(valid, slots),
            rate=F(flagged, len(group)),
            product=value,
        )
    for method in NAMES:
        q = results[method]
        d = {w: results["display"][w]["product"] - r["product"] for w, r in q.items()}
        for w in ["all", *q]:
            g = list(q.values()) if w == "all" else [q[w]]
            yield dict(
                method=method,
                window=w,
                regions=len(g),
                **{
                    k: sum(r[k] for r in g)
                    for k in ("edits", "slots", "eligible", "flags")
                },
                **{
                    k: f"{float(mean(r[k] for r in g)):.7f}"
                    for k in ("retained", "rate", "product")
                },
                display_minus=f"{float(mean(d.values()) if w == 'all' else d[w]):.7f}",
            )


def run(write=False):
    groups = lists()
    observations = [r for tag in ("control", "tree") for r in observed(groups, tag)]
    future = list(simulated(groups))
    for name, z in (
        ("balance", balance()),
        ("overlap", overlap(groups)),
        ("windows", observations),
        ("scores", measured_summary(observations)),
        ("extras", future),
        ("signals", simulated_summary(future)),
    ):
        emit(
            "list_" + name + (".csv.gz" if name in ("extras", "windows") else ".csv"),
            z,
            write,
            OUT,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
