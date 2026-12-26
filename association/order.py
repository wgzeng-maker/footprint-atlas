"""Remove dependence on an arbitrary division of the 128 later model predictions."""

from collections import defaultdict
import argparse
import numpy as np
from activation.tables import table
from footprint_atlas import data, effects
from footprint_atlas.core import check, distance
from footprint_atlas.design import grid, Settings
from . import cheap, dense, compare, design


def components(x, y, pos):
    check(len(x) == len(y) == 192, "Expected 192 draws")
    i, j = np.triu_indices(len(pos), 1)
    mask = pos[j] - pos[i] >= compare.NEAR
    i, j = i[mask], j[mask]
    check(len(i) > 0, "No pair")
    # Restrict workspace independently of the total number of site pairs.
    out = np.zeros((2, 35))
    for t in range(0, len(i), 1024):
        ij = i[t : t + 1024], j[t : t + 1024]
        div = effects.divisions(*(effects.tables(v[64:], ij, 8) for v in (x, y)))
        out[0] += div.squared.sum(1)
        out[1] += div.weight.sum(1)
    return out * (1e8 / len(i) / effects.DENOMINATOR**2)


def selections():
    weights = {}
    for r in design.read(compare.OUT / "dense_regions.csv"):
        if r["guard"] != "common":
            continue
        wt = {}
        if r["kept"]:
            wt.update({s: 1.0 for s in r["kept"].split("|")})
        if r["boundary"] == "*":
            wt = {"*": int(r["k"]) / int(r["edits"])}
        elif r["boundary"]:
            tags = r["boundary"].split("|")
            wt.update({s: (int(r["k"]) - len(wt)) / len(tags) for s in tags})
        k = int(r["k"])
        check("*" in wt or np.isclose(sum(wt.values()), k), "Screen weights")
        weights[r["window"], r["budget"], r["method"]] = (wt, k, r)
    return weights


def window(w, weights, extra):
    p = w.positions["WT"]
    tags = sorted(t for t in w.edits if len(w.edits[t]) == 1)
    mask = distance(p, [w.edits[t][0] for t in tags]) > 5
    edits = [w.key(t) for t in tags]
    pilot = []
    estimates = []
    later = []
    for tag in tags:
        x, y = [w.predictions[t][:, mask] for t in ("WT", tag)]
        pilot.append(cheap.mae(x[48:64], y[48:64]))
        estimates.append(components(x, y, p[mask]))
    for tag in w.edits:
        if (w.name, tag) in extra:
            g = grid(w, tag, Settings())
            u, v = extra.pop((w.name, tag))
            later.append(
                components(u[:192, g.wt[g.mask]], v[:192, g.alt[g.mask]], g.retained)
            )
    if later:
        yield "extra", "all", len(later), np.mean(later, axis=0)
    if w.name.startswith("R"):
        budgets = ("one", "tenth", "quarter")
    else:
        budgets = ("one",)
    for budget in budgets:
        k = weights[w.name, budget, "sites"][1]
        for method in (*dense.DEPTH, "last16"):
            if method == "last16":
                if not w.name.startswith("R"):
                    continue
                select = dense.selection(np.array(pilot), k)
            else:
                scores, _, r = weights[w.name, budget, method]
                select = np.array([scores.get(e, scores.get("*", 0)) for e in edits])
            num, den = np.einsum("i,ijk->jk", select / k, np.asarray(estimates))
            if method != "last16":
                check(
                    all(
                        abs(actual - float(r[key])) < 1e-7
                        for actual, key in ((num[0], "numerator"), (den[0], "weight"))
                    ),
                    "Recount on original split",
                )
            yield budget, method, k, np.array([num, den])


def summarize(all_results):
    rows = defaultdict(list)
    for (name, budget, method), (k, numden) in all_results.items():
        if budget == "extra":
            panels = ["additional"]
        elif name.startswith("W"):
            panels = ["W"]
        else:
            panels = ["R"]
            if name != "R01":
                panels.append("no_R01")
            if name not in ("R00", "R01"):
                panels.append("R02_on")
        for panel in panels:
            rows[panel, budget, method].append((name, k, numden))
    for (panel, budget, method), group in sorted(rows.items()):
        arr = np.array([v for _, _, v in group])
        a, b = arr.mean(2).T
        ratios = 1e4 * arr[:, 0].sum(0) / arr[:, 1].sum(0)
        leave = 1e4 * (a.sum() - a) / (b.sum() - b)
        yield dict(
            panel=panel,
            budget=budget,
            method=method,
            windows=len(a),
            selected=sum(k for _, k, _ in group),
            num=float(a.mean()),
            weight=float(b.mean()),
            squared=float(1e4 * a.sum() / b.sum()),
            first=float(ratios[0]),
            divisions_positive=int((ratios > 0).sum()),
            division_min=float(min(ratios)),
            division_max=float(max(ratios)),
            wins=int((a > 0).sum()),
            leave_low=float(min(leave)),
            leave_high=float(max(leave)),
            omitted_low=group[int(np.argmin(leave))][0],
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    extra = compare.extras()
    weights = selections()
    all_results = {}
    rows = []
    for w in data.files("archive"):
        for budget, method, k, mat in window(w, weights, extra):
            all_results[w.name, budget, method] = k, mat
            n, d = mat
            check(min(d) > 0, "No usable weight")
            rows.append(
                dict(
                    window=w.name,
                    budget=budget,
                    method=method,
                    k=k,
                    num=float(n.mean()),
                    weight=float(d.mean()),
                    first=float(n[0] / d[0] * 1e4),
                    squared=float(n.mean() / d.mean() * 1e4),
                    divisions_positive=int((n > 0).sum()),
                    division_min=float(min(n / d) * 1e4),
                    division_max=float(max(n / d) * 1e4),
                )
            )
        if w.name in ("R04", "R09", "W49", "W99"):
            print("Completed", w.name, flush=True)
    check(not extra, "Incomplete additional panel")
    summary = list(summarize(all_results))
    table("order_regions", rows, args.write, directory=compare.OUT)
    table("order", summary, args.write, directory=compare.OUT)
    for r in summary:
        if r["budget"] in ("extra", "tenth") or (
            r["panel"] == "W"
            and r["method"] in ("uniform", "sites", "sites16", "mean_d", "original")
        ):
            print(
                r["panel"],
                r["method"],
                r["divisions_positive"],
                r["wins"],
                r["omitted_low"],
                *(
                    round(r[k], 3)
                    for k in (
                        "first",
                        "squared",
                        "division_min",
                        "division_max",
                        "leave_low",
                    )
                ),
            )


if __name__ == "__main__":
    main()
