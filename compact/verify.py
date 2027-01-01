"""Independently check the exact enumeration with binary linear optimization."""

import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import coo_matrix

from .study import supports, targets, data, OUT, require


def solve(needs, quality, sites=False):
    opts = sorted(set().union(*needs.values()))
    if not opts:
        return 0, 0
    edge = {ij: k for k, ij in enumerate(opts)}
    n = len(opts)
    point = (
        {p: j + n for j, p in enumerate(sorted({a for e in opts for a in e}))}
        if sites
        else {}
    )
    size = n + len(point)
    # The multiplier makes a single extra readout more expensive than any
    # difference in original coverage. No lexicographic ordering is assumed.
    scale = sum(quality[p] for p in opts) + 1
    cost = ([0] * n + [1] * len(point)) if sites else [scale - quality[p] for p in opts]
    triples = []
    lower = []
    for group in needs.values():
        triples.extend((len(lower), edge[p], 1) for p in group)
        lower.append(1)
    if sites:
        for p, k in edge.items():
            for x in p:
                triples.extend(((len(lower), point[x], 1), (len(lower), k, -1)))
                lower.append(0)
    i, j, v = zip(*triples)
    matrix = coo_matrix((v, (i, j)), shape=(len(lower), size)).tocsc()
    solved = milp(
        cost,
        integrality=np.ones(size),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(matrix, lower, np.inf),
        options={"mip_rel_gap": 0.0},
    )
    require(solved.success and solved.mip_gap <= 1e-8, "No independent optimum")
    select = np.rint(solved.x).astype(int)
    require(
        np.all(matrix @ select >= lower) and set(select) <= {0, 1}, "Infeasible result"
    )
    require(abs(solved.fun - select @ cost) < 1e-4, "Nonintegral objective")
    chosen = {p for p, k in edge.items() if select[k]}
    require(all(g & chosen for g in needs.values()), "Missing witness")
    if sites:
        return int(select[n:].sum()), 0
    return len(chosen), sum(quality[p] for p in chosen)


def verify():
    rows = {
        (r["window"], int(r["cutoff"]), int(r["signed"])): r
        for r in data(OUT / "windows.csv")
    }
    labels = {}
    for r in data(OUT / "selected.csv.gz"):
        query = r["window"], int(r["cutoff"]), int(r["signed"])
        labels.setdefault(query, {})[int(r["left"]), int(r["right"])] = int(r["both"])
    n = 0
    for w, _, edges, quality in supports():
        for q in (10, 15, 20):
            for signed in (0, 1):
                uid = w, q, signed
                r = rows.pop(uid)
                needs = targets(edges, q, signed)
                chosen = labels.pop(uid, {})
                require(
                    len(chosen) == int(r["minimum"])
                    and all(g.intersection(chosen) for g in needs.values()),
                    "Incomplete display",
                )
                require(
                    solve(needs, quality) == (len(chosen), sum(chosen.values())),
                    f"Different optimum on {uid}",
                )
                require(
                    solve(needs, quality, True)[0] == int(r["minimum_positions"]),
                    f"Different site count on {uid}",
                )
                n += int(bool(needs))
    require(not labels and not rows, "Extra labels")
    print(
        f"Verified pair count, measured coverage tie-break and site count in all 660 panels. Checked {2 * n} nonempty binary programs."
    )


if __name__ == "__main__":
    verify()
