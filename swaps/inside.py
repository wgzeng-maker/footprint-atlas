"""How useful is the same measured pairing in the other replicate for a group?"""

from collections import defaultdict
from itertools import product
from math import log, sqrt
from statistics import fmean
import argparse

from patches.tables import emit, data, require
from reuse.audit import estimate
from . import audit

MODELS = (
    "separate",
    "frozen",
    "matched",
    "peer_frozen",
    "peer_average",
    "peer_matched",
)


def margins(r, label):
    n, x, y, z = [
        int(r[label + "_" + k]) for k in ("readable", "left", "right", "joint")
    ]
    logratio = log(
        (2 * z + 1)
        * (2 * (n - x - y + z) + 1)
        / ((2 * (x - z) + 1) * (2 * (y - z) + 1))
    )
    return x / n, y / n, z / x, logratio


def fit(rows):
    predictions = []
    for group in rows:
        q = rows[group]
        s, t, v, r, b = group
        peers = rows[s, t, v, str(3 - int(r)), b]
        shared = [
            fmean(margins(j, k)[3] for j in peers.values()) for k in ("before", "after")
        ]
        require(len(q) == len(peers) == 9, "Expected all nine substitutions")
        for i, x in q.items():
            left, w, c, theta = margins(x, "before")
            m, y, d, _ = margins(x, "after")
            a, bb = [margins(peers[i], k)[3] for k in ("before", "after")]

            def forecast(f, g):
                return estimate(m, y, g) / m - estimate(left, w, f) / left

            p = dict(
                separate=y - w,
                frozen=estimate(m, y, theta) / m - c,
                matched=estimate(m, y, bb) / m - c,
                peer_frozen=forecast(a, a),
                peer_average=forecast(*shared),
                peer_matched=forecast(a, bb),
            )
            for k, value in dict(within=d - c, **p).items():
                if k != "peer_average":
                    audit.assert_equal(x, k, value)
            predictions.append(
                dict(
                    series=s,
                    level=t,
                    view=v,
                    rep=r,
                    background=b,
                    slot=i,
                    within=d - c,
                    n=min(int(x[k + "_left"]) for k in ("before", "after")),
                    **p,
                )
            )
    return predictions


def summarize(group):
    for model in MODELS:
        errors = [100 * (r[model] - r["within"]) for r in group]

        def follows(r):
            return int(r[model] * r["within"] > 0)

        yield dict(
            model=model,
            n=len(group),
            signs=sum(follows(r) for r in group),
            rmse=f"{sqrt(fmean(v * v for v in errors)):.6f}",
            mae=f"{fmean(map(abs, errors)):.6f}",
            minimum=min(r["n"] for r in group),
        )


def scores(z):
    by = defaultdict(list)
    for r in z:
        for scope, group, rep in product(
            ("all", "eighth" if r["slot"] == "8" else "other"),
            (r["series"], "all"),
            (r["rep"], "both"),
        ):
            by[scope, r["view"], group, rep].append(r)
    for (where, v, s, r), cases in sorted(by.items()):
        for result in summarize(cases):
            yield dict(series=s, rep=r, view=v, slots=where, **result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = defaultdict(dict)
    for r in data(audit.OUT / "course.csv.gz"):
        key = tuple(r[k] for k in ("series", "level", "view", "rep", "background"))
        require(r["slot"] not in rows[key], "Repeated reporter")
        rows[key][r["slot"]] = r
    z = fit(rows)
    require(len(z) == 3456, "Incomplete comparisons")
    emit("inside.csv", scores(z), args.write, audit.OUT)


if __name__ == "__main__":
    main()
