"""Enumerate layouts allowed by each inferred nucleosome mask and TF count."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from statistics import fmean

import numpy as np
from scipy.sparse import csr_matrix

from activation.extract import SCHEDULE, require
from activation.tables import table
from . import alternate, availability_source as src, placement, select, spatial

PRIMARY = "flank"
REFIT = ("middle", PRIMARY)


@dataclass
class Universe:
    index: np.ndarray
    occupied: np.ndarray
    blocked: np.ndarray
    groups: np.ndarray
    member: csr_matrix
    count: np.ndarray
    possible: np.ndarray
    varying: np.ndarray
    layouts: np.ndarray
    observed: np.ndarray
    uniform: np.ndarray
    available: np.ndarray
    features: dict


@lru_cache(maxsize=4)
def enumerate_layouts(n):
    """An allowed pattern is a subset of sites outside the blocked mask."""
    require(2 <= n <= 8, "Layout size")
    v = np.arange(1 << n)
    exclude, tf = np.where((v[:, None] & v) == 0)
    require(len(tf) == 3**n, "Need all disjoint pairs of masks")
    index = np.full((len(v), len(v)), -1, dtype=int)
    index[exclude, tf] = np.arange(len(tf))
    k = alternate.count_map(n)[tf]
    _, groups = np.unique(exclude * (n + 1) + k, return_inverse=True)
    member = csr_matrix((np.ones(len(tf)), (np.arange(len(tf)), groups)))
    sizes = np.bincount(groups)
    _, design, adjacent = spatial.structure(n)
    a = adjacent[tf]
    lower = np.full(len(sizes), n, dtype=float)
    upper = np.zeros(len(sizes))
    np.minimum.at(lower, groups, a)
    np.maximum.at(upper, groups, a)
    unrestricted = spatial.tendency(n)[0][k]
    varying = upper[groups] > lower[groups]
    require(not (varying & ~unrestricted).any(), "Impossible adjacency variation")
    geo = (np.bincount(groups, weights=a) / sizes)[groups]
    base = k * (k - 1) / n
    require(
        np.max(abs(geo[exclude == 0] - base[exclude == 0])) < 1e-9, "Uniform baseline"
    )
    return Universe(
        index,
        tf,
        exclude,
        groups,
        member,
        k,
        unrestricted,
        varying,
        sizes[groups],
        a,
        base,
        geo,
        {key: x[tf] for key, x in design.items()},
    )


def load():
    """Every marginal TF count must agree with the independent source reduction."""
    other = alternate.extra()
    main = {i: select.timecourse(i) for i in (1, 2)}
    out = {}
    for row in src.stored():
        s, d, rep, t = (
            row["series"],
            row["design"],
            int(row["name_rep"]),
            int(row["level"]),
        )
        key = (s, d, rep, t)
        require(key not in out, "Duplicate joint library")
        expected = main[rep][d][SCHEDULE.index(t)] if s == "main" else other[key]
        n = int(expected.size).bit_length() - 1
        grid = enumerate_layouts(n)
        states, counts = zip(*src.cells(row))
        values = np.array(states)
        counts = np.array(counts)
        require(
            (counts > 0).all()
            and counts.sum() == int(row["molecules"])
            and np.array_equal(
                np.bincount(values[:, 0], weights=counts, minlength=1 << n), expected
            ),
            "Changed TF calls",
        )
        require((values >= 0).all() and values.max() < (1 << n), "Mask beyond reporter")
        require(
            ((values[:, 1] & values[:, 2]) == values[:, 1]).all()
            and ((values[:, 2] & values[:, 3]) == values[:, 2]).all()
            and ((values[:, 2] & values[:, 4]) == values[:, 2]).all(),
            "Non-nested overlap",
        )
        ids = grid.index[values[:, 1:], values[:, 0, None]]
        blocked = ids < 0
        if blocked.any():
            raise ValueError(
                f"Excluded and occupied simultaneously in {key}, totals by rule {counts @ blocked}"
            )
        out[key] = (n, ids, counts)
    require(len(out) == 456, "Incomplete joint archive")
    return out


def histogram(data, rule):
    n, ids, num = data
    grid = enumerate_layouts(n)
    return np.bincount(
        ids[:, src.RULES.index(rule)], weights=num, minlength=len(grid.groups)
    )


def metrics(h, u):
    size = int(h.sum())
    require(size > 0, "Empty group")
    eligible = float(h @ u.possible)
    flexible = float(h @ u.varying)
    change = float(h @ (u.observed - u.uniform) / size)
    predicted = float(h @ (u.available - u.uniform) / size)
    return dict(
        molecules=size,
        possible=int(eligible),
        flexible=int(flexible),
        any_blocked=float(h @ (u.blocked > 0) / size),
        fixed_layout=float(h @ (u.layouts == 1) / size),
        fixed_adjacent=float(1 - flexible / size),
        forced_given_choice=float(1 - flexible / eligible) if eligible else None,
        observed=float(h @ u.observed / size),
        uniform=float(h @ u.uniform / size),
        available=float(h @ u.available / size),
        excess=change,
        explained=predicted,
        remaining=change - predicted,
        share=predicted / change if change >= 0.02 else None,
    )


def account(samples):
    rows = []
    for (s, d, rep, t), data in samples.items():
        n = data[0]
        u = enumerate_layouts(n)
        for rule in src.RULES:
            h = histogram(data, rule)
            cuts = {"all": h}
            if n == 6 and s in ("main", "control") and t == 1440:
                cuts.update(
                    two_bound=h * (u.count == 2),
                    two_clear=h * (u.count == 2) * (u.blocked == 0),
                    two_blocked=h * (u.count == 2) * (u.blocked > 0),
                )
            for subset, count in cuts.items():
                if count.sum():
                    rows.append(
                        dict(
                            series=s,
                            design=d,
                            name_rep=rep,
                            level=t,
                            rule=rule,
                            subset=subset,
                            **metrics(count, u),
                        )
                    )
    return rows


def mean_metrics(rows):
    groups = defaultdict(list)
    for row in rows:
        if row["subset"] == "all":
            groups[
                tuple(row[k] for k in ("series", "level", "name_rep", "rule"))
            ].append(row)
    means = []
    for (s, t, r, k), d in sorted(groups.items()):
        require(
            len(d) == len({a["design"] for a in d}) == 12, "All 12 reporters required"
        )
        info = dict(series=s, level=t, name_rep=r, rule=k, n=len(d))
        for stat in (
            "any_blocked",
            "fixed_layout",
            "fixed_adjacent",
            "forced_given_choice",
            "observed",
            "uniform",
            "available",
            "excess",
            "explained",
            "remaining",
        ):
            info[stat] = (
                fmean(x[stat] for x in d)
                if all(x[stat] is not None for x in d)
                else None
            )
        info["share"] = (
            info["explained"] / info["excess"] if info["excess"] >= 0.02 else None
        )
        means.append(info)
    return means


def predictions(samples):
    out = []
    names = sorted({d for s, d, r, t in samples})
    for name, test, t, rule in product(names, (1, 2), placement.POINTS, REFIT):
        ref = samples["main", name, 3 - test, t]
        u = enumerate_layouts(ref[0])
        training = histogram(ref, rule)
        for scale in placement.SCALES:
            logs = {"uniform": -np.log2(u.layouts)}
            error = 0.0
            for model, x in u.features.items():
                logq, _, resid = spatial.fit_grouped(
                    training, x, u.groups, u.member, scale
                )
                logs[model] = logq
                error = max(error, resid)
            for series in placement.STUDIES:
                h = histogram(samples[series, name, test, t], rule)
                for subset, weights in (("all", h), ("variable", h * u.varying)):
                    require(weights.sum() > 0, "Unsupported evaluation subset")
                    losses = {
                        m: float(-v @ weights / weights.sum()) for m, v in logs.items()
                    }
                    out.append(
                        dict(
                            series=series,
                            design=name,
                            test=test,
                            train=3 - test,
                            level=t,
                            scale=scale,
                            rule=rule,
                            subset=subset,
                            molecules=int(weights.sum()),
                            max_gradient=error,
                            **losses,
                            neighbor_gain=losses["sites"] - losses["neighbors"],
                            pair_gain=losses["neighbors"] - losses["pairs"],
                        )
                    )
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    samples = load()
    rows = account(samples)
    totals = mean_metrics(rows)
    pred = predictions(samples)
    means = placement.average(
        pred,
        ("series", "level", "test", "scale", "rule", "subset"),
        ("uniform", "sites", "neighbors", "pairs", "neighbor_gain", "pair_gain"),
    )
    decision = []
    for rule, subset in product(REFIT, ("all", "variable")):
        d = [r for r in means if r["rule"] == rule and r["subset"] == subset]
        decision.extend(dict(rule=rule, subset=subset, **r) for r in placement.gains(d))
    for key, data in (
        ("available", rows),
        ("available_means", totals),
        ("restricted", pred),
        ("restricted_means", means),
        ("restricted_decision", decision),
    ):
        table(key, data, args.write, directory=select.RESULTS)
    for v in totals:
        if (
            v["series"] == "main"
            and v["level"] in placement.POINTS
            and v["rule"] == PRIMARY
        ):
            print(
                f"{v['level']:4} min  replicate {v['name_rep']}   fixed adjacency {v['fixed_adjacent']:6.2%}   excess {v['excess']:.4f}   residual {v['remaining']:.4f}"
            )
    for v in decision:
        if v["rule"] == PRIMARY and v["subset"] == "all":
            print(
                f"{v['minute']:4} min  {v['comparison']:14}   weakest gain main {v['lower_main']:+.4f}   passes {bool(v['useful'])}"
            )


if __name__ == "__main__":
    main()
