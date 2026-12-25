"""Describe the comparisons that the reporter panel can actually support."""

from itertools import combinations, product

import numpy as np

from .extract import require
from .forecast import BASE, inputs, scaled, fitted, split
from .measures import REPS, SITES, BACKGROUNDS
from .score import outcome


def differences(obs, panel):
    """Count each same-size background comparison once per replicate."""
    out = []
    for r, n, (i, j) in product(REPS, SITES, combinations(BACKGROUNDS, 2)):
        a, b = (obs[panel, g, n, r, 120] for g in (i, j))
        early = a.p - b.p
        mean = a.x["mean"] - b.x["mean"]
        pair = a.x["excess"] - b.x["excess"]
        match = abs(early) <= 0.02 and abs(mean) <= 0.1
        later = obs[panel, i, n, r, 480].p - obs[panel, j, n, r, 480].p
        out.append(
            dict(
                panel=panel,
                rep=r,
                sites=n,
                bg_a=i,
                bg_b=j,
                mean_delta=mean,
                initial_delta_pp=100 * early,
                cluster_delta_pp=100 * pair,
                close=int(match),
                one_point=int(match and abs(pair) >= 0.01),
                two_points=int(match and abs(pair) >= 0.02),
                later_delta_pp=100 * later,
            )
        )
    return out


def support(pairs):
    out = []
    for mean, init in product((0.05, 0.1, 0.2), (1, 2, 4)):
        rows = [
            r
            for r in pairs
            if abs(r["mean_delta"]) <= mean and abs(r["initial_delta_pp"]) <= init
        ]

        def strong(threshold):
            return [r for r in rows if abs(r["cluster_delta_pp"]) >= threshold]

        def repeated(rows):
            def key(r):
                return r["sites"], r["bg_a"], r["bg_b"]

            both = set.intersection(
                *({key(r) for r in rows if r["rep"] == rep} for rep in REPS)
            )
            return len(both)

        out.append(
            dict(
                panel=pairs[0]["panel"],
                mean_limit=mean,
                initial_limit_pp=init,
                comparisons=len(pairs),
                close=len(rows),
                one_point=len(strong(1)),
                two_points=len(strong(2)),
                both_close=repeated(rows),
                both_one=repeated(strong(1)),
                both_two=repeated(strong(2)),
                at_least_four_sites=sum(r["sites"] >= 4 for r in strong(1)),
            )
        )
    return out


def replicate_check(obs, panel):
    groups = [(bg, n) for bg, n in product(BACKGROUNDS, SITES)]
    early = [obs[panel, bg, n, r, 120] for r in REPS for bg, n in groups]
    late = [obs[panel, bg, n, r, 480] for r in REPS for bg, n in groups]
    stat = []
    for feature, values in (
        ("mean_count", [v.x["mean"] for v in early]),
        ("cluster_pp", [100 * v.x["excess"] for v in early]),
        ("initial_pp", [100 * v.p for v in early]),
        ("later_pp", [100 * v.p for v in late]),
    ):
        a, b = np.asarray(values).reshape(2, -1)
        diff = abs(a - b)
        stat.append(
            dict(
                panel=panel,
                feature=feature,
                designs=len(groups),
                pearson=np.corrcoef(a, b)[0, 1],
                median_abs_gap=np.median(diff),
                mean_abs_gap=diff.mean(),
                max_abs_gap=diff.max(),
                mean_rep2_minus_rep1=(b - a).mean(),
            )
        )
    return stat


def increments(obs, rows):
    """Resolve the ridge update into a fitted slope and an input discrepancy.

    This is an algebraic check on the primary comparison before clipping, not
    an additional prediction model.
    """
    out = []
    panel = rows[0]["panel"]
    for bg, rep in product(BACKGROUNDS, REPS):
        held = [r for r in rows if r["rep"] == rep and r["bg"] == bg]
        bgs, reps = split(panel, bg, rep)
        train = [obs["main", g, n, r, 120] for g, n, r in product(bgs, SITES, reps)]
        target = np.array([obs["main", o.bg, o.n, o.rep, 480].p - o.p for o in train])
        x = scaled(inputs(train, BASE), len(train))
        c = inputs(train, ("excess",)).ravel()
        # Schur complement of the last column of the ridge normal equations.
        alpha = (c @ (target - fitted(x, target))) / (c @ (c - fitted(x, c)) + c.var())
        delta = np.array([f["excess"] - f["cluster_from_baseline"] for f in held])
        change = np.array([f["cluster"] - f["baseline"] for f in held])
        error = np.array([outcome(obs, f) - f["baseline"] for f in held])
        pre = np.array([f["baseline"] for f in held])
        require(np.all((pre > 0) & (pre < 1)), "Clipped baseline")
        require(
            np.allclose(
                np.clip(pre + alpha * delta, 0, 1), pre + change, atol=1e-10, rtol=0
            ),
            "Ridge identity",
        )
        out.append(
            dict(
                panel=panel,
                bg=bg,
                rep=rep,
                rows=len(held),
                slope=alpha,
                above_expected=int(sum(delta > 0)),
                below_target=int(sum(error > 0)),
                moved_down=int(sum(change < 0)),
                clipped=int(sum((pre + alpha * delta < 0) | (pre + alpha * delta > 1))),
                excess_residual_pp=100 * delta.mean(),
                target_minus_baseline_pp=100 * error.mean(),
                prediction_change_pp=100 * change.mean(),
            )
        )
    return out


def properties(obs, rows):
    panel = rows[0]["panel"]
    observed = np.array([r["excess"] for r in rows])
    approx = np.array([r["cluster_from_baseline"] for r in rows])
    early = [obs[panel, r["bg"], r["sites"], r["rep"], 120] for r in rows]
    depth = [o.molecules for o in early]
    later = [obs[panel, r["bg"], r["sites"], r["rep"], 480].molecules for r in rows]
    return dict(
        panel=panel,
        cases=len(rows),
        early_molecules=sum(depth),
        late_molecules=sum(later),
        min_early=min(depth),
        median_early=np.median(depth),
        max_early=max(depth),
        min_cluster_pp=100 * min(observed),
        median_cluster_pp=100 * np.median(observed),
        max_cluster_pp=100 * max(observed),
        positive=int(sum(observed > 0)),
        median_jackknife_se_pp=100 * np.median([o.x["pair_jack"] for o in early]),
        held_cluster_r2=1 - np.mean((observed - approx) ** 2) / np.var(observed),
        held_cluster_mae_pp=100 * np.mean(abs(observed - approx)),
    )
