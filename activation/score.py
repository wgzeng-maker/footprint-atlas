"""Join predictions to held outcomes only after generating all forecasts."""

from itertools import groupby
from operator import itemgetter
import numpy as np

from .extract import require
from .forecast import ID
from .measures import REPS, SITES, BACKGROUNDS


def outcome(obs, r):
    panel, g, n, rep, _, end = (r[k] for k in ID)
    return obs[panel, g, n, rep, end].p


def scoring(obs, predictions):
    result = []
    for r in predictions:
        y = outcome(obs, r)
        left = 100 * (r["baseline"] - y)
        right = 100 * (r["cluster"] - y)
        result.append(
            {k: r[k] for k in ID}
            | dict(
                target=y,
                baseline=r["baseline"],
                cluster=r["cluster"],
                baseline_error_pp=left,
                cluster_error_pp=right,
                gain_pp=abs(left) - abs(right),
            )
        )
    return result


def metrics(obs, predictions):
    y = np.array([outcome(obs, r) for r in predictions])
    keys = list(predictions[0])
    first = keys.index("baseline")
    scores = []
    for k in keys[first:]:
        err = 100 * (np.array([r[k] for r in predictions]) - y)
        scores.append(
            dict(
                panel=predictions[0]["panel"],
                model=k,
                rows=len(y),
                mae_pp=abs(err).mean(),
                rmse_pp=np.sqrt(np.mean(err**2)),
                bias_pp=err.mean(),
                median_ae_pp=np.median(abs(err)),
                max_ae_pp=max(abs(err)),
            )
        )
    return scores


def gain(rows, group="all", level="all"):
    panel, _, _, _, start, end = (rows[0][k] for k in ID)
    a, b = np.array(
        [[abs(row[k + "_error_pp"]) for row in rows] for k in ("baseline", "cluster")]
    )
    diff = a - b
    require(a.mean() > 0, "Primary error must be nonzero for relative change")
    return dict(
        panel=panel,
        start_min=start,
        end_min=end,
        group=group,
        level=level,
        rows=len(rows),
        baseline_pp=a.mean(),
        cluster_pp=b.mean(),
        gain_pp=diff.mean(),
        relative_pct=100 * diff.mean() / a.mean(),
        wins=int(sum(diff > 1e-10)),
        losses=int(sum(diff < -1e-10)),
        rmse_gain_pp=np.sqrt((a**2).mean()) - np.sqrt((b**2).mean()),
    )


def strata(rows):
    require(len(rows) == 42, "Expected all held predictions for one panel")
    result = [gain(rows)]
    for k, levels in (("rep", REPS), ("bg", BACKGROUNDS), ("sites", SITES)):
        for v in levels:
            result.append(gain([r for r in rows if r[k] == v], k, v))
    for v in SITES:
        result.append(gain([r for r in rows if r["sites"] != v], "omit", v))
    for bg in BACKGROUNDS:
        for rep in REPS:
            result.append(
                gain(
                    [r for r in rows if r["bg"] == bg and r["rep"] == rep],
                    "fold",
                    f"bg{bg}_r{rep}",
                )
            )
    return result


def evaluate(summary):
    overall = summary[0]

    def subgroup(group):
        return [r["gain_pp"] for r in summary if r["group"] == group]

    checks = dict(
        half_point=overall["gain_pp"] >= 0.5,
        ten_percent=overall["relative_pct"] >= 10,
        both_reps=min(subgroup("rep")) > 0,
        two_backgrounds=sum(x > 0 for x in subgroup("bg")) >= 2,
        no_reversal=min(subgroup("omit")) >= 0,
    )
    return dict(
        panel=overall["panel"],
        **{k: int(v) for k, v in checks.items()},
        passes=int(all(checks.values())),
    )


def time_scores(rows):
    return [
        gain(list(g)) for _, g in groupby(rows, key=itemgetter("start_min", "end_min"))
    ]
