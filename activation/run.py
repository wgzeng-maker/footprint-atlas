"""Reproduce the descriptive kinetic fits, held forecasts and decision."""

from argparse import ArgumentParser
from collections import defaultdict

from . import drives
from .extract import require
from .forecast import predict, blind_control, all_intervals
from .measures import load, CONTROL
from .kinetics import replay
from .score import scoring, metrics, strata, evaluate, time_scores
from .support import differences, support, replicate_check, properties, increments
from .tables import table


def analysis(obs):
    x = blind_control(obs)
    out = defaultdict(list)
    # Both batches are produced before scoring. Within the first batch
    # one row's test label can be a different fold's training label.
    primary = {name: predict(x, name) for name in ("main", "control")}
    forecasts = all_intervals(x)
    for panel, (rows, params) in primary.items():
        out["forecasts"].extend(rows)
        out["training"].extend(params)
        results = scoring(obs, rows)
        out["outcomes"].extend(results)
        out["scores"].extend(metrics(obs, rows))
        groups = strata(results)
        out["strata"].extend(groups)
        out["decision"].append(evaluate(groups))
        out["properties"].append(properties(obs, rows))
        out["replicates"].extend(replicate_check(obs, panel))
        pairs = differences(obs, panel)
        out["comparisons"].extend(pairs)
        out["overlap"].extend(support(pairs))
        out["increments"].extend(increments(obs, rows))
        extra = drives.alternative(x, panel)
        require(
            all(a["mean"] == b["constant"] for a, b in zip(extra, rows, strict=True)),
            "Drive check",
        )
        out["alternative"].extend(extra)
        out["drive_scores"].extend(drives.evaluate(obs, extra))
    out["interval_forecasts"] = scoring(obs, forecasts)
    out["intervals"] = time_scores(out["interval_forecasts"])
    same = [
        r
        for r in out["interval_forecasts"]
        if (r["start_min"], r["end_min"]) == CONTROL
    ]
    require(same == out["outcomes"][: len(same)], "Primary interval changed")
    out["kinetics"], out["curves"] = replay(obs)
    return out


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument(
        "--write",
        action="store_true",
        help="Rebuild released tables instead of checking them",
    )
    args = p.parse_args()
    outputs = analysis(load())
    for name, rows in outputs.items():
        table(name, rows, args.write)
    print("Each panel holds 42 forecasts. Average error in percentage points")
    for decision in outputs["decision"]:
        panel = decision["panel"]
        scores = {
            r["model"]: r["mae_pp"] for r in outputs["scores"] if r["panel"] == panel
        }
        print(
            f"{panel:7}  baseline {scores['baseline']:.3f}   with clustering {scores['cluster']:.3f}   "
            f"mean binding equation {scores['constant']:.3f}"
        )
    print(
        "Both meet the rule"
        if all(x["passes"] for x in outputs["decision"])
        else "No follow-up on this predictor under the fixed rule"
    )


if __name__ == "__main__":
    main()
