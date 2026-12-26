"""Small-data replay of calibration and paired loss differences by region."""

from math import isclose, sqrt
from statistics import fmean
from argparse import ArgumentParser
from pathlib import Path
from .tables import OUT, data, emit, require
from .evaluate import done


def avg(rows, key):
    return fmean(float(r[key]) for r in rows)


def training(rows):
    x = avg(rows, "mean")
    y = avg(rows, "response")
    v = avg(rows, "mean2") - x * x
    slope = (avg(rows, "product") - x * y) / v if v > 1e-15 else 0.0
    z = avg(rows, "curve")
    w = min(1.0, max(0.0, avg(rows, "slope") / z)) if z else 0.0
    return dict(weight=w, constant=y, slope=slope, intercept=y - slope * x)


def gaps(records, coefficients):
    for family in ("short", "long"):
        for panel, n in (("initial", 44), ("additional", 39)):
            rows = [r for r in records if r["family"] == family and r["panel"] == panel]
            require(
                n == len(rows) == len({r["region"] for r in rows}), "Location panel"
            )
            if panel == "initial":
                for key, value in training(rows).items():
                    require(
                        isclose(value, float(coefficients[family][key]), abs_tol=1e-8),
                        "Fit changed",
                    )
            for r in rows:
                for endpoint, other in (("low", "high"), ("high", "low")):
                    checked = {
                        "shuffle_gap": float(r["shuffled_" + endpoint])
                        - float(r["observed_" + other]),
                        "profile_gap": float(r["independent"])
                        - float(r["shuffled_" + other]),
                        "total_gap": float(r["independent"])
                        - float(r["observed_" + other]),
                    }
                    for k, x in checked.items():
                        require(
                            isclose(x, float(r[k + "_" + endpoint]), abs_tol=1e-10),
                            "Incorrect gap",
                        )
            keys = (
                "observed_low",
                "observed_high",
                "shuffled_low",
                "shuffled_high",
                "independent",
                "both_certain",
                "shuffle_gap_low",
                "shuffle_gap_high",
                "profile_gap_low",
                "profile_gap_high",
                "total_gap_low",
                "total_gap_high",
            )
            yield done(
                family=family,
                panel=panel,
                n=n,
                spans=sum(int(r["spans"]) for r in rows),
                **{k: avg(rows, k) for k in keys},
                tiny=sum(float(r["max_shift"]) < 0.001 for r in rows),
            )


def compare(records):
    for family in ("short", "long"):
        for goal in ("frequency", "difference"):
            for name in ("independent", "common", "mean", "calibrated", "constant"):
                rows = [
                    r
                    for r in records
                    if r["panel"] == "additional"
                    and r["goal"] == goal
                    and r["family"] == family
                    and r["baseline"] == name
                ]
                require(
                    len(rows) == len({r["region"] for r in rows}) == 39, "Check set"
                )
                for r in rows:
                    x, y = float(r["low"]), float(r["high"])
                    require(
                        x <= y + 1e-13
                        and isclose(
                            (x + y) / 2,
                            float(r["other"]) - float(r["mix"]),
                            abs_tol=1e-10,
                        ),
                        "Loss mismatch",
                    )
                omit = [
                    [r for r in rows if r["region"].split("-")[0] != j]
                    for j in ("1", "3", "6")
                ]
                low, high = avg(rows, "low"), avg(rows, "high")
                worst = min(avg(q, "low") for q in omit)
                yield done(
                    family=family,
                    goal=goal,
                    baseline=name,
                    mix_rmse=sqrt(avg(rows, "mix")),
                    other_rmse=sqrt(avg(rows, "other")),
                    low=low,
                    high=high,
                    wins=sum(float(r["low"]) > 0 for r in rows),
                    losses=sum(float(r["high"]) < 0 for r in rows),
                    omit_chr_low=worst,
                    omit_chr_high=max(avg(q, "high") for q in omit),
                    meets=int(low > 0 and worst > 0),
                )


def replay(directory, write):
    records = data(directory / "placements.csv")
    coeffs = {r["family"]: r for r in data(directory / "coefficients.csv")}
    loss = data(directory / "losses.csv")
    require(len(loss) == 1660 and len(records) == 166, "Partial results")
    emit("gaps.csv", gaps(records, coeffs), write, directory)
    emit("performance.csv", compare(loss), write, directory)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--results", type=Path, default=OUT)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    replay(args.results, args.write)
