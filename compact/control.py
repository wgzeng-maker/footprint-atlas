"""Calibrate agreement on measured originals from the other chromosome. No held-region outcomes in the inputs."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
import numpy as np

from footprint_atlas import data, pairs
from pairing import features, study
from triage.flags import data as read, require, emit
from .study import OUT

METHODS = ("product", "direct", "profile", "paired", "controls", "combined")


@dataclass
class Dataset:
    x: np.ndarray
    layout: dict
    y: np.ndarray
    names: list
    raw: np.ndarray


def sample(w, nonlinear=False):
    grid = w.positions["WT"]
    a = w.predictions["WT"][:64]
    ij = np.triu_indices(len(grid), 1)
    obs = pairs.counts(w.measured["WT"], ij)
    use = obs.sum(axis=1) >= 20
    i, j = ij[0][use], ij[1][use]
    obs = obs[use]
    require(len(obs) > 0, "No training or test outcomes")
    y = (obs[:, 0] + obs[:, 3]) / obs.sum(axis=1)
    d, x, columns = features.features(grid, a, (i, j))
    # Replace the two-molecule target feature and its interactions. All
    # profile and spatial controls retain their earlier implementation.
    p = a.mean(0)
    individual = p[i] * p[j] + (1 - p[i]) * (1 - p[j])
    direct = (a[:, i] == a[:, j]).mean(0)
    x[:, -3:] = np.column_stack(
        [direct, direct * np.exp(-d / 80), direct * np.exp(-d / 300)]
    )
    layout = {k: columns[k] for k in METHODS[2:]}
    require(
        not np.isin(columns["profile"], np.arange(x.shape[1] - 3, x.shape[1])).any(),
        "Feature overlap",
    )
    if nonlinear:
        from pairing.trees import matrix

        region = features.Region(w.name, "", grid, (i, j), d, x, columns, {})
        x, layout = matrix(region, (a.sum(0) + 1) / 66)
        require(np.array_equal(x[:, -1], direct), "Wrong direct agreement")
    return Dataset(
        x,
        layout,
        y,
        list(zip(grid[i].tolist(), grid[j].tolist(), strict=True)),
        np.column_stack([individual, direct]),
    )


def moments(s):
    x, y, n = s.x, s.y, len(s.y)
    return study.Moments(x.mean(0), x.T @ x / n, y.mean(), y @ x / n)


def fit(blocks, chrom):
    # First pass stores per-window moments, not a stack of all pair features.
    records = {}
    for w in blocks:
        if w.name[0] == "W":
            s = sample(w)
            records[w.name] = moments(s)
    fits = {}
    for target in study.CHROMS:
        training = [v for k, v in records.items() if chrom[k] != target]
        require(
            len(training) == (40 if target == "chr8" else 60),
            "Unexpected chromosome count",
        )
        fits[target] = np.column_stack(
            [study.coefficients(training, s.layout[k]) for k in METHODS[2:]]
        )
    return fits


def predict(s, coeff):
    calibrated = np.clip(s.x @ coeff[1:] + coeff[0], 0, 1)
    return np.column_stack([s.raw, np.round(calibrated, 6)])


def by_window(windows, chrom, short):
    fits = fit(windows, chrom)
    for w in windows:
        s = sample(w)
        key = w.name
        forecast = predict(s, fits[chrom[key]])
        yield from evaluate(key, chrom[key], s, short[key], forecast)


def evaluate(key, chrom, s, short, forecast):
    errors = 10000 * (forecast - s.y[:, None]) ** 2
    take = [idx for idx, p in enumerate(s.names) if p in short]
    require(
        len(take) == len(short),
        "An archived display does not meet the depth requirement",
    )
    for subset, values in [("grid", errors), ("display", errors[take])]:
        if len(values):
            yield (
                "scores",
                dict(
                    window=key,
                    chrom=chrom,
                    scope=subset,
                    pairs=len(values),
                    **{
                        k: f"{v:.8f}"
                        for k, v in zip(METHODS, values.mean(0), strict=True)
                    },
                ),
            )
            yield (
                "absolute",
                dict(
                    window=key,
                    chrom=chrom,
                    scope=subset,
                    pairs=len(values),
                    **{
                        k: f"{v:.8f}"
                        for k, v in zip(METHODS, np.sqrt(values).mean(0), strict=True)
                    },
                ),
            )
    for idx in take:
        i, j = s.names[idx]
        r = short[i, j]
        require(
            int(r["agree"]) / int(r["readable"]) == s.y[idx],
            "Different measured target",
        )
        yield (
            "forecast",
            dict(
                window=key,
                left=i,
                right=j,
                **{
                    k: f"{v:.6f}"
                    for k, v in zip(METHODS[2:], forecast[idx, 2:], strict=True)
                },
            ),
        )


def run(write=False, runner=by_window, prefix="control"):
    blocks = list(data.files("archive"))
    chrom = {
        r["window"]: r["region"].split(":")[0]
        for r in read(OUT.parents[1] / "support/provenance/recount.csv")
    }
    require(
        set(chrom.values()) == set(study.CHROMS) and len(chrom) == len(blocks) == 110,
        "Invalid mapping",
    )
    short = defaultdict(dict)
    for r in read(OUT / "original_pairs.csv"):
        if r["depth"] == "64":
            short[r["window"]][int(r["left"]), int(r["right"])] = r
    out = defaultdict(list)
    for tag, row in runner(blocks, chrom, short):
        out[tag].append(row)
    require(
        len(out["scores"]) == 147 and len(out["forecast"]) == 78, "Incomplete display"
    )
    emit(prefix + "_absolute.csv", out["absolute"], write, OUT)
    emit(prefix + "_windows.csv", out["scores"], write, OUT)
    emit(prefix + "_pairs.csv", out["forecast"], write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
