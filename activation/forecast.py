"""Forecast only. No test outcome is an argument to a fitted rule."""

from itertools import product
import numpy as np
from scipy.optimize import least_squares
from .extract import SCHEDULE, require
from .measures import BACKGROUNDS, REPS, SITES, CONTROL
from .kinetics import binding, active, fitting_shape

DESIGN = ("n", "initial")
MEAN = DESIGN + ("mean",)
BASE = MEAN + ("frac", "mean2", "ind2", "any_ind")
SITES_ONLY = BASE + tuple(f"site{i}" for i in range(1, 9))
EXPECTED = tuple(f"expected{i}" for i in range(9))
DEVIATION = tuple(f"deviation{i}" for i in range(9))
PRIMARY = ("baseline", "cluster")
ID = ("panel", "bg", "sites", "rep", "start_min", "end_min")


def inputs(rows, columns):
    return np.array(
        [
            [
                o.n if field == "n" else o.p if field == "initial" else o.x[field]
                for field in columns
            ]
            for o in rows
        ],
        dtype=float,
    )


def scaled(x, fit_count, block=False):
    """Apply training centering and scaling to the training and test rows."""
    train = x[:fit_count]
    centered = x - train.mean(axis=0)
    denom = train.std(axis=0)
    if block:
        denom = np.sqrt(denom @ denom)
    # A column constant on training has no learned weight.
    return centered / np.where(denom > 1e-12, denom, 1.0)


def fitted(x, y, penalty=1.0):
    """Predict from training-centered x. The first len(y) rows are training."""
    a = x[: len(y)]
    weights = np.linalg.solve(
        a.T @ a + penalty * np.eye(a.shape[1]), a.T @ (y - y.mean())
    )
    return y.mean() + x @ weights


def ridge(train, y, test, full=True):
    """Target the change in promoter fraction. Predictions are absolute fractions."""
    rows = train + test
    m = len(train)
    init = inputs(rows, ("initial",)).ravel()
    delta = y - init[:m]

    def columns(names, block=False):
        return scaled(inputs(rows, names), m, block)

    def predict(x, penalty=1.0):
        return np.clip(init[m:] + fitted(x, delta, penalty)[m:], 0, 1)

    a = columns(BASE)
    c = inputs(rows, ("excess",))
    z = scaled(c, m)
    augmented = np.column_stack([a, z])
    predictions = dict(baseline=predict(a), cluster=predict(augmented))
    if not full:
        return predictions, {}
    site = columns(SITES_ONLY)
    expected = np.column_stack([a, columns(EXPECTED, True)])
    known = fitted(a, c[:m, 0]).reshape(-1, 1)
    predictions.update(
        persist=init[m:],
        usual_change=np.clip(init[m:] + delta.mean(), 0, 1),
        design=predict(columns(DESIGN)),
        mean=predict(columns(MEAN)),
        each_site=predict(site),
        each_cluster=predict(np.column_stack([site, z])),
        predictable=predict(np.column_stack([a, scaled(known, m)])),
        residual=predict(np.column_stack([a, scaled(c - known, m)])),
        counts_ind=predict(expected),
        counts_full=predict(np.column_stack([expected, columns(DEVIATION, True)])),
    )
    for name in ("zero_extra", "diff3", "diff4", "adjacent"):
        predictions[name] = predict(np.column_stack([a, columns((name,))]))
    for label, penalty in (("light", 0.1), ("strong", 10.0)):
        predictions[f"baseline_{label}"] = predict(a, penalty)
        predictions[f"cluster_{label}"] = predict(augmented, penalty)
    return predictions, {"cluster_from_baseline": known[m:, 0]}


def two_rates(train, y, test, end, shape=None, drive="mean"):
    """Estimate two effective rates within a training fold, for this interval."""
    rows = train + test
    start = train[0].minute / 60
    stop = end / 60
    initial, mean = inputs(rows, ("initial", drive)).T
    if drive in ("ind2", "pair2"):
        # Convert the mean probability per pair to the expected number of
        # occupied pairs. Only the exploratory constant-drive checks use this.
        mean = mean * np.array([row.n * (row.n - 1) / 2 for row in rows])
    require(
        shape is None or drive == "mean", "Shape is defined only for mean occupancy"
    )

    def propagate(pair, where):
        on, off = pair
        p = initial[where]
        mu = mean[where]
        if shape is None:
            rate = off + on * mu
            return p + (on * mu / rate - p) * (-np.expm1(-(stop - start) * rate))
        plateau = mu / binding(start, *shape)
        return active(start, stop, p, plateau, *shape, on, off)

    # Optimize only on training observations. Rates are nuisance parameters.
    fits = [
        least_squares(
            lambda z: propagate(z, slice(len(train))) - y,
            guess,
            bounds=(1e-9, 2.0),
            ftol=1e-11,
            xtol=1e-11,
            gtol=1e-11,
        )
        for guess in ((0.01, 0.1), (0.1, 0.5))
    ]
    fit = min(fits, key=lambda v: v.cost)
    require(fit.success, "Kinetic fit failed")
    return propagate(fit.x, slice(len(train), None)), fit.x


def split(panel, bg, rep):
    require(
        panel in ("main", "control") and bg in BACKGROUNDS and rep in REPS, "Bad fold"
    )
    bgs = tuple(b for b in BACKGROUNDS if b != bg)
    reps = (3 - rep,) if panel == "main" else REPS
    return bgs, reps


def fold(obs, panel, bg, rep, interval=CONTROL, full=True):
    """Only the withheld early readout is requested for any test design."""
    bgs, reps = split(panel, bg, rep)
    a, b = interval
    require(a < b and (not full or interval == CONTROL), "Invalid interval")
    train = [obs["main", g, n, r, a] for g, n, r in product(bgs, SITES, reps)]
    y = np.array([obs["main", o.bg, o.n, o.rep, b].p for o in train])
    test = [obs[panel, bg, n, rep, a] for n in SITES]
    predicted, aux = ridge(train, y, test, full)
    params = {}
    if full:
        shape, _ = fitting_shape(obs, bgs, reps)
        params = dict(
            panel=panel,
            bg=bg,
            rep=rep,
            training=len(train),
            half_h=shape[0],
            amplitude=shape[1],
        )
        for name, curve in (("constant", None), ("rising", shape)):
            predicted[name], (on, off) = two_rates(train, y, test, b, curve)
            params[f"{name}_on"] = on
            params[f"{name}_off"] = off
        aux.update(
            initial=np.array([row.p for row in test]),
            mean_count=inputs(test, ("mean",)).ravel(),
            excess=inputs(test, ("excess",)).ravel(),
        )
    out = []
    for i, o in enumerate(test):
        ident = (panel, bg, o.n, rep, a, b)
        forecasts = {k: v[i] for k, v in predicted.items()}
        require(all(0 <= f <= 1 for f in forecasts.values()), "Invalid prediction")
        out.append(
            dict(zip(ID, ident, strict=True))
            | {k: v[i] for k, v in aux.items()}
            | forecasts
        )
    return out, params


def predict(obs, panel, interval=CONTROL, full=True):
    """Compute a panel before joining any of its predictions to outcomes."""
    predictions, params = [], []
    for bg, rep in product(BACKGROUNDS, REPS):
        forecast, p = fold(obs, panel, bg, rep, interval, full)
        predictions.extend(forecast)
        if full:
            params.append(p)
    require(len({tuple(r[k] for k in ID) for r in predictions}) == 42, "Test set")
    return predictions, params


def blind_control(obs):
    return {
        key: ob
        for key, ob in obs.items()
        if ob.series == "main" or ob.minute == CONTROL[0]
    }


def all_intervals(obs):
    only_main = {k: v for k, v in obs.items() if k[0] == "main"}
    rows = []
    for a, b in zip(SCHEDULE, SCHEDULE[1:]):
        forecasts, _ = predict(only_main, "main", (a, b), False)
        rows.extend(forecasts)
    return rows
