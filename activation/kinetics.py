"""Published response shape and descriptive fits, kept separate from forecasts."""

from functools import lru_cache
from math import log
import numpy as np
from scipy.optimize import curve_fit

from .extract import SCHEDULE, require
from .measures import REPS


def binding(t, half, amplitude):
    return 1.0 - amplitude * np.exp(-np.asarray(t) * log(2) / half)


@lru_cache(maxsize=6)
def nodes(count):
    a, b = np.polynomial.legendre.leggauss(count)
    return (a + 1) * 0.5, b * 0.5


def active(start, end, p0, plateau, half, amplitude, on, off, order=64):
    """Propagate the *inactive* fraction by its integrating factor.

    The only integral needed is scalar. Compute its nonpositive exponent
    directly to avoid overflow and test against a separate ODE solver.
    """
    t0, t1, y, m = np.broadcast_arrays(
        *map(lambda x: np.asarray(x, float), (start, end, p0, plateau))
    )
    require(
        np.all(t1 >= t0) and half > 0 and 0 <= amplitude <= 1 and min(on, off) >= 0,
        "Invalid rate or interval",
    )
    a, w = nodes(order)
    scaled = (t1 - t0)[..., None]
    u = scaled * a
    rate = log(2) / half

    def exp_tail(length):
        area = (
            length
            - amplitude
            * np.exp(-rate * (t1[..., None] - length))
            * (-np.expm1(-rate * length))
            / rate
        )
        return np.exp(-off * length - on * m[..., None] * area)

    return 1 - (
        (1 - y) * exp_tail(scaled)[..., 0] + off * (t1 - t0) * (exp_tail(u) @ w)
    )


def time_grid(literal=False):
    return np.array([t / 60 if t != 1 or literal else 0.0 for t in SCHEDULE])


def fitting_shape(obs, bgs, reps, end_minute=2880, literal=False):
    # Each replicate-normalized curve has equal weight in this fit.
    times = time_grid(literal)
    norm = []
    for b in bgs:
        for rep in reps:
            for n in range(5, 9):
                x = [obs["main", b, n, rep, q].x["mean"] for q in SCHEDULE]
                ref = x[SCHEDULE.index(end_minute)]
                require(ref > 0, "Zero normalization")
                norm.extend(v / ref for v in x)
    popt, pcov = curve_fit(
        binding,
        np.tile(times, len(norm) // len(times)),
        np.asarray(norm),
        p0=(2, 0.5),
        bounds=((0.01, 0.0), (120.0, 1.0)),
        ftol=1e-12,
        xtol=1e-12,
        gtol=1e-12,
    )
    return tuple(popt), np.sqrt(np.diag(pcov))


def r2(observed, predicted):
    y = np.asarray(observed)
    return 1.0 - ((y - predicted) ** 2).sum() / ((y - y.mean()) ** 2).sum()


def replay(obs):
    """Reference reconstruction. No values fitted here enter the forecast."""
    output = []
    fits = []
    panel = [(n, q, r) for n in range(1, 9) for q in SCHEDULE for r in REPS]
    measured = [obs["main", 0, n, r, q] for n, q, r in panel]
    y = np.array([x.p for x in measured])
    x = np.array([o.x["mean"] for o in measured])
    # Vary the normalization of the binding fit and the size of the input
    # given to the promoter equation independently.
    for tag, shape_end, prom_end, literal, fixed in (
        ("methods", 2880, 2880, False, False),
        ("notebook", 1440, 1440, True, False),
        ("mixed", 2880, 1440, True, False),
        ("caption", 2880, 2880, False, True),
        ("caption24", 1440, 1440, True, True),
    ):
        t = time_grid(literal)
        tt = np.tile(np.repeat(t, 2), 8)
        if fixed:
            half, amplitude = 2.1, 0.52
        else:
            (half, amplitude), se = fitting_shape(obs, (0,), REPS, shape_end, literal)
        m = np.array(
            [
                np.mean([obs["main", 0, n, rep, prom_end].x["mean"] for rep in REPS])
                for n, _, _ in panel
            ]
        )

        def response(z, on, off):
            return active(t[0], z, 0.02, m, half, amplitude, on, off)

        if fixed:
            on, off = 0.11, 0.16
            errors = [None] * 4
        else:
            (on, off), cov = curve_fit(
                response,
                tt,
                y,
                p0=(0.02, 0.12),
                bounds=((0.0, 0.0), (1.0, 1.0)),
                ftol=1e-12,
                xtol=1e-12,
                gtol=1e-12,
            )
            errors = [*se, *np.sqrt(np.diag(cov))]
        pred_mu = m * binding(tt, half, amplitude)
        p = response(tt, on, off)
        # Conventional R2 puts the observations in the denominator.
        fits.append(
            dict(
                fit=tag,
                shape_ref_h=shape_end // 60,
                promoter_ref_h=prom_end // 60,
                first_min=round(t[0] * 60),
                half_h=half,
                amplitude=amplitude,
                on=on,
                off=off,
                ratio=on / off,
                half_se=errors[0],
                amplitude_se=errors[1],
                on_se=errors[2],
                off_se=errors[3],
                binding_r2=r2(x, pred_mu),
                promoter_r2=r2(y, p),
                reversed_r2=r2(p, y),
                mae_pp=100 * abs(y - p).mean(),
            )
        )
        for (n, q, r), mu, z, mu_hat, yhat in zip(panel, x, y, pred_mu, p, strict=True):
            output.append(
                dict(
                    fit=tag,
                    sites=n,
                    minute=q,
                    rep=r,
                    mean=mu,
                    mean_fit=mu_hat,
                    active=z,
                    active_fit=yhat,
                )
            )
    return fits, output
