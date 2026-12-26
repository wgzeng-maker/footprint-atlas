"""Score the original mouse pair distribution at fixed measured margins."""

import argparse
from itertools import product
from math import comb, log, log2, sqrt
from statistics import fmean
import numpy as np

from patches.tables import data, emit, require
from . import predict, audit

NAMES = ("independent", "constant", "distance", "margins", "paired", "raw")
COUNTS = {"constant": 1, "distance": 4, "margins": 10, "paired": 11}
BASELINE = "margins"


def law(cells):
    """Unnormalized log mass at independence, centered on the actual overlap."""
    a, b, c, d = cells[:4]
    shifts = range(-min(a, d), min(b, c) + 1)
    ref = comb(c + d, d) * comb(a + b, b)
    return {k: log(comb(c + d, d + k) * comb(a + b, b - k) / ref) for k in shifts}


def features(r, h, draws, count):
    a, b, c, d = h[:4]
    n = a + b + c + d
    left, right = (c + d) / n, (b + d) / n
    i, j = int(r["left"]), int(r["right"])
    gap = log2((j - i) / 60)
    x, y, z, v = predict.bits(
        draws[r["window"]]["WT"], i, j, None if count == 192 else "pooled"
    )
    require(
        x + y + z + v == count and n == int(r["both"]) and c + d == int(r["n"]),
        "Invalid margins",
    )
    return (
        1.0,
        gap,
        max(0.0, gap + 1),
        max(0.0, gap - 1),
        2 * left - 1,
        2 * right - 1,
        2 * abs(left - right) - 1,
        1 - 2 * n / sum(h),
        2 * (z + v) / count - 1,
        2 * (y + v) / count - 1,
        predict.theta((x, y, z, v)) / 2,
    )


def arrays(cases, draws, count):
    tables = [list(map(int, r["cells"].split("|"))) for r in cases]
    x = np.array(
        [features(r, h, draws, count) for r, h in zip(cases, tables, strict=True)]
    )
    weights = [law(h) for h in tables]
    length = max(len(w) for w in weights)
    k = np.zeros((len(cases), length))
    base = np.full_like(k, -np.inf)
    for i, values in enumerate(weights):
        k[i, : len(values)] = list(values)
        base[i, : len(values)] = list(values.values())
    return x, k, base


def evaluate(strength, k, base):
    logs = base + strength[:, None] * k
    offset = logs.max(1)
    w = np.exp(logs - offset[:, None])
    m = w.sum(1)
    w /= m[:, None]
    mean = (w * k).sum(1)
    variance = (w * (k - mean[:, None]) ** 2).sum(1)
    return offset + np.log(m), mean, variance


def fit(x, k, base):
    """Strictly convex penalized negative conditional log likelihood.

    k is displacement from the observed overlap, so the derivative in log
    odds is its mean. The second derivative is the variance. The identity
    penalty ensures a unique minimizer even with redundant predictors.
    """
    w = np.zeros(x.shape[1])
    for _ in range(60):
        loss, mean, var = evaluate(x @ w, k, base)
        g = x.T @ mean + w
        if max(abs(g)) < 1.0e-6:
            return w
        h = x.T @ (x * var[:, None]) + np.eye(len(w))
        step = np.linalg.solve(h, g)
        initial = loss.sum() + 0.5 * (w @ w)
        for i in range(30):
            v = w - step / (2**i)
            q = evaluate(x @ v, k, base)[0].sum() + 0.5 * (v @ v)
            if q <= initial - 0.0001 * (step @ g) / (2**i) + 1e-11:
                w = v
                break
        else:
            raise ValueError("Line search failed")
    raise ValueError("Fit did not converge")


def held_out(cases, draws, count, folds=None):
    x, k, base = arrays(cases, draws, count)
    windows = np.array(
        [r["window"] if folds is None else folds[r["window"]] for r in cases]
    )
    require(len(set(windows)) >= 2, "Need separate test and training windows")
    done = np.zeros(len(x), dtype=int)
    theta = dict(independent=np.zeros(len(x)), raw=2 * x[:, -1])
    for model, d in COUNTS.items():
        strength = np.full(len(x), np.nan)
        for w in sorted(set(windows)):
            test = windows == w
            coefs = fit(x[~test, :d], k[~test], base[~test])
            strength[test] = x[test, :d] @ coefs
            done[test] += 1
        require(np.isfinite(strength).all(), "Missing prediction")
        theta[model] = strength
    require((done == len(COUNTS)).all(), "Duplicate or missing fold")
    predictions = {m: evaluate(t, k, base) for m, t in theta.items()}
    for j, r in enumerate(cases):
        z = int(r["cells"].split("|")[3])
        n = int(r["n"])
        record = {
            name: r[name] for name in ("window", "left", "right", "rows", "both", "n")
        }
        record.update(
            draws=count, target=z / n, width=float(r["high"]) - float(r["low"])
        )
        for name in NAMES:
            loss, shift, _ = predictions[name]
            require(
                -1e-12 <= loss[j] and 0 <= (z + shift[j]) / n <= 1 + 1.0e-12,
                "Invalid likelihood",
            )
            record[name] = (z + shift[j]) / n
            record[name + "_nll"] = loss[j]
            record[name + "_strength"] = theta[name][j]
        yield record


def metric(values, name, windows):
    group = sorted(set(windows))
    ref = BASELINE
    rows = []
    for w in group:
        z = [r for r in values if r["window"] == w]
        e = [100 * (r[name] - r["target"]) for r in z]
        a = [100 * (r[ref] - r["target"]) for r in z]
        rows.append(
            (
                len(z),
                fmean(map(abs, e)),
                fmean(t * t for t in e),
                fmean(r[name + "_nll"] for r in z),
                fmean(abs(t) - abs(u) for t, u in zip(a, e, strict=True)),
                fmean(r[ref + "_nll"] - r[name + "_nll"] for r in z),
            )
        )
    for units in ("pairs", "windows"):
        weights = [v[0] if units == "pairs" else 1 for v in rows]
        total = sum(weights)

        def avg(j):
            return sum(t * v[j] for v, t in zip(rows, weights, strict=True)) / total

        def omit(j):
            return min(
                (avg(j) * total - t * v[j]) / (total - t)
                for v, t in zip(rows, weights, strict=True)
            )

        yield dict(
            model=name,
            units=units,
            n=len(values),
            windows=len(group),
            mae=avg(1),
            rmse=sqrt(avg(2)),
            nll=avg(3),
            gain_mae=avg(4),
            gain_nll=avg(5),
            min_gain_mae=omit(4),
            min_gain_nll=omit(5),
        )


def summary(z):
    for count, minimum, panel in product((192, 128), audit.MINIMUM, predict.VIEWS):
        h = [
            r
            for r in z
            if r["draws"] == count
            and int(r["n"]) >= minimum
            and (panel == "all" or r["window"][0] == panel)
        ]
        for name in NAMES:
            for result in metric(h, name, [r["window"] for r in h]):
                yield dict(draws=count, minimum=minimum, panel=panel, **result)


def packed(z):
    for r in z:
        yield {
            k: v if isinstance(v, (str, int)) else f"{float(v):.7f}"
            for k, v in r.items()
        }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    cases = [r for r in data(audit.OUT / "reference.csv") if int(r["n"]) >= 5]
    draws = audit.decode()
    z = [r for c in (192, 128) for r in held_out(cases, draws, c)]
    emit("calibrated.csv.gz", packed(z), a.write, audit.OUT)
    emit("reference_scores.csv", packed(summary(z)), a.write, audit.OUT)


if __name__ == "__main__":
    main()
