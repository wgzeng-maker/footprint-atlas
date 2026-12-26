"""Compare distance with shared and version-specific forecasts across chromosomes."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from math import exp, fsum, log, log2

import numpy as np

from activation.tables import table
from footprint_atlas import conditional_forecast as cf
from footprint_atlas.core import check
from pairing.strains import forecasts
from replication import conditional
from visibility.records_io import LIBS, VERSIONS
from .transfer import experimental, SEED
from .run import OUT

COLS = ("offset", "distance", "d15", "d30", "d60", "shared", "strain")
MODELS = {"constant": 1, "spacing": 5, "common": 6, "specific": 7}
CONTRASTS = [
    ("constant", "independent"),
    ("spacing", "constant"),
    ("common", "constant"),
    ("common", "spacing"),
    ("specific", "common"),
    ("fixed", "common"),
    ("raw", "spacing"),
]


def cells(r):
    return tuple(r[k] for k in ("oo", "oP", "Po", "PP"))


def features(bp, a, b):
    check(bp > 0, "Pair positions must be ordered")
    x = log2(bp / 30)
    return np.array(
        [1, x, max(0, x + 1), max(0, x), max(0, x - 1), (a + b) / 2, (a - b) / 2]
    )


def panel():
    loads = {}
    for d, cols, _ in forecasts():
        loads[d.k] = int(d.chrom), [d.sites[i].pos for i in cols]
    rows = experimental()
    for row in rows:
        chr_, position = loads[row["locus"]]
        bp = position[row["second"]] - position[row["first"]]
        row.update(chrom=chr_, bp=bp)
    return rows


class Conditional:
    """Count-law normalizers. Column j corresponds to low+j double calls."""

    def __init__(self, tables):
        bounds = [cf.base(*cf.margins(c)) for c in tables]
        width = max(len(b) for _, b in bounds)
        self.log_coef = np.full((len(tables), width), -np.inf)
        self.index = np.zeros(len(tables), dtype=int)
        self.x = np.arange(width, dtype=float)
        for i, (c, (low, coef)) in enumerate(zip(tables, bounds, strict=True)):
            self.log_coef[i, : len(coef)] = coef
            self.index[i] = c[3] - low

    def moments(self, t):
        logits = self.log_coef + t[:, None] * self.x
        logits -= logits.max(axis=1, keepdims=True)
        a = np.exp(logits)
        norm = a.sum(axis=1)
        prob = a / norm[:, None]
        mu = prob @ self.x
        var = (prob * (self.x - mu[:, None]) ** 2).sum(axis=1)
        log_p = logits[np.arange(len(t)), self.index] - np.log(norm)
        return log_p, mu - self.index, var

    def objective(self, z, beta):
        log_p, residual, var = self.moments(z @ beta)
        gradient = z.T @ residual + beta
        hess = z.T @ (var[:, None] * z) + np.eye(z.shape[1])
        return 0.5 * float(beta @ beta) - float(log_p.sum()), gradient, hess


@dataclass
class Fit:
    mean: np.ndarray
    scale: np.ndarray
    beta: np.ndarray
    it: int
    convergence: float

    def forecast(self, raw):
        return ((raw[:, : len(self.beta)] - self.mean) / self.scale) @ self.beta

    def unscaled(self):
        z = self.beta / self.scale
        z[0] -= self.mean @ z
        return z


def fit(train, likelihood):
    mid = train.mean(0)
    sd = train.std(0)
    mid[0] = 0
    sd[sd < 1e-12] = 1
    z = (train - mid) / sd
    beta = np.zeros(z.shape[1])
    for it in range(1, 81):
        loss, gradient, hess = likelihood.objective(z, beta)
        error = float(abs(gradient).max())
        if error < 1e-7:
            return Fit(mid, sd, beta, it, error)
        direction = np.linalg.solve(hess, gradient)
        step = 1.0
        while step >= 2**-30:
            new = beta - step * direction
            value = likelihood.objective(z, new)[0]
            if value <= loss - 1e-4 * step * (direction @ gradient) + 1e-12:
                beta = new
                break
            step *= 0.5
        else:
            raise ValueError("No descent in conditional fit")
    raise ValueError("No convergence in conditional fit")


def folds(rows):
    for strict in (0, 1):
        for lib in LIBS[:2]:
            for chrom in (1, 3, 6):
                train = [
                    r
                    for r in rows
                    if r["strict"] == strict
                    and r["library"] != lib
                    and r["chrom"] != chrom
                ]
                test = [
                    r
                    for r in rows
                    if r["strict"] == strict
                    and r["library"] == lib
                    and r["chrom"] == chrom
                ]
                check(
                    len(train) + len(test) == 66 * 12 and len(test) > 0, "Fold coverage"
                )
                check(
                    {r["locus"] for r in train}.isdisjoint({r["locus"] for r in test}),
                    "Repeated test locus",
                )
                yield dict(strict=strict, library=lib, chrom=chrom), train, test


def models(rows):
    fits = []
    held = []

    def design(data):
        return np.array([features(t["bp"], t["matching"], t["opposite"]) for t in data])

    for group, train, test in folds(rows):
        u, v = design(train), design(test)
        likelihood = Conditional(list(map(cells, train)))
        checkset = Conditional(list(map(cells, test)))
        forecasts_ = {
            "independent": np.zeros(len(test)),
            "raw": np.array([r["matching"] for r in test]),
        }
        for label, m in MODELS.items():
            model = fit(u[:, :m], likelihood)
            forecast = model.forecast(v)
            coeff = dict.fromkeys(COLS)
            coeff.update(zip(COLS[:m], model.unscaled(), strict=True))
            check(
                np.allclose(forecast, v[:, :m] @ model.unscaled()),
                "Rescaled coefficients",
            )
            fits.append(
                dict(
                    **group,
                    model=label,
                    train=len(train),
                    test=len(test),
                    steps=model.it,
                    gradient=model.convergence,
                    **coeff,
                )
            )
            forecasts_[label] = forecast
        forecasts_["fixed"] = forecasts_["common"] + v[:, 6]
        scores = {k: checkset.moments(t)[0] / cf.LN2 for k, t in forecasts_.items()}
        for i, t in enumerate(test):
            row = {
                k: t[k]
                for k in ("locus", "first", "second", "target", "bp", "variable")
            }
            row.update({k: float(a[i]) for k, a in scores.items()})
            check(
                abs(row["raw"] - t["bits_matching"]) < 1e-10
                and abs(row["independent"] - t["bits_independent"]) < 1e-10,
                "Scalar and vector likelihoods disagree",
            )
            held.append(dict(**group, **row))
    return fits, held


def contrast(a, b):
    """The difference in log odds survives conditioning out the shared preference."""
    test = conditional.condition(cells(a), cells(b))
    coef = [log(k) for k in test.coefficient]
    t = b["matching"] - a["matching"]
    null = cf.law(coef, 0)
    other = cf.law(coef, t)
    return dict(
        support=len(coef),
        index=test.index,
        low=test.low,
        shift=t,
        gain=(other[test.index] - null[test.index]) / cf.LN2,
        expected=fsum(exp(y) * (y - x) for x, y in zip(null, other, strict=True))
        / cf.LN2,
    )


def conditioned(rows):
    groups = defaultdict(dict)
    names = ("strict", "library", "chrom", "locus", "first", "second")
    for r in rows:
        key = tuple(r[k] for k in names)
        groups[key][r["target"]] = r
    return [
        dict(
            **dict(zip(names, key, strict=True)),
            **contrast(group[VERSIONS[0]], group[VERSIONS[1]]),
        )
        for key, group in sorted(groups.items())
    ]


def summary(rows, bootstrap):
    loci = defaultdict(list)
    for r in rows:
        loci[r["locus"]].append(r["gain"])
    x = np.array([fsum(z) / len(z) for _, z in sorted(loci.items())])
    leave = (x.sum() - x) / (len(x) - 1)
    lo = hi = None
    if len(x) == 66:
        lo, hi = map(float, np.quantile(x[bootstrap].mean(1), [0.025, 0.975]))
    return dict(
        regions=len(loci),
        pairs=len(rows),
        wins=int((x > 0).sum()),
        gain=float(x.mean()),
        low=lo,
        high=hi,
        omit_min=float(leave.min()),
        omit_max=float(leave.max()),
    )


def collect():
    rows = panel()
    fits, held = models(rows)
    curves = conditioned(rows)
    ix = np.random.default_rng(SEED).integers(0, 66, size=(10000, 66))
    result = []
    pooled = []
    for strict in (0, 1):
        for lib in LIBS[:2]:
            for chrom in (0, 1, 3, 6):
                label = dict(strict=strict, library=lib, chrom=chrom)

                def use(r):
                    return (
                        r["strict"] == strict
                        and r["library"] == lib
                        and (chrom == 0 or r["chrom"] == chrom)
                    )

                subset = list(filter(use, held))
                for a, b in CONTRASTS:
                    scores = [
                        {"locus": r["locus"], "gain": r[a] - r[b]} for r in subset
                    ]
                    result.append(
                        dict(**label, method=a, baseline=b, **summary(scores, ix))
                    )
                block = list(filter(use, curves))
                pooled.append(
                    dict(
                        **label,
                        variable=sum(r["support"] > 1 for r in block),
                        expected=fsum(r["expected"] for r in block) / len(block),
                        **summary(block, ix),
                    )
                )
    return dict(
        spacing_fits=fits,
        spacing_details=held,
        spacing_scores=result,
        contrast_pairs=curves,
        contrast_scores=pooled,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = collect()
    for key, value in out.items():
        table(key, value, args.write, OUT)
    for z in out["spacing_scores"] + out["contrast_scores"]:
        if not z["strict"] and not z["chrom"]:
            print(
                z["library"],
                z.get("method", "predicted contrast"),
                "vs",
                z.get("baseline", "zero"),
                f"{z['gain']:+.4f} bits ({z['low']:+.4f}, {z['high']:+.4f})",
            )


if __name__ == "__main__":
    main()
