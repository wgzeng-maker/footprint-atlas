"""Exact summaries for one reporter and library, before combining time points."""

from dataclasses import dataclass
from functools import lru_cache
import csv
import hashlib
import math

import numpy as np

from .extract import OUT, SCHEDULE, require

DIGEST = "f77f7bbf98c440b50b46073cd714ddedddea8ceca57577aedc8e59abca6a8857"
BACKGROUNDS = (0, 1, 2)
REPS = (1, 2)
SITES = tuple(range(2, 9))
CONTROL = (120, 480)


@lru_cache(maxsize=10)
def bits(n):
    """The first TF call is the most significant bit in each histogram index."""
    require(0 <= n <= 9, "Invalid number of sites")
    mat = np.arange(1 << n)[:, None] >> np.arange(n - 1, -1, -1) & 1
    mat.flags.writeable = False
    return mat


def vector(freq, n):
    """Contrasts between native molecules and the product of their site means."""
    x = bits(n)
    source = np.asarray(freq)
    require(
        source.ndim == 1 and np.issubdtype(source.dtype, np.integer),
        "Integer histogram expected",
    )
    hist = source.astype(np.int64, copy=False)
    require(len(hist) == len(x) and np.all(hist >= 0) and hist.sum() > 1, "Bad counts")
    M = int(hist.sum())
    rates = (hist @ x) / M
    mean = float(rates.sum())
    # Probability generating function of independent Bernoulli sites with
    # the same frequencies. Coefficients give the count distribution.
    ind = np.ones(1)
    for p in rates:
        ind = np.convolve(ind, [1 - p, p])
    k = x.sum(axis=1)
    dist = np.bincount(k, weights=hist, minlength=n + 1) / M
    result = {
        "mean": mean,
        "frac": mean / n if n else 0.0,
        "mean2": mean**2,
        "any_ind": 1 - ind[0],
        "any": 1 - dist[0],
        "zero_extra": dist[0] - ind[0],
        "var": dist @ ((np.arange(n + 1) - mean) ** 2),
        "ind_var": float(rates @ (1 - rates)),
    }
    # Pad to the left of the first column. These site-only comparators retain
    # individual column frequencies and never need to see two calls together.
    for j in range(1, 10):
        result[f"site{j}"] = float(rates[-j]) if j <= n else 0.0
    for j in range(10):
        result[f"expected{j}"] = float(ind[j]) if j <= n else 0.0
        result[f"deviation{j}"] = float(dist[j] - ind[j]) if j <= n else 0.0
    for order in (2, 3, 4):
        weights = np.array([math.comb(v, order) for v in range(n + 1)], float) / max(
            1, math.comb(n, order)
        )
        result[f"pair{order}"] = float(dist @ weights)
        result[f"ind{order}"] = float(ind @ weights)
        result[f"diff{order}"] = float((dist - ind) @ weights)
    result["excess"] = M / (M - 1) * result["diff2"]
    if n >= 2:
        joint = ((x.T * hist) @ x) / M
        cov = M / (M - 1) * (joint - np.outer(rates, rates))
        require(
            abs(np.mean(cov[np.triu_indices(n, 1)]) - result["excess"]) < 1e-12,
            "Pair identity",
        )
        result["adjacent"] = float(np.diag(cov, k=1).mean())
        # Delete one molecule at a time algebraically. This precision scale
        # is conditional on a library and on the upstream calls.
        if M > 2:
            d = x - rates
            between = (d.sum(axis=1) ** 2 - (d * d).sum(axis=1)) / (n * (n - 1))
            leave = ((M - 1) * result["excess"] - M / (M - 1) * between) / (M - 2)
            result["pair_jack"] = float(
                np.sqrt((M - 1) / M * (hist @ (leave - result["excess"]) ** 2))
            )
    else:
        result["adjacent"] = 0.0
    return result


@dataclass(frozen=True)
class Observation:
    series: str
    bg: int
    n: int
    rep: int
    minute: int
    molecules: int
    active: int
    x: dict

    @property
    def p(self):
        return self.active / self.molecules

    @property
    def key(self):
        return self.series, self.bg, self.n, self.rep, self.minute


def load():
    require(hashlib.sha256(OUT.read_bytes()).hexdigest() == DIGEST, "Ledger checksum")
    out = {}
    with OUT.open(encoding="ascii", newline="") as stream:
        for row in csv.DictReader(stream):
            n = int(row["sites"])
            hist = list(map(int, row["patterns"].split("|")))
            obs = Observation(
                row["series"],
                int(row["background"]),
                n,
                int(row["rep"]),
                int(row["minute"]),
                int(row["molecules"]),
                int(row["active"]),
                vector(hist, n),
            )
            require(
                sum(hist) == obs.molecules and 0 <= obs.active <= obs.molecules,
                "Invalid support",
            )
            require(obs.key not in out, "Repeated stratum")
            out[obs.key] = obs
    expected = {
        (name, b, n, r, t)
        for name, times in (("main", SCHEDULE), ("control", CONTROL))
        for b in BACKGROUNDS
        for n in range(9 + int(b > 0))
        for r in REPS
        for t in times
    }
    require(out.keys() == expected, "Panel layout")
    return out
