"""Changes in conditional frequencies with possibly dependent original and edit rows.

The document shapes/GROUPS.md proves the paired bound. The minimum over
two endpoints removes a nuisance probability without fitting it on test data.
"""

from dataclasses import dataclass
from math import exp, log
import numpy as np

from .core import check

RATES = np.array([1 / 16, 1 / 8, 1 / 4, 1 / 2])[:, None]


def weights(x, y, g):
    """Equalize the total pilot weight assigned to the two versions in one group."""
    a, b = int((x[:, 0] == g).sum()), int((y[:, 0] == g).sum())
    check(min(a, b) > 0, "Both pilot samples need the chosen group")
    return min(a, b) / a, min(a, b) / b


@dataclass
class Evidence:
    original: np.ndarray
    edited: np.ndarray
    left: np.ndarray
    right: np.ndarray

    def log_e(self, drop=0.0):
        check(0 <= drop < 1, "Expected a minimum drop between zero and one")
        ends = []
        for score, weight in [(self.left, self.original), (self.right, self.edited)]:
            ends.append(np.log1p(RATES * (score - weight * drop)).sum(axis=1))
        return float(np.logaddexp.reduce(np.minimum(*ends)) - log(len(RATES)))

    def test(self, tests, alpha=0.05):
        check(tests >= 1 and 0 < alpha < 1, "Invalid test budget")
        target = log(tests / alpha)
        log_ev = self.log_e()
        p = exp(-max(0.0, log_ev))
        lo, hi = 0.0, 1.0
        if log_ev > target:
            for _ in range(42):
                mid = (lo + hi) / 2
                if self.log_e(mid) > target:
                    lo = mid
                else:
                    hi = mid
        return dict(p=p, adjusted=min(1.0, tests * p), bound=lo if lo > 0 else None)


def evidence(x, y, g, w, block=1):
    """One row per independent unit. Within a unit X,Y may be dependent."""
    check(
        x.ndim == 2
        and x.shape == y.shape
        and x.shape[1] == 2
        and g in (0, 1)
        and isinstance(block, int)
        and block > 0
        and len(x) > 0
        and len(x) % block == 0,
        "Invalid matching, group or block size",
    )
    check(
        np.isin(x, [0, 1]).all() and np.isin(y, [0, 1]).all(), "Complete calls required"
    )
    u, v = w
    check(0 <= u <= 1 and 0 <= v <= 1, "Pilot weights must be in [0, 1]")
    a = u * (x[:, 0] == g)
    b = v * (y[:, 0] == g)
    left = a * x[:, 1] - b * y[:, 1]
    right = b * (1.0 - y[:, 1]) - a * (1.0 - x[:, 1])
    return Evidence(*(z.reshape(-1, block).mean(1) for z in (a, b, left, right)))


def intervals(x, y):
    """Sharp conditional ranges for the new version from the margins alone."""
    check(0 < x < 1 and 0 <= y <= 1, "Need both groups and a probability")
    lo, hi = max(0.0, x + y - 1.0), min(x, y)
    return (
        (max(0.0, (y - hi) / (1 - x)), min(1.0, (y - lo) / (1 - x))),
        (lo / x, hi / x),
    )


def fixed_odds(baseline, x, y):
    """Keep the unsmoothed original odds while fitting two new interior margins."""
    a, b, c, d = map(int, baseline)
    check(min(a, b, c, d) > 0 and 0 < x < 1 and 0 < y < 1, "Interior tables required")
    lo, hi = max(0.0, x + y - 1.0), min(x, y)
    for _ in range(60):
        z = (lo + hi) / 2
        if z * (1 - x - y + z) * b * c > (x - z) * (y - z) * a * d:
            hi = z
        else:
            lo = z
    h = (lo + hi) / 2
    return (y - h) / (1 - x), h / x
