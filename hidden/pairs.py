"""Compare frequencies on the same ordered grid on each sequence."""

from dataclasses import dataclass
import re

import numpy as np


@dataclass(frozen=True)
class Cut:
    label: str
    guard: int
    width: int = 0
    percent: int = 50


PRIMARY = Cut("sites", 5)
CUTS = (
    PRIMARY,
    Cut("all", -1),
    Cut("wide", 10),
    Cut("bin64_35", 5, 64, 35),
    Cut("bin64_50", 5, 64),
    Cut("bin64_65", 5, 64, 65),
    Cut("bin128_50", 5, 128),
)


def retained(p, edit, guard):
    where = [int(i) for i in re.findall(r"\d+", edit)]
    if not where:
        raise ValueError("Missing edit position")
    return np.min(np.abs(p[:, None] - np.array(where)), axis=1) > guard


def labels(pos, rows, cut):
    """Return ordered coordinates and binary annotations. -1 is unknown."""
    if not cut.width:
        return pos, rows
    index = (pos - 512) // cut.width
    bins, counts = np.unique(index, return_counts=True)
    bins = bins[counts >= 3]
    counts = counts[counts >= 3]
    group = (index[:, None] == bins).astype(np.int32)
    known = (rows == 1) @ group
    maximum = known + (rows < 0) @ group
    values = np.where(
        100 * known >= counts * cut.percent,
        1,
        np.where(100 * maximum < counts * cut.percent, 0, -1),
    )
    return 512 + bins * cut.width, values


def agreement_change(u, v, ij):
    """Both binary data matrices use ±1 coding, so agreement is (1 + product)/2."""
    return np.rint(((v.T @ v) - (u.T @ u))[ij] * 0.5).astype(np.int32)


def max_directional(x, y, ij):
    """Largest number of gains for any pair and either direction of agreement."""
    u, v = 2.0 * x - 1.0, 2.0 * y - 1.0
    d = agreement_change(u, v, ij)
    steps = u * v
    changed = np.rint((len(x) - (steps.T @ steps)[ij]) * 0.5).astype(np.int32)
    return int(np.max(changed + np.abs(d)) // 2)


@dataclass
class Scan:
    n: int
    profile: np.ndarray
    delta: np.ndarray
    same: np.ndarray
    ij: tuple

    def __add__(self, other):
        return Scan(
            self.n + other.n,
            self.profile + other.profile,
            self.delta + other.delta,
            self.same + other.same,
            self.ij,
        )

    @property
    def quiet(self):
        return bool(20 * max(abs(self.profile)) <= self.n)

    @property
    def small_mean(self):
        return bool(20 * abs(self.profile.sum()) <= self.n * len(self.profile))

    @property
    def endpoints(self):
        i, j = self.ij
        quiet = 20 * np.abs(self.delta) <= self.n
        return quiet[i] & quiet[j]

    @property
    def surplus(self):
        i, j = self.ij
        d = np.abs(self.delta)
        return np.abs(self.same) - d[i] - d[j]

    def hits(self, strict=True):
        """Sign indicates the direction that passes. Zero denotes failure."""
        keep = self.endpoints & (10 * np.abs(self.same) >= self.n)
        if strict:
            keep &= self.quiet
        return np.sign(self.same) * keep

    def best(self):
        score = self.surplus
        choices = np.flatnonzero(score == score.max())
        if len(choices) == 1:
            return int(choices[0])
        m = np.abs(self.delta)
        i, j = self.ij
        order = np.lexsort(
            (np.maximum(m[i[choices]], m[j[choices]]), -np.abs(self.same[choices]))
        )
        return int(choices[order[0]])

    def summary(self, idx, sign):
        a, b = self.ij[0][idx], self.ij[1][idx]
        step = int(self.same[idx])
        hit = 10 * sign * step >= self.n and bool(self.endpoints[idx])
        return dict(
            n=self.n,
            agreement=step / self.n,
            first=self.delta[a] / self.n,
            second=self.delta[b] / self.n,
            mean=self.profile.mean() / self.n,
            peak=max(abs(self.profile)) / self.n,
            surplus=(sign * step - abs(self.delta[a]) - abs(self.delta[b])) / self.n,
            quiet=int(self.quiet),
            mean_quiet=int(self.small_mean),
            two=int(hit),
            whole=int(hit and self.quiet),
        )


def scan(x, y, ij, raw=None):
    """Unnormalized integer counts. The raw site profile is separate from bin labels."""
    delta = y.sum(0, dtype=np.int32) - x.sum(0, dtype=np.int32)
    if raw is None:
        profile = delta
    else:
        profile = raw[1].sum(0, dtype=np.int32) - raw[0].sum(0, dtype=np.int32)
    return Scan(
        len(x), profile, delta, agreement_change(2.0 * x - 1.0, 2.0 * y - 1.0, ij), ij
    )


def splits(x, y, raw=None):
    ij = np.triu_indices(x.shape[1], 1)

    def part(start):
        sl = slice(start, start + 64)
        return scan(x[sl], y[sl], ij, None if raw is None else (raw[0][sl], raw[1][sl]))

    pilot, a, b = (part(k) for k in (0, 64, 128))
    return pilot, a, b, a + b, pilot + a + b


def count_pairs(coord, pilot, a, b, check, pooled):
    """Exhaustive descriptive tally. Repetition requires identical pair and sign."""
    i, j = pilot.ij
    far = coord[j] - coord[i] >= 50
    result = dict(pairs=len(i), separated=int(far.sum()))
    for kind in ("two", "whole"):
        f, u, v, g, h = [s.hits(kind == "whole") for s in (pilot, a, b, check, pooled)]
        same = (f != 0) & (f == g)
        halves = (u != 0) & (u == v)
        all3 = halves & (f == u)
        result.update(
            {
                kind + "_" + name: int(np.count_nonzero(value))
                for name, value in (
                    ("pilot", f),
                    ("check", g),
                    ("pooled", h),
                    ("repeat", same),
                    ("halves", halves),
                    ("three", all3),
                    ("far_repeat", far & same),
                    ("far_three", far & all3),
                    ("four_repeat", same & (pilot.surplus > 0) & (check.surplus > 0)),
                )
            }
        )
    good = check.endpoints
    result["check_best"] = np.max(abs(check.same[good]), initial=0) / check.n
    result["check_max"] = max(abs(check.same)) / check.n
    result["mean_only"] = int(
        np.sum((abs(check.same) * 10 >= check.n) & check.small_mean)
    )
    return result


def cell_counts(x, a, b):
    return np.bincount(x[:, a] * 2 + x[:, b], minlength=4)


def agreement_delta(x, y, a, b):
    return (y[:, a] == y[:, b]).astype(np.int8) - (x[:, a] == x[:, b])


def support(z, a, b):
    """Exact range of the frequency of agreement over arbitrary missing calls."""
    both = (z[:, a] >= 0) & (z[:, b] >= 0)
    same = both & (z[:, a] == z[:, b])
    n = len(z)
    return dict(
        measured=n,
        complete=int(both.sum()),
        same=int(same.sum()),
        lower=same.mean(),
        upper=1 - (both & ~same).mean(),
        **{
            "meas_" + k: int(v)
            for k, v in zip(
                ("00", "01", "10", "11"), cell_counts(z[both], a, b), strict=True
            )
        },
    )


def whole_rule(x, y):
    """A pilot-only nonlinear classifier of the retained call vector.

    Accumulate integer distance histograms before applying weights so a tied
    histogram has exactly zero score. The test rows never fit the rule.
    """
    xp = x[:64]
    yp = y[:64]
    basis = 2.0 * np.concatenate((xp, yp)) - 1.0
    m = x.shape[1]
    scale = np.arange(m + 1)[:, None] / np.array([1.0, 4.0, 16.0])
    weights = np.exp(-scale).mean(1)

    def predict(rows):
        result = []
        for j in range(0, len(rows), 256):
            chunk = rows[j : j + 256]
            d = np.rint((m - (2.0 * chunk - 1.0) @ basis.T) / 2).astype(np.int32)
            idx = d + np.arange(len(d))[:, None] * (m + 1)
            cells = np.bincount(
                idx[:, 64:].ravel(), minlength=len(d) * (m + 1)
            ) - np.bincount(idx[:, :64].ravel(), minlength=len(d) * (m + 1))
            score = cells.reshape(len(d), m + 1) @ weights
            result.append((score > 0).astype(np.int8))
        return np.concatenate(result)

    return predict
