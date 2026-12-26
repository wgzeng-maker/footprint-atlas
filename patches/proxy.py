"""Every eligible placement. Fit a fixed-margin coupling and score new regions."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from footprint_atlas.patch_search import Windows, SPANS
from .gather import sources
from .tables import OUT, require, emit


def rounded(**values):
    return {
        k: format(float(v), ".13g") if isinstance(v, (np.floating, float)) else v
        for k, v in values.items()
    }


def independent(scan, prob):
    """All threshold probabilities. Keep the distribution below each cutoff."""
    a, b = scan.bounds.T
    k = scan.k.ravel()
    w = int(k.max())
    lengths = b - a
    dist = np.zeros((w, len(a)))
    dist[0] = 1
    hit = np.zeros(len(a))
    j = np.arange(len(a))
    for i in range(int(lengths.max())):
        p = prob[np.minimum(a + i, b - 1)] * (i < lengths)
        hit += p * dist[k - 1, j]
        count = min(i + 1, w - 1)
        if count:
            dist[1 : count + 1] = (1 - p) * dist[1 : count + 1] + p * dist[:count]
        dist[0] *= 1 - p
    require(hit.min() >= 0 and hit.max() < 1 + 1e-12, "Invalid threshold probability")
    return np.minimum(hit, 1.0)


def empirical(scan, groups):
    """Endpoint fills maximize or minimize all positive thresholds at once."""
    pooled = []
    for sign in (False, True):
        x = [[], []]
        for pair in groups:
            recorded, shuffled = [], []
            for rows in pair:
                marks = rows != 0 if sign else rows == 1
                recorded.append(scan.tally(marks) / len(rows))
                shuffled.append(independent(scan, marks.mean(0)))
            x[0].append(recorded)
            x[1].append(shuffled)
        pooled.append(np.mean(x, axis=1))
    low, high = np.stack(pooled)
    require((low <= high + 1e-12).all(), "Endpoint order")
    return low[0], high[0], low[1], high[1]


def ranges(scan, p):
    """Give both DNA versions identical placements and available positions."""
    a, b = scan.bounds.T
    common = np.array(
        [
            np.sort(p[:, i:j], axis=1)[:, -k]
            for i, j, k in zip(a, b, scan.k.ravel(), strict=True)
        ]
    ).T
    avg = np.array([p[:, i:j].mean(1) for i, j in zip(a, b, strict=True)]).T
    marginal = np.stack([independent(scan, q) for q in p])
    difference = scan.prediction(p)["independent"]
    require(
        np.max(abs(marginal[1] - marginal[0] - difference)) < 1e-10,
        "Two independent computations of the profile disagree",
    )
    return marginal, difference, common, avg


@dataclass
class Location:
    panel: str
    region: str
    family: str
    low: np.ndarray
    high: np.ndarray
    scrambled_low: np.ndarray
    scrambled_high: np.ndarray
    prediction: np.ndarray
    delta: np.ndarray
    common: np.ndarray
    mean: np.ndarray

    @property
    def name(self):
        return dict(
            panel=self.panel,
            region=self.region,
            family=self.family,
            spans=self.low.shape[1],
        )

    def measurements(self):
        lo, hi = self.low, self.high
        s, t = self.scrambled_low, self.scrambled_high
        pred, c, x = self.prediction, self.common, self.mean
        y = (lo + hi) / 2
        gap = c - pred
        return dict(
            **self.name,
            observed_low=lo.mean(),
            observed_high=hi.mean(),
            shuffled_low=s.mean(),
            shuffled_high=t.mean(),
            independent=pred.mean(),
            both_certain=np.mean((pred > 0.999).all(axis=0)),
            max_shift=abs(self.delta).max(),
            mean=x.mean(),
            mean2=(x * x).mean(),
            response=y.mean(),
            product=(x * y).mean(),
            slope=(gap * (y - pred)).mean(),
            curve=(gap * gap).mean(),
            shuffle_gap_low=(s - hi).mean(),
            shuffle_gap_high=(t - lo).mean(),
            profile_gap_low=(pred - t).mean(),
            profile_gap_high=(pred - s).mean(),
            total_gap_low=(pred - hi).mean(),
            total_gap_high=(pred - lo).mean(),
        )

    def losses(self, coefficients):
        ref = coefficients["constant"]
        w = coefficients["weight"]
        linear = np.clip(
            coefficients["intercept"] + coefficients["slope"] * self.mean, 0, 1
        )
        fixed = np.full_like(self.mean, ref)

        def difference(x):
            return x[1] - x[0]

        for goal in ("frequency", "difference"):
            if goal == "frequency":
                lo, hi = self.low, self.high
                y = self.prediction
                c, x, z, u = self.common, self.mean, linear, fixed
            else:
                lo = self.low[1] - self.high[0]
                hi = self.high[1] - self.low[0]
                y = self.delta
                c, x, z, u = map(difference, (self.common, self.mean, linear, fixed))
            mix = (1 - w) * y + w * c
            expected = (lo + hi) / 2
            mixture_error = ((mix - expected) ** 2).mean()
            for baseline, q in [
                ("independent", y),
                ("common", c),
                ("mean", x),
                ("calibrated", z),
                ("constant", u),
            ]:
                error = ((q - expected) ** 2).mean()
                g, h = [(q - mix) * (q + mix - 2 * t) for t in (lo, hi)]
                lower = np.minimum(g, h).mean()
                upper = np.maximum(g, h).mean()
                require(
                    abs((lower + upper) / 2 - (error - mixture_error)) < 1e-11,
                    "Loss interval",
                )
                yield rounded(
                    **self.name,
                    goal=goal,
                    baseline=baseline,
                    mix=mixture_error,
                    other=error,
                    low=lower,
                    high=upper,
                )


def fit(records):
    """One weight and two linear regression coefficients learned by scale."""
    require(
        records and all(r["panel"] == "initial" for r in records),
        "Use only the initial regions",
    )

    def value(k):
        return float(np.mean([r[k] for r in records]))

    x, y = value("mean"), value("response")
    v = value("mean2") - x * x
    slope = (value("product") - x * y) / v if v > 1e-15 else 0
    weight = (
        float(np.clip(value("slope") / value("curve"), 0, 1))
        if value("curve") > 0
        else 0.0
    )
    return dict(weight=weight, constant=y, slope=slope, intercept=y - x * slope)


def evaluate(records):
    for family in ("short", "long"):
        locations = [v for v in records if v.family == family]
        training = [v.measurements() for v in locations if v.panel == "initial"]
        require(len(training) == 44 and len(locations) == 83, "Bad training panel")
        coefficients = fit(training)
        yield (
            family,
            coefficients,
            [r for q in locations for r in q.losses(coefficients)],
        )


def generate(cache):
    for i, (panel, key, pos, p, groups) in enumerate(sources(cache), 1):
        for name in ("short", "long"):
            scan = Windows(pos, SPANS[name])
            yield Location(panel, key, name, *empirical(scan, groups), *ranges(scan, p))
        if i % 20 == 0:
            print("Forecast sensitivity", i, "regions", flush=True)


def run(cache, directory, write):
    records = list(generate(cache))
    emit(
        "placements.csv",
        [rounded(**v.measurements()) for v in records],
        write,
        directory,
    )
    methods = list(evaluate(records))
    emit(
        "coefficients.csv",
        [rounded(family=family, **coeff) for family, coeff, rows in methods],
        write,
        directory,
    )
    emit(
        "losses.csv",
        [r for _, _, records in methods for r in records],
        write,
        directory,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--profiles", type=Path, required=True)
    p.add_argument("--results", type=Path, default=OUT)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    run(args.profiles, args.results, args.write)
