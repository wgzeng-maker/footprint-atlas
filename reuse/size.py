"""Exploratory split-series calibration, noise scale and partial-read checks."""

import argparse
from collections import defaultdict
from statistics import fmean

import numpy as np

from footprint_atlas.mark_links import excess_interval, overlap
from patches.tables import require
from . import panel
from .analysis import index, sample, forecasts, output


def excess(g):
    # Exact signs at these depths, avoiding roundoff for independent pairs.
    h = g.table
    return (h[:, 0, 0] * h[:, 1, 1] - h[:, 0, 1] * h[:, 1, 0]) / g.n**2


def structure(g, other):
    """Compare a set of actual links with its matched replicate."""
    a, b = excess(g), excess(other)
    low, high = excess_interval(g.table)
    lower, upper = excess_interval(other.table)
    both_up = (low > 0) & (lower > 0)
    both_down = (high < 0) & (upper < 0)
    flipped = ((low > 0) & (upper < 0)) | ((high < 0) & (lower > 0))
    return dict(
        count=len(a),
        min_n=int(g.n.min()),
        total=int(g.table[0].sum()),
        independent=float(1e4 * (a * a).mean()),
        random=float(1e4 * np.mean(g.x * (1 - g.x) * g.y * (1 - g.y) / (g.n - 1))),
        product=float(1e4 * np.mean(a * b)),
        centered=float(1e4 * np.mean((a - a.mean()) * (b - b.mean()))),
        observed_up=int((a > 0).sum()),
        observed_down=int((a < 0).sum()),
        up=int((low > 0).sum()),
        down=int((high < 0).sum()),
        agree=int((a * b > 0).sum()),
        both_up=int(both_up.sum()),
        both_down=int(both_down.sum()),
        opposite=int(flipped.sum()),
    )


def snapshots(data):
    for (s, t, r, m, b, k, kind), g in sorted(data.items()):
        yield dict(
            series=s,
            minute=t,
            rep=r,
            method=m,
            target=b,
            sites=k,
            kind=kind,
            **structure(g, data[s, t, 3 - r, m, b, k, kind]),
        )


def movement(data, case):
    """Changes in departure from the product as margins and missing calls vary."""

    def delta(partner):
        a = sample(data, case, "early", partner=partner)
        b = sample(data, case, "late", partner=partner)
        low, high = excess_interval(a.table)
        l2, h2 = excess_interval(b.table)
        return excess(b) - excess(a), l2 - high, h2 - low

    z, lo, hi = delta(False)
    z2, l2, h2 = delta(True)
    return dict(
        **case,
        count=len(z),
        rms_change=float(100 * np.sqrt(np.mean(z**2))),
        mean_change=float(100 * z.mean()),
        low=float(100 * lo.mean()),
        high=float(100 * hi.mean()),
        product=float(1e4 * np.mean(z * z2)),
        centered=float(1e4 * np.mean((z - z.mean()) * (z2 - z2.mean()))),
        same_up=int(((z > 0) & (z2 > 0)).sum()),
        same_down=int(((z < 0) & (z2 < 0)).sum()),
        sure_up=int(((lo > 0) & (l2 > 0)).sum()),
        sure_down=int(((hi < 0) & (h2 < 0)).sum()),
        opposite=int((((hi < 0) & (l2 > 0)) | ((lo > 0) & (h2 < 0))).sum()),
    )


def components(theta, sites):
    """Coarsen over all links sharing a particular member of the pair."""
    a = theta.reshape(2 * sites, 3)
    e, p = a.mean(axis=1)[:, None], a.mean(axis=0)[None, :]
    return dict(
        edge=np.broadcast_to(e, a.shape).ravel(),
        promoter=np.broadcast_to(p, a.shape).ravel(),
        both=(e + p - a.mean()).ravel(),
    )


def pooling(data, case):
    site = case["sites"]
    kind = case["kind"]

    def key(n):
        offsets = panel.probes(case["target"], n)
        return [(offsets[i], offsets[j]) for i, j in panel.layout(n, kind)]

    values = defaultdict(list)
    for n in panel.COUNTS:
        g = sample(data, dict(case, sites=n), "early")
        for col, v in zip(key(n), g.theta, strict=True):
            values[col].append(v)
    return np.array([fmean(values[k]) for k in key(site)])


def models(data, case):
    methods = forecasts(data, case)
    methods["pool"] = pooling(data, case)
    for name in ("early", "repeat", "peer"):
        h = methods[name]
        if name != "early":
            methods[name + "_common"] = h.mean()
        if case["kind"] == "bridge":
            for key, v in components(h, case["sites"]).items():
                methods[name + "_" + key] = v
    return methods


def fit(ab, bb):
    """Box-constrained least squares with zero intercept."""
    return min(1.0, max(0.0, ab / bb)) if bb > 0 else 0.0


def key(case, model, series):
    return series, case["method"], case["early"], case["kind"], model


def train(data):
    totals = defaultdict(list)
    features = []
    for case in index():
        target = sample(data, case, "late", partner=False)
        a = 100 * excess(target)
        base = target.x * target.y
        preds = models(data, case)
        array = np.stack([np.broadcast_to(t, base.shape) for t in preds.values()])
        b = 100 * (overlap(target.x, target.y, array) - base)
        for name, v in zip(preds, b, strict=True):
            ab = float(np.mean(a * v))
            bb = float(np.mean(v * v))
            features.append((case, name, ab, bb, a, v))
            if case["target"] in (1, 2):
                totals[key(case, name, case["series"])].append((ab, bb))
    fitted = {}
    for tag, items in totals.items():
        require(len(items) == 16, "Need both labels for each input design")
        xy, xx = zip(*items)
        fitted[tag] = fit(fmean(xy), fmean(xx))
    return features, fitted


def gain_interval(check, g, scale, common):
    """Range of gains under arbitrary training-call completions at fixed check counts."""
    a = 100 * excess(check)
    t = np.stack((g.low, g.high))
    if common:
        t = t.mean(axis=1)[:, None]
    x, y = check.x, check.y
    b, c = 100 * scale * (overlap(x, y, t) - x * y)
    r = (a - b) ** 2
    s = (a - c) ** 2
    worst = a * a - np.maximum(r, s)
    best = a * a - (a - np.clip(a, b, c)) ** 2
    return float(worst.mean()), float(best.mean())


def calibrated(data):
    features, fitted = train(data)
    for case, name, ab, bb, a, v in features:
        series = case["series"]
        source = "main" if series == "control" else "control"
        mult = fitted[key(case, name, source)]
        oracle = fitted[key(case, name, series)]
        error = a - mult * v
        g = sample(data, case, "late", partner=False)
        yield dict(
            **case,
            model=name,
            from_series=source,
            weight=mult,
            oracle=oracle,
            ab=ab,
            bb=bb,
            mse=float(np.mean(error**2)),
            mae=float(abs(error).mean()),
            within=float(np.mean((error / (1 - g.x)) ** 2)),
            fitted_here_mse=float(np.mean((a - oracle * v) ** 2)),
        )


def robustness(data, records):
    for row in records:
        if row["model"] not in ("early", "common"):
            continue
        g = sample(data, row, "early")
        check = sample(data, row, "late", partner=False)
        for use in ("full", "scaled"):
            weight = 1 if use == "full" else row["weight"]
            lo, hi = gain_interval(check, g, weight, row["model"] == "common")
            actual = 2 * weight * row["ab"] - weight**2 * row["bb"]
            yield dict(
                **{k: row[k] for k in next(index())},
                model=row["model"],
                size=use,
                actual=actual,
                low=lo,
                high=hi,
            )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    write = p.parse_args().write
    data = panel.load()
    output("structure.csv.gz", snapshots(data), write)
    output(
        "movement.csv.gz",
        (movement(data, c) for c in index() if c["target"] != 0 or c["peer"] == 1),
        write,
    )
    rows = list(calibrated(data))
    output("sensitivity.csv.gz", robustness(data, rows), write)
    for tag in ("main", "control"):
        output(tag + "-scaled.csv.gz", (r for r in rows if r["series"] == tag), write)


if __name__ == "__main__":
    main()
