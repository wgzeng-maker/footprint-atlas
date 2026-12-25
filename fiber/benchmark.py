"""Region-level held-block benchmark. Only aggregate tables leave the cache."""

import argparse
import csv
from pathlib import Path

import numpy as np

from allocation import compare_rows, profile
from forecast import D, POS, SIDE
from panel import logits, panel
from sources import cache_root, require

LENGTHS = (5, 10, 20, 40, 80, 160)
SCALES = (0.5, 1, 2, 3, 4, 6)
GRID = [(length, scale) for length in LENGTHS for scale in SCALES]
MAIN = (
    "matched_shared",
    "matched_swap",
    "matched_uniform",
    "matched_distance",
    "shared_distance",
    "model_kl",
)
CASES = {"primary": (10, False), "alternate_pairing": (10, True), "far": (32, False)}
ROOT = Path(__file__).resolve().parent


def spatial(calls, length):
    """Use only visible sign and distance. No labels or DNA are used."""
    weights = np.exp(-np.abs(POS[:, None] - POS[None, :]) / length)
    weights[SIDE[:, None] == SIDE[None, :]] = 0
    observed = calls >= 0
    signed = np.where(observed, 2 * calls - 1, 0)
    return (signed @ weights) / (1 + observed @ weights)


def pairs(keys, version, v, reverse):
    ix = np.flatnonzero(version == v)
    order = sorted(ix, key=lambda i: keys[i][::-1] if reverse else keys[i])
    return list(zip(order[::2], order[1::2]))


def row_scores(item, forecasts, guard=10, reverse=False):
    """Average the two versions equally. The two complementary masks form one score."""
    calls = item["calls"]
    average = []
    npairs = 0
    variable = discordances = 0
    for v in (0, 1):
        scores = []
        for i, j in pairs(item["keys"], item["version"], v, reverse):
            row = sum(
                compare_rows(
                    calls[i],
                    calls[j],
                    forecasts(v, i),
                    forecasts(v, j),
                    (SIDE == side) & (D > guard),
                )
                for side in (0, 1)
            )
            scores.append(row[:-2])
            npairs += 1
            variable += int(row[-1])
            discordances += int(row[-2])
        require(scores, "Insufficient pairs")
        average.append(np.mean(scores, axis=0))
    return np.mean(average, axis=0), dict(
        pairs=npairs, variable_halves=variable, discordant_sites=discordances
    )


def fit(d):
    """Select a DNA-free benchmark only on the four development windows."""
    scores = []
    for key, stats, item in panel(d, True):
        require(stats["pass"], "Missing development window")
        x = np.array([spatial(item["calls"], length) for length in LENGTHS])

        def grid(v, i):
            return (x[:, i, None, :] * np.array(SCALES)[None, :, None]).reshape(
                len(GRID), -1
            )

        values, _ = row_scores(item, grid)
        scores.append(values[:-2])
    mean = np.mean(scores, axis=0)
    idx = int(mean.argmax())
    return GRID[idx], [
        dict(length=length, scale=s, score=x, selected=int(k == idx))
        for k, ((length, s), x) in enumerate(zip(GRID, mean, strict=True))
    ]


def evaluate(key, item, logit_tables, baseline):
    marginals, context = logit_tables
    shared = context.mean(axis=0)
    distance = spatial(item["calls"], baseline[0]) * baseline[1]

    def predictors(v, i):
        return np.stack([context[v, i], shared[i], context[1 - v, i], distance[i]])

    targets = np.array([a in "AT" for a in item["seqs"][0][512:1536]])
    out = []
    for setting, (guard, reverse) in CASES.items():
        (matched, common, swap, simple, uniform, kl), counts = row_scores(
            item, predictors, guard, reverse
        )
        gains = dict(
            zip(
                MAIN,
                [
                    matched - common,
                    matched - swap,
                    matched - uniform,
                    matched - simple,
                    common - simple,
                    kl,
                ],
                strict=True,
            )
        )
        row = {
            "region": key,
            "setting": setting,
            **counts,
            "matched_score": matched,
            **gains,
        }
        if not reverse:
            row.update(
                profile(
                    item["calls"], item["version"], marginals, targets & (D > guard)
                )
            )
        out.append(row)
    return out


def aggregate(rows):
    """Use identical bootstrap indices for paired contrasts, retaining each region."""
    results = []
    labels = {"primary", "far"}
    for setting in CASES:
        group = [r for r in rows if r["setting"] == setting]
        keys = list(MAIN)
        if setting in labels:
            keys += ["site_gain", "site_vs_constant", "site_kl"]
        x = np.array([[r[k] for k in keys] for r in group])
        require(np.isfinite(x).all() and len(group) > 1, "Missing score")
        n = len(x)
        samples = np.random.default_rng(71423).integers(n, size=(10000, n))
        lo, hi = np.quantile(x[samples].mean(axis=1), [0.025, 0.975], axis=0)
        for j, col in enumerate(x.T):
            leave = (col.sum() - col) / (n - 1)
            results.append(
                {
                    "setting": setting,
                    "contrast": keys[j],
                    "regions": n,
                    "positive": int((col > 1e-12).sum()),
                    "negative": int((col < -1e-12).sum()),
                    "mean": col.mean(),
                    "lower": lo[j],
                    "upper": hi[j],
                    "omit_low": leave.min(),
                    "omit_high": leave.max(),
                }
            )
    return results


def write(path, rows):
    def fmt(x):
        return f"{x:.12g}" if isinstance(x, (float, np.floating)) else x

    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: fmt(v) for k, v in row.items()})


def run(d, dest, dev_only=False):
    dest.mkdir(parents=True, exist_ok=True)
    best, candidates = fit(d)
    print("Distance fit on chr20", best, flush=True)
    write(dest / "distance.csv", candidates)
    coverage = []
    for dev in [True] if dev_only else [True, False]:
        rows = []
        for key, stats, item in panel(d, dev):
            coverage.append(
                dict(region=key, split="development" if dev else "test", **stats)
            )
            if stats["pass"]:
                rows.extend(evaluate(key, item, logits(d, key, item), best))
        split = "development" if dev else "test"
        require(len(rows) >= (4 if dev else 24) * len(CASES), "Insufficient data")
        write(dest / (split + "_regions.csv"), rows)
        write(dest / (split + ".csv"), aggregate(rows))
        print(split, len(rows) // len(CASES), "regions evaluated", flush=True)
    write(dest / "coverage.csv", coverage)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--dev-only", action="store_true")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate", args.dev_only)
