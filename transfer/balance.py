"""Compare two measured mouse panels with balanced coverage feature means."""

import csv
import argparse
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np
from run import ROOT, HERE, GROUPS, MODES, read, save
from verify import pair_data, human_rule

FEATURES = ["log_depth", "left", "right", "gc", "complete"] + [
    f"mirror{i}" for i in range(6)
]


def mask_features(w, complete):
    pos = w.p.astype(int) - 1024
    use = (abs(pos) >= 33) & (abs(pos) <= 128)
    out = np.zeros(6)
    by = {v: i for i, v in enumerate(pos)}
    n = len(w.x)
    for d in range(129, 512):
        if d in by and -d in by:
            k = int(((w.x[:, by[d]] >= 0) & (w.x[:, by[-d]] >= 0)).sum())
            out[(d - 129) // 64] += k * (k - 1) / (n * (n - 1))
    return np.r_[
        np.log(n),
        (use & (pos < 0)).sum(),
        (use & (pos > 0)).sum(),
        w.gc[use].mean(),
        complete / n,
        out,
    ]


def weights(x, n):
    """First n rows are active. Overlap weights equalize included means."""
    if n < 1 or n >= len(x) or not np.isfinite(x).all():
        raise ValueError("Missing or invalid panel")
    y = (np.arange(len(x)) < n).astype(float)
    sd = x.std(axis=0)
    design = np.column_stack(
        (np.ones(len(y)), (x - x.mean(axis=0)) / np.where(sd > 1e-12, sd, 1.0))
    )
    b = np.zeros(design.shape[1])
    for _ in range(60):
        z = design @ b
        p = np.exp(-np.logaddexp(0.0, -z))
        error = design.T @ (y - p)
        if max(abs(error)) < 1e-9:
            break
        h = design.T @ ((p * (1 - p))[:, None] * design)
        step = np.linalg.lstsq(h, error, rcond=1e-12)[0]
        b += step
    else:
        raise ValueError("No converged fit")
    w = np.where(y == 1, 1 - p, p)
    a = w[:n]
    c = w[n:]
    if not np.isclose(a.sum(), c.sum(), atol=1.0e-8) or a.sum() < 1e-5:
        raise ValueError("Poor overlap")
    a, c = a / a.sum(), c / c.sum()
    if max(abs(a @ x[:n] - c @ x[n:])) > 1e-8:
        raise ValueError("Imbalanced weighted means")
    return a, c


def comparison(mode, a, b):
    """Matrices end in alignment (twice) and predicted contrast squared."""
    n, m = len(a), len(b)
    x = np.vstack([a, b])[:, :-2]
    u, v = weights(x, n)
    kept = min(1 / (u @ u), 1 / (v @ v)) >= 100
    features = []
    for j, feature in enumerate(FEATURES):
        features.append(
            dict(
                mode=mode,
                feature=feature,
                active=x[:n, j].mean(),
                background=x[n:, j].mean(),
                weighted_active=u @ x[:n, j],
                weighted_background=v @ x[n:, j],
            )
        )
    if not kept:
        return [dict(mode=mode, group=g, status="unresolved") for g in GROUPS], features
    rng = np.random.default_rng(62233)
    draws = np.empty((1999, 2))
    values = [a[:, -2] - a[:, -1], b[:, -2] - b[:, -1]]
    for i in range(len(draws)):
        ix = rng.integers(n, size=n)
        jx = rng.integers(m, size=m)
        r, s = weights(x[np.r_[ix, n + jx]], n)
        draws[i] = r @ values[0][ix], s @ values[1][jx]
    estimates = [u @ a[:, -2:], v @ b[:, -2:]]
    rows = []
    for j, g in enumerate((*GROUPS, "active_minus_background")):
        if j < 2:
            w = (u, v)[j]
            sizes = dict(regions=len(w), effective=1 / (w @ w))
            coef = estimates[j]
            boot = draws[:, j]
        else:
            sizes = {}
            coef = estimates[0] - estimates[1]
            boot = draws[:, 0] - draws[:, 1]
        low, high = np.quantile(boot, [0.025, 0.975])
        rows.append(
            dict(
                mode=mode,
                group=g,
                status="descriptive",
                **sizes,
                twice_alignment=coef[0],
                predicted=coef[1],
                gain=coef[0] - coef[1],
                lower=low,
                upper=high,
            )
        )
    return rows, features


def main(dest):
    rule = human_rule()
    with (HERE / "results" / "regions.csv").open(newline="") as f:
        original = {(r["group"], r["mode"], r["region"]): r for r in csv.DictReader(f)}
    results = []
    design = []
    inputs = {
        g: list(read(ROOT / "reliability" / "inputs" / (g + ".bin.gz"))) for g in GROUPS
    }
    for mode in MODES:
        groups = []
        for g, windows in inputs.items():
            rows = []
            for w in windows:
                r = original[g, mode, w.key]
                record = pair_data(w, g, mode, r, rule)
                if record is None:
                    continue
                (_, xy, xx), _, _ = record
                z = mask_features(w, int(r["complete"]))
                rows.append(np.r_[z, 2 * xy @ rule, xx @ (rule * rule)])
            groups.append(np.array(rows))
        out, features = comparison(mode, *groups)
        results.extend(out)
        design.extend(features)
        print(mode, "coverage check complete", flush=True)
    save(dest / "balanced.csv", results)
    save(dest / "features.csv", design)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        main(args.out)
    else:
        with TemporaryDirectory() as tmp:
            main(Path(tmp))
            for name in ("balanced.csv", "features.csv"):
                with (
                    (Path(tmp) / name).open() as a,
                    (HERE / "results" / name).open() as b,
                ):
                    for x, y in zip(csv.DictReader(a), csv.DictReader(b), strict=True):
                        if x.keys() != y.keys():
                            raise ValueError("Different columns")
                        for k in y:
                            if x[k] != y[k] and not np.isclose(
                                float(x[k]), float(y[k]), atol=1e-10, rtol=1e-8
                            ):
                                raise ValueError("Difference in " + k)
        print("Reproduced coverage diagnostics.")
