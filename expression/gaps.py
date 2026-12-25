"""Can one extra number recover the benefit of widening the motif view?"""

import argparse
from itertools import product
from pathlib import Path
import numpy as np
from scipy.special import expit

from .source import DOSES, REPS, LABELS, MODES, ROOT, require
from .model import PENALTY, auc, basis, loss, logistic
from .wide import read_files, codes
from activation.tables import table

# One fixed contrast. Positions strictly between the outer motif readouts,
# excluding the 14 motif-flanking calls. Counts run from zero to thirteen.
G = np.linspace(-1.0, 1.0, 14)


def histograms(arrays, valid, cols):
    inside = [
        j for j, k in enumerate(valid) if min(cols) < k < max(cols) and k not in cols
    ]
    flanks = [valid.index(i) for i in cols]
    require(len(inside) == 13 and len(flanks) == 14, "Reporter layout")
    out = {}
    for key, x in arrays.items():
        z = 14 * codes(x[:, flanks]) + x[:, inside].sum(axis=1, dtype=np.int32)
        out[key] = np.bincount(z, minlength=14 * (1 << 14)).reshape(-1, 14)
    return out


def expanded(matrix, train):
    """Fit [motif design, single gap contrast] without expanding each molecule."""
    mass = train.mean(axis=0)
    used = mass.sum(1) > 0
    m = np.column_stack([np.ones(used.sum()), matrix[used]])
    w = mass[used]
    on = train[1, used] / 2
    reg = np.full(m.shape[1] + 1, PENALTY)
    reg[0] = 0
    v = np.zeros_like(reg)
    for _ in range(50):
        z = (m @ v[:-1])[:, None] + v[-1] * G
        p = expit(z)
        err = w * p - on
        grad = np.r_[m.T @ err.sum(1), (err @ G).sum()] + reg * v
        if np.max(abs(grad)) < 1e-11:
            break
        q = w * p * (1 - p)
        h = np.empty((len(reg), len(reg)))
        h[:-1, :-1] = (m.T * q.sum(1)) @ m
        h[-1, :-1] = h[:-1, -1] = m.T @ (q @ G)
        h[-1, -1] = q.sum(0) @ (G**2)
        h[np.diag_indices_from(h)] += reg
        v -= np.linalg.solve(h, grad)
    else:
        raise ValueError("Gap fit did not converge")
    return (v[0] + matrix @ v[1:-1])[:, None] + v[-1] * G


def analysis(arrays, valid, cols, mode):
    counts = histograms(arrays, valid, cols)
    x = {k: v / v.sum() for k, v in counts.items()}
    bits, b = basis(14)
    matched = bits.sum(axis=1) == 7
    rows = []
    contrasts = [(d, d) for d in DOSES] + [(2, 4), (2, 5)]
    for rep, (on, off) in product(REPS, contrasts):
        train = np.array(
            [
                np.mean(
                    [x[g, 3 - rep, label] for g in DOSES if g not in (on, off)], axis=0
                )
                for label in LABELS
            ]
        )
        held = list(zip((off, on), LABELS, strict=True))
        test = np.array([x[d, rep, label] for d, label in held])
        row = dict(mode=mode, rep=rep, on=on, off=off)
        for d, label in held:
            hist = counts[d, rep, label]
            row[label.lower() + "_rows"] = int(hist.sum())
            row[label.lower() + "_accessible"] = float(
                hist.sum(0) @ np.arange(13, -1, -1) / hist.sum()
            )
            sub = hist[matched]
            row[label.lower() + "_seven"] = int(sub.sum())
            row[label.lower() + "_seven_accessible"] = float(
                sub.sum(0) @ np.arange(13, -1, -1) / sub.sum()
            )
        simple = logistic(G[:, None], train.sum(axis=1))
        row["only_gaps_bits"] = loss(simple, test.sum(axis=1))
        row["only_gaps_auc"] = auc(simple, test.sum(axis=1))
        for key in ("baseline", "full"):
            # Exact same complete rows on both sides, including the narrower view.
            z = logistic(b[key], train.sum(axis=2))
            for name, t, p in (
                (key, test.sum(axis=2), z),
                ("gaps_" + key, test.reshape(2, -1), expanded(b[key], train).ravel()),
            ):
                row[name + "_bits"] = loss(p, t)
                row[name + "_auc"] = auc(p, t)
        rows.append(row)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path)
    p.add_argument("--mode", choices=MODES, default="dedup")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = analysis(*read_files(args.directory, args.mode), args.mode)
    table(f"gaps_{args.mode}", rows, args.write, directory=ROOT / "results")
    print("Eight matched and four cross-dose gap comparisons checked.")


if __name__ == "__main__":
    main()
