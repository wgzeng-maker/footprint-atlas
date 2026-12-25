"""An exploratory comparison using every pair in a complete amplicon."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

from .model import PENALTY
from .source import ROOT, MODES, REPS, DOSES, LABELS, REGIONS, require
from .wide import read_files, metrics
from activation.tables import table


class Quadratic:
    """Calculate exact product scores and gradients in blocks without forming N x n^2."""

    def __init__(self, rows, weights, idx):
        self.total = rows.sum(axis=1, dtype=np.int32)
        self.motif = rows[:, idx].sum(axis=1, dtype=np.int32)
        self.x = np.ascontiguousarray(rows, dtype=float)
        self.x *= 2
        self.x -= 1
        self.n = rows.shape[1]
        self.s = len(idx)
        self.left, self.right = np.triu_indices(self.n, 1)
        self.m = len(self.left)
        self.stop1 = self.n + 2
        self.stop2 = self.stop1 + self.s + 1
        self.stop3 = self.stop2 + self.n
        self.w = abs(weights)
        self.on = np.maximum(weights, 0)

    def coefficients(self, v):
        b = v[self.stop2 : self.stop3]
        linear = (b - b.mean()) / np.sqrt(self.n)
        a = v[self.stop3 :]
        if not len(a):
            return linear, None
        half = np.zeros((self.n, self.n))
        half[self.left, self.right] = (a - a.mean()) / (2 * np.sqrt(self.m))
        return linear, half + half.T

    def logits(self, v):
        linear, quad = self.coefficients(v)
        z = (
            v[0]
            + v[1 : self.stop1][self.total]
            + v[self.stop1 : self.stop2][self.motif]
        )
        for i in range(0, len(z), 4096):
            t = slice(i, i + 4096)
            x = self.x[t]
            z[t] += x @ linear
            if quad is not None:
                z[t] += np.einsum("ij,ij->i", x @ quad, x)
        return z

    def objective(self, v):
        z = self.logits(v)
        cost = (
            self.w @ np.logaddexp(0, z) - self.on @ z + 0.5 * PENALTY * (v[1:] @ v[1:])
        )
        resid = self.w * expit(z) - self.on
        grad = np.empty_like(v)
        grad[0] = resid.sum()
        grad[1 : self.stop1] = np.bincount(
            self.total, weights=resid, minlength=self.n + 1
        )
        grad[self.stop1 : self.stop2] = np.bincount(
            self.motif, weights=resid, minlength=self.s + 1
        )
        b = self.x.T @ resid
        grad[self.stop2 : self.stop3] = (b - b.mean()) / np.sqrt(self.n)
        if len(v) > self.stop3:
            outer = np.zeros((self.n, self.n))
            for i in range(0, len(z), 4096):
                t = slice(i, i + 4096)
                x = self.x[t]
                outer += x.T @ (x * resid[t, None])
            a = outer[self.left, self.right]
            grad[self.stop3 :] = (a - a.mean()) / np.sqrt(self.m)
        grad[1:] += PENALTY * v[1:]
        return cost, grad

    def fit(self, base=None):
        init = np.zeros(self.stop3) if base is None else np.r_[base, np.zeros(self.m)]
        fit = minimize(
            self.objective,
            init,
            method="L-BFGS-B",
            jac=True,
            options={"maxcor": 25, "gtol": 1e-8, "ftol": 2e-13, "maxiter": 350},
        )
        require(max(abs(fit.jac)) < 2e-7, "All-pair fit did not converge")
        return fit.x


def stack(arrays, doses, rep):
    rows = [arrays[d, rep, label] for d in doses for label in LABELS]
    weights = [
        np.full(len(x), (-1 if i % 2 == 0 else 1) / (len(rows) * len(x)))
        for i, x in enumerate(rows)
    ]
    return np.vstack(rows), np.concatenate(weights)


def audit(arrays, valid, cols, mode, assay, reps=REPS):
    indices = [valid.index(i) for i in cols]
    results = []
    for rep, dose in product(reps, DOSES):
        train, y = stack(arrays, [d for d in DOSES if d != dose], 3 - rep)
        test, w = stack(arrays, [dose], rep)
        tr = Quadratic(train, y, indices)
        te = Quadratic(test, w, indices)
        base = tr.fit()
        full = tr.fit(base)
        l0, a0 = metrics(te.logits(base), w)
        l1, a1 = metrics(te.logits(full), w)
        results.append(
            dict(
                mode=mode,
                assay=assay,
                rep=rep,
                dose=dose,
                train=len(y),
                test=len(w),
                sites=tr.n,
                pairs=tr.m,
                baseline_bits=l0,
                baseline_auc=a0,
                paired_bits=l1,
                paired_auc=a1,
                gain_bits=l0 - l1,
                gain_auc=a1 - a0,
            )
        )
        print(
            f"{mode} {assay} r{rep} dose {dose}   {l0 - l1:+.5f} bits {a1 - a0:+.5f} AUROC",
            flush=True,
        )
        del tr, te
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path)
    p.add_argument("--mode", choices=MODES, default="dedup")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = []
    for assay in REGIONS:
        rows.extend(
            audit(*read_files(args.directory, args.mode, assay), args.mode, assay)
        )
    table(f"all_pairs_{args.mode}", rows, args.write, directory=ROOT / "results")


if __name__ == "__main__":
    main()
