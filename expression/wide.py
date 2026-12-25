"""Optional audit of the effect of measuring more of the reporter.

Rebuild from the public GEO files. In-memory arrays contain only binary calls
from complete rows. No molecular identifiers are used.
"""

import argparse
import csv
import gzip
import hashlib
import io
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

from activation.tables import table
from .source import (
    ROOT,
    REGIONS,
    DOSES,
    REPS,
    LABELS,
    MODES,
    REF,
    layout,
    chunks,
    require,
    get_bytes,
)
from .model import basis, LOG2, PENALTY


def read_files(directory, mode, assay="reporter"):
    ref = get_bytes(directory / REF.split("/")[-1] if directory else None, REF)
    width, valid, selected = layout(ref)[assay]
    arrays = {}
    with (ROOT / "manifest.csv").open(encoding="ascii", newline="") as f:
        for r in csv.DictReader(f):
            if r["mode"] != mode or r["assay"] != assay:
                continue
            url = r["url"]
            data = get_bytes(directory / url.split("/")[-1] if directory else None, url)
            require(hashlib.sha256(data).hexdigest() == r["sha256"], "Matrix checksum")
            data_rows = []
            with gzip.GzipFile(fileobj=io.BytesIO(data)) as stream:
                for block in chunks(stream, width, REGIONS[assay]):
                    data_rows.append(block[:, valid])
            a = np.vstack(data_rows)
            require(len(a) == int(r["rows"]), "Matrix height")
            ok = (a != 2).all(axis=1)
            arrays[int(r["dose"]), int(r["rep"]), r["sort"]] = a[ok]
    require(set(arrays) == set(product(DOSES, REPS, LABELS)), "Missing library")
    return arrays, valid, selected["motif" if assay == "reporter" else "spike"]


def codes(x):
    return (x @ (1 << np.arange(x.shape[1] - 1, -1, -1))).astype(np.int32)


def longest(a, positions):
    """Span between first and last protected calls of the widest run, inclusive."""
    top = np.zeros(len(a), np.int16)
    first = np.zeros_like(top)
    start = True
    for col, pos in enumerate(positions):
        if pos < 250 or pos > 554:
            continue
        on = a[:, col] == 1
        first = np.where(start, np.int16(pos), first)
        top = np.maximum(top, np.where(on, pos - first + 1, 0))
        start = ~on
    return top


def compress(a, valid, cols):
    ids = [valid.index(pos) for pos in cols]
    other = [j for j in range(len(valid)) if j not in ids]
    require(len(other) == 39, "Unexpected non-motif grid")
    local = [
        codes(a[:, [i - 1, i, j, j + 1]])
        for i, j in zip(ids[::2], ids[1::2], strict=True)
    ]
    # Exact lookup indices for the other 39 linear effects, 13 at a time.
    parts = [codes(a[:, other[k : k + 13]]) for k in (0, 13, 26)]

    def runbin(raw):
        return np.searchsorted(
            (1, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200, 240),
            longest(raw, valid),
            side="right",
        )

    return np.vstack(
        (codes(a[:, ids]), a.sum(axis=1), *parts, *local, runbin(a), runbin(1 - a))
    ).astype(np.int32)


def design(local, pairs):
    # Each entry is a small table addressed by a whole column of codes. None
    # represents the identity, i.e. a plain categorical contribution.
    _, matrices = basis(14)
    if local and pairs:
        x = np.column_stack(
            [matrices["baseline"], matrices["full"][:, matrices["local"].shape[1] :]]
        )
    else:
        x = matrices["full" if pairs else "baseline"]
    bits = (np.arange(8192)[:, None] >> np.arange(12, -1, -1)) & 1
    other = (2.0 * bits - 1) / np.sqrt(39)
    tables = [x, None, other, other, other]
    sizes = [x.shape[1], 54, 13, 13, 13]
    if local:
        tables += [np.eye(16) / np.sqrt(7)] * 7 + [None]
        sizes += [16] * 7 + [13]
    return tables, np.cumsum([1] + sizes)


def linear(x, tables, offsets, w):
    z = np.full(x.shape[1], w[0])
    for code, t, lo, hi in zip(x, tables, offsets, offsets[1:]):
        b = w[lo:hi]
        z += (b if t is None else t @ b)[code]
    return z


def gradient(x, tables, offsets, error):
    grad = np.empty(offsets[-1])
    grad[0] = error.sum()
    for code, t, lo, hi in zip(x, tables, offsets, offsets[1:]):
        size = hi - lo if t is None else len(t)
        block = np.bincount(code, weights=error, minlength=size)
        grad[lo:hi] = block if t is None else t.T @ block
    return grad


def classify(x, weights, test, local, pairs):
    """Signed weights encode the two classes, + for On, - for Off."""
    tables, offsets = design(local, pairs)
    f = np.abs(weights)
    on = np.maximum(weights, 0)

    def objective(w):
        z = linear(x, tables, offsets, w)
        residual = f * expit(z) - on
        loss = f @ np.logaddexp(0, z) - on @ z + 0.5 * PENALTY * (w[1:] @ w[1:])
        grad = gradient(x, tables, offsets, residual)
        grad[1:] += PENALTY * w[1:]
        return loss, grad

    fit = minimize(
        objective,
        np.zeros(offsets[-1]),
        jac=True,
        method="L-BFGS-B",
        options={"gtol": 1e-8, "ftol": 2e-13, "maxiter": 400, "maxcor": 25},
    )
    require(max(abs(fit.jac)) < 2e-7, "Wide classifier did not converge")
    return linear(test, tables, offsets, fit.x)


def combine(rows):
    return np.ascontiguousarray(np.column_stack(rows)), np.concatenate(
        [
            np.full(v.shape[1], (1 if i % 2 else -1) / (len(rows) * v.shape[1]))
            for i, v in enumerate(rows)
        ]
    )


def metrics(z, w):
    bits = (abs(w) @ np.logaddexp(0, z) - np.maximum(w, 0) @ z) / LOG2
    _, idx = np.unique(np.round(z, 10), return_inverse=True)
    off = np.bincount(idx, weights=2 * np.maximum(-w, 0))
    on = np.bincount(idx, weights=2 * np.maximum(w, 0))
    auc = on @ (np.cumsum(off) - off * 0.5)
    return bits, auc


def audit(arrays, valid, cols, mode, comparisons=("all_sites", "local", "accessible")):
    encoded = {k: compress(a, valid, cols) for k, a in arrays.items()}
    results = []
    for rep, dose in product(REPS, DOSES):
        train, y = combine(
            [encoded[d, 3 - rep, label] for d in DOSES if d != dose for label in LABELS]
        )
        test, w = combine([encoded[dose, rep, label] for label in LABELS])
        for name in comparisons:
            local = name != "all_sites"
            # All other features have the same span under a complete reversal
            # of binary calls. Only which type of run is scored changes.
            require(name in ("all_sites", "local", "accessible"), "Unknown wider model")
            train_x = (
                train[:-1] if name != "accessible" else np.delete(train, -2, axis=0)
            )
            test_x = test[:-1] if name != "accessible" else np.delete(test, -2, axis=0)
            values = [
                metrics(classify(train_x, y, test_x, local, pairs), w)
                for pairs in (False, True)
            ]
            (l0, a0), (l1, a1) = values
            row = dict(
                mode=mode,
                comparison=name,
                rep=rep,
                dose=dose,
                train=len(y),
                test=len(w),
                baseline_bits=l0,
                baseline_auc=a0,
                paired_bits=l1,
                paired_auc=a1,
                gain_bits=l0 - l1,
                gain_auc=a1 - a0,
            )
            results.append(row)
            print(
                f"{mode} {rep} {dose} {name:10} {l0 - l1:+.5f} bits {a1 - a0:+.5f} AUROC",
                flush=True,
            )
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--directory",
        type=Path,
        help="Local GEO inputs. Otherwise download reporter files.",
    )
    p.add_argument("--mode", choices=MODES, default="dedup")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = audit(*read_files(args.directory, args.mode), args.mode)
    table(f"wide_{args.mode}", rows, args.write, directory=ROOT / "results")


if __name__ == "__main__":
    main()
