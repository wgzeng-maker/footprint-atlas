"""Keep training fixed while reversing which expression group got more drug."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np

from activation.tables import table
from .allpairs import Quadratic, stack
from .model import basis, logistic
from .source import REPS, DOSES, LABELS, ROOT, REGIONS, MODES, require
from .wide import read_files, codes, metrics

AREAS = ("whole", "without_promoter", "promoter", "spike")


def doses(high):
    require(high in (4, 5), "Unexpected comparison")
    return {
        "low_on": (2, high),
        "low_off": (high, 2),
        "both_low": (2, 2),
        "both_high": (high, high),
    }


def blocks(valid, cols, name):
    require(name in AREAS, "Unknown region")
    if name == "promoter":
        keep = [j for j, k in enumerate(valid) if k <= 195]
        return keep, []
    keep = [j for j, k in enumerate(valid) if name != "without_promoter" or k > 195]
    anchors = [keep.index(valid.index(i)) for i in cols]
    return keep, anchors


def apply(train, weights, tests, indices):
    """Calculate one pair of scores per row without using any test labels."""
    if not indices:
        # The 11 positions on the promoter side have no motif count.
        # Compress complete calls using the basis from the earlier screen.
        require(train.shape[1] == 11, "Unexpected promoter grid")
        _, mat = basis(11)
        cells = codes(train)
        hist = np.array(
            [
                np.bincount(
                    cells, weights=2 * np.maximum(sign * weights, 0), minlength=2048
                )
                for sign in (-1, 1)
            ]
        )
        co = np.stack([logistic(mat[m], hist) for m in ("baseline", "full")])
        return {k: co[:, codes(x)] for k, x in tests.items()}
    tr = Quadratic(train, weights, indices)
    b = tr.fit()
    pair = tr.fit(b)
    del tr
    out = {}
    for k, x in tests.items():
        te = Quadratic(x, np.zeros(len(x)), indices)
        out[k] = np.stack([te.logits(b), te.logits(pair)])
        del te
    return out


def assess(pred, on, off):
    a = pred[off, "OFF"]
    b = pred[on, "ON"]
    labels = np.r_[
        np.full(a.shape[1], -0.5 / a.shape[1]), np.full(b.shape[1], 0.5 / b.shape[1])
    ]
    before, after = np.column_stack([a, b])
    x, y = metrics(before, labels)
    v, w = metrics(after, labels)
    return dict(
        n_on=b.shape[1],
        n_off=a.shape[1],
        baseline_bits=x,
        baseline_auc=y,
        paired_bits=v,
        paired_auc=w,
        gain_bits=x - v,
        gain_auc=w - y,
    )


def fold(arrays, indices, rep, high):
    require(rep in REPS and high in (4, 5), "Unexpected holdout")
    train, weights = stack(arrays, [d for d in DOSES if d not in (2, high)], 3 - rep)
    tests = {(d, g): arrays[d, rep, g] for d, g in product((2, high), LABELS)}
    pred = apply(train, weights, tests, indices)
    return len(train), pred


def analysis(arrays, valid, cols, mode, assay):
    names = AREAS[:3] if assay == "reporter" else ("spike",)
    rows = []
    for name in names:
        keep, indices = blocks(valid, cols, name)
        grid = (
            arrays
            if len(keep) == len(valid)
            else {k: np.ascontiguousarray(v[:, keep]) for k, v in arrays.items()}
        )
        for rep, high in product(REPS, (4, 5)):
            n, pred = fold(grid, indices, rep, high)
            for target, (on, off) in doses(high).items():
                scores = assess(pred, on, off)
                rows.append(
                    dict(
                        mode=mode,
                        area=name,
                        rep=rep,
                        high=high,
                        contrast=target,
                        on=on,
                        off=off,
                        sites=len(keep),
                        train=n,
                        **scores,
                    )
                )
                if target == "low_on":
                    print(
                        f"{mode} {name} r{rep} 2 vs {high}   AUROC {scores['paired_auc']:.4f}   loss {scores['paired_bits']:.4f}",
                        flush=True,
                    )
            del pred
        del grid
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--mode", choices=MODES, default="dedup")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    rows = []
    for assay in REGIONS:
        rows.extend(
            analysis(*read_files(args.directory, args.mode, assay), args.mode, assay)
        )
    table("transfer_" + args.mode, rows, args.write, directory=ROOT / "results")
    print(args.mode, "64 fixed-training comparisons complete.")


if __name__ == "__main__":
    main()
