"""Descriptive geometry and deliberately compact versions of the pair test."""

from argparse import ArgumentParser
from itertools import product
from statistics import mean
import numpy as np

from .model import allocation, basis, logistic, loss, auc, split
from .source import MODES, DOSES, REPS, LABELS, counts, ROOT, require
from activation.tables import table

POS = np.array([j + step for j in range(273, 514, 40) for step in (1, 22)])


def contrasts():
    bits, design = basis(14)
    i, j = np.triu_indices(len(POS), 1)
    delta = POS[j] - POS[i]
    diff = (bits[:, i] != bits[:, j]).astype(float)
    # Column order in the full model is within-motif, then across motifs.
    same = i // 2 == j // 2
    distances = np.r_[delta[same], delta[~same]]
    products = design["full"][:, design["baseline"].shape[1] :]
    by_space = np.column_stack(
        [
            products[:, distances == step].sum(axis=1) / np.sqrt(sum(distances == step))
            for step in sorted(set(distances))
        ]
    )
    # Averages of adjacent changes relative to an arbitrary reordering
    # of the same number of protected sites. The baseline includes that count.
    center = diff.mean(axis=1)
    indicators = {
        "within": diff[:, delta == 21].mean(axis=1) - center,
        "between": diff[:, delta == 19].mean(axis=1) - center,
        "switches": diff[:, j == i + 1].mean(axis=1) - center,
        "spacing": by_space,
    }
    reduced = {
        name: np.column_stack([design["baseline"], v]) for name, v in indicators.items()
    }
    return bits, i, j, diff, reduced


def analysis(data):
    bits, i, j, mismatch, reduced = contrasts()
    count = bits.sum(axis=1)
    changes = mismatch[:, j == i + 1].sum(axis=1)
    cond = []
    models = []
    edges = []
    distances = []
    for mode, dose, rep in product(MODES, DOSES, REPS):
        tag = dict(mode=mode, dose=dose, rep=rep)
        train, test = split(data, mode, "motif", rep, dose, dose)
        surrogate, _ = allocation(bits, test)
        for name, matrix in reduced.items():
            z = logistic(matrix, train)
            models.append(tag | dict(model=name, bits=loss(z, test), auc=auc(z, test)))
        for t in range(15):
            selected = count == t
            row = tag | dict(protected=t)
            for lab in LABELS:
                weights = data[mode, "motif", dose, rep, lab][1][selected]
                size = int(weights.sum())
                row[lab.lower()] = size
                row[lab.lower() + "_changes"] = (
                    (weights @ changes[selected]) / size if size else None
                )
            cond.append(row)
        effect = 100 * ((test[1] - test[0]) @ mismatch)
        expected = 100 * ((surrogate[1] - surrogate[0]) @ mismatch)
        for left, right, measured, ref in zip(
            POS[i], POS[j], effect, expected, strict=True
        ):
            edges.append(
                tag
                | dict(
                    left=int(left),
                    right=int(right),
                    spacing=int(right - left),
                    delta_pp=measured,
                    expected_pp=ref,
                    residual_pp=measured - ref,
                )
            )
        for span in sorted(set(POS[j] - POS[i])):
            sel = (POS[j] - POS[i]) == span
            distances.append(
                tag
                | dict(
                    spacing=int(span),
                    pairs=int(sum(sel)),
                    delta_pp=effect[sel].mean(),
                    expected_pp=expected[sel].mean(),
                    residual_pp=(effect[sel] - expected[sel]).mean(),
                )
            )
    network = []
    for mode, x, y in product(MODES, POS, POS):
        if x >= y:
            continue
        rows = [
            r for r in edges if r["mode"] == mode and r["left"] == x and r["right"] == y
        ]
        require(len(rows) == 8, "Missing pair")
        v = [r["residual_pp"] for r in rows]
        network.append(
            dict(
                mode=mode,
                left=int(x),
                right=int(y),
                spacing=int(y - x),
                mean_delta_pp=mean(r["delta_pp"] for r in rows),
                mean_residual_pp=mean(v),
                positive=sum(int(q > 0) for q in v),
                minimum_pp=min(v),
                maximum_pp=max(v),
            )
        )
    return dict(
        conditional=cond,
        compact=models,
        edges=edges,
        distance=distances,
        network=network,
    )


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    for tag, rows in analysis(counts()).items():
        table(tag, rows, args.write, directory=ROOT / "results")
    print("All 91 motif pairs, 19 distances and 15 protected counts checked.")


if __name__ == "__main__":
    main()
