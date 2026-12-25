"""Validation of changes in outside positions conditional on a left/right label."""

from itertools import combinations
import numpy as np

from patterns import classify, LABELS, MIN_COUNT

PARTS = ("total", "level", "shape")
MEASURES = ("alignment", "gain")
SITE_FIELDS = "region state position stage n_ref n_alt mean_ref mean_alt edited_minus_original".split()
SCORES = [f"{part}_{kind}" for part in PARTS for kind in MEASURES]


def scores(early, late):
    """Compare two estimates of the same contrast against a zero forecast."""
    alpha, beta = early.mean(), late.mean()
    result = {}
    for k, x, y in (
        ("total", early, late),
        ("level", alpha, beta),
        ("shape", early - alpha, late - beta),
    ):
        alignment = np.mean(x * y)
        result[f"{k}_alignment"] = alignment
        result[f"{k}_gain"] = 2 * alignment - np.mean(x * x)
    return result


def measure(key, positions, masks, threshold, batches, writer=None):
    """Keep all groups in the ledger. Estimate only supported paired contrasts."""
    left, right, outer, _ = masks
    stages = []
    for name, (x, y) in zip(("early", "later"), batches, strict=True):
        codes = tuple(classify(v, left, right, threshold) for v in (x, y))
        values = {}
        for j, label in enumerate(LABELS):
            groups = (x[codes[0] == j], y[codes[1] == j])
            estimates = [
                v[:, outer].mean(axis=0) if len(v) >= MIN_COUNT else None
                for v in groups
            ]
            ok = min(map(len, groups)) >= MIN_COUNT
            if ok:
                values[label] = estimates[1] - estimates[0]
            if writer is not None:
                for i, p in enumerate(positions[outer]):
                    writer.writerow(
                        [
                            key,
                            label,
                            p,
                            name,
                            len(groups[0]),
                            len(groups[1]),
                            *(
                                f"{a[i]:.12g}" if a is not None else ""
                                for a in estimates
                            ),
                            f"{values[label][i]:.12g}" if ok else "",
                        ]
                    )
        stages.append(values)
    labels = sorted(set(stages[0]) & set(stages[1]))
    paired = [
        scores(*(stage[a] - stage[b] for stage in stages))
        for a, b in combinations(labels, 2)
    ]
    row = dict(
        support="usable" if paired else "few_groups",
        labels="|".join(labels),
        pairs=len(paired),
    )
    if paired:
        row.update({k: np.mean([s[k] for s in paired]) for k in SCORES})
    return row


def assess(w, row, masks, writer=None):
    """Use every outside position. Missing data cannot enter the two estimators."""
    info = {k: row[k] for k in ("region", "window", "version", "guard", "changes")}
    if row["status"] != "usable":
        return dict(**info, support="unresolved_map", labels="", pairs=0)
    x, y = w.draws["WT"], w.draws[row["version"]]
    out = measure(
        row["region"],
        w.positions["WT"],
        masks,
        row["threshold"],
        ((x[:64], y[:64]), (x[64:192], y[64:192])),
        writer,
    )
    return dict(**info, **out)
