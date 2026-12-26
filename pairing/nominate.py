"""Freeze the ranking from held-chromosome forecasts. Requires the optional tree fits."""

import argparse
import csv
import numpy as np
from activation.tables import table
from footprint_atlas.core import check
from . import features, study

SCALE = 10**6
TARGET = 5
MODES = ("controls", "combined")


def select(ij, ids, base, full, coverage=None):
    """No local response enters the primary ranking. Resolve ties by coordinates."""
    gap = abs(full - base)
    if coverage is not None:
        gap = gap * coverage
    a, b = ij
    order = ids[np.lexsort((b[ids], a[ids], -gap[ids]))]
    seen = set()
    kept = []
    for k in order:
        if a[k] not in seen and b[k] not in seen:
            kept.append(k)
            seen.update((a[k], b[k]))
            if len(kept) == TARGET:
                break
    return kept


def ranking(regions):
    from .trees import score

    predictions = {}
    fits = list(score(regions, track=predictions, models=MODES))
    with (study.RESULTS / "trees.csv").open(encoding="ascii", newline="") as f:
        old = {r["window"]: r for r in csv.DictReader(f)}
    for r in fits:
        check(
            all(abs(float(old[r["window"]][k]) - r[k]) < 1e-9 for k in MODES),
            "Tree score drift",
        )
    picks = []
    panel = []
    for r in regions:
        if r.name not in predictions:
            continue
        q = r.counts["all"]
        a, b = [np.rint(predictions[r.name][m] * SCALE).astype(np.int64) for m in MODES]
        eligible = np.flatnonzero(r.d >= features.CUT)
        for method, mask in (("blind", None), ("coverage", q.reads)):
            keep = select(r.ij, eligible, a, b, mask)
            check(len(keep) == TARGET, "Insufficient disjoint links")
            for n, h in enumerate(keep, 1):
                picks.append(
                    dict(
                        window=r.name,
                        chrom=r.chrom,
                        rule=method,
                        rank=n,
                        left=int(r.positions[r.ij[0][h]]),
                        right=int(r.positions[r.ij[1][h]]),
                        joint=int(q.reads[h]),
                        base=int(a[h]),
                        full=int(b[h]),
                    )
                )
        ok = eligible[q.use[eligible]]
        y = q.target[ok]
        base = a[ok] / SCALE
        full = b[ok] / SCALE
        w = np.ones(len(ok)) / len(ok)
        gain = (full - base) * (2 * y - full - base)
        panel.append(
            dict(
                window=r.name,
                chrom=r.chrom,
                eligible=len(eligible),
                scored=len(ok),
                base=study.brier(w, y, base),
                full=study.brier(w, y, full),
                gain=float(gain.mean()),
                better=float((gain > 0).mean()),
                gap=float(np.abs(full - base).mean()),
                gap_squared=float(np.square(full - base).mean()),
                midpoint=study.brier(w, y, (full + base) / 2),
            )
        )
    return picks, panel


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    picks, panel = ranking(study.inputs())
    check(
        len(picks) == 2 * 100 * TARGET and len(panel) == 100, "Incomplete nominations"
    )
    table("nominations", picks, args.write, directory=study.RESULTS)
    table("all_links", panel, args.write, directory=study.RESULTS)
    print(len(picks), "nominations checked and original losses recovered.")


if __name__ == "__main__":
    main()
