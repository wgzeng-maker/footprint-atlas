"""Describe flank groups and measured variation outside them, with explicit masks."""

import argparse
from pathlib import Path
import numpy as np

from benchmark import write
from forecast import POS
from holdout import independent
from panel import panel
from sources import cache_root, require

RADII = (64, 128, 192)
THRESHOLDS = (35, 50, 65)
LABELS = ("LL", "LH", "HL", "HH")
OFFSET = POS - 512
MIN_COUNT = 5


def fraction(y, look, cell):
    if not look.any():
        return None
    return float((y[look] == cell).mean())


def cells(codes, outer, version, rev=None):
    """Keep the supported common fraction of each group and account for the rest."""
    require(
        len(codes) == len(outer) == len(version)
        and (rev is None or len(rev) == len(codes)),
        "Unaligned molecule vectors",
    )
    require(
        np.isin(codes, range(4)).all()
        and np.isin(version, [0, 1]).all()
        and (rev is None or np.isin(rev, [0, 1]).all()),
        "Unknown labels",
    )
    require(
        np.isfinite(outer).all() and ((0 <= outer) & (outer <= 1)).all(),
        "Invalid protection fraction",
    )
    groups = [version == j for j in (0, 1)]
    require(all(g.any() for g in groups), "No molecules in one version")
    full = [float(outer[g].mean()) for g in groups]
    common = within = remaining = 0.0
    rows = []
    for j, label in enumerate(LABELS):
        mask = [g & (codes == j) for g in groups]
        n = [int(t.sum()) for t in mask]
        p, q = [float(count / g.sum()) for count, g in zip(n, groups)]
        a, b = [float(outer[t].mean()) if t.any() else 0.0 for t in mask]
        c = min(p, q) if min(n) >= MIN_COUNT else 0.0
        common += c
        within += c * (a - b)
        remaining += (p - c) * a - (q - c) * b
        row = dict(
            state=label,
            ref=n[0],
            alt=n[1],
            p_ref=p,
            p_alt=q,
            delta=p - q,
            shared_mass=c,
            outer_ref=a if n[0] >= MIN_COUNT else "",
            outer_alt=b if n[1] >= MIN_COUNT else "",
            sd_ref=outer[mask[0]].std(ddof=1) if n[0] >= MIN_COUNT else "",
            sd_alt=outer[mask[1]].std(ddof=1) if n[1] >= MIN_COUNT else "",
        )
        if rev is not None:
            for strand, column in [(0, "forward"), (1, "reverse")]:
                left, right = [fraction(codes, g & (rev == strand), j) for g in groups]
                row[column] = left - right if None not in (left, right) else ""
        rows.append(row)
    require(abs(full[0] - full[1] - within - remaining) < 1e-12, "Lost mass")
    return dict(
        outer_ref=full[0],
        outer_alt=full[1],
        difference=full[0] - full[1],
        common=common,
        within=within,
        remaining=remaining,
    ), rows


def classify(x, left, right, threshold):
    def high(use):
        return 100 * x[:, use].sum(axis=1) >= threshold * use.sum()

    return 2 * high(left).astype(int) + high(right).astype(int)


def describe(key, item, radii=RADII, thresholds=THRESHOLDS):
    """Apply Boolean labels only to complete, covered sites outside the guard."""
    calls, version, rev = item["calls"], item["version"], item["rev"]
    a, b = item["seqs"]
    require(
        len(a) == len(b) == 2048
        and calls.shape == (len(version), 1024)
        and np.isin(calls, [-1, 0, 1]).all(),
        "Unexpected shape or call",
    )
    grid = np.array(
        [i == j and i in "AT" for i, j in zip(a[512:1536], b[512:1536], strict=True)]
    )
    require((calls[:, ~grid] < 0).all(), "Unexpected measurements")
    targets = grid & (abs(OFFSET) > 32)
    complete = targets & (calls >= 0).all(axis=0)
    n = np.bincount(version, minlength=2)
    result, details = [], []
    for radius in radii:
        require(32 < radius < 512, "Choose a radius outside the excluded interval")
        near = abs(OFFSET) <= radius
        left = complete & near & (OFFSET < 0)
        right = complete & near & (OFFSET > 0)
        outer = complete & ~near
        far_l = int((outer & (OFFSET < 0)).sum())
        far_r = int((outer & (OFFSET > 0)).sum())
        enough = min(int(left.sum()), int(right.sum()), far_l, far_r) >= 5
        counts = dict(
            n_ref=int(n[0]),
            n_alt=int(n[1]),
            left=int(left.sum()),
            right=int(right.sum()),
            left_targets=int((targets & near & (OFFSET < 0)).sum()),
            right_targets=int((targets & near & (OFFSET > 0)).sum()),
            outer_left=far_l,
            outer_right=far_r,
            outer_targets=int((targets & ~near).sum()),
        )
        for threshold in thresholds:
            require(0 < threshold <= 100, "Use percentages from 1 to 100")
            info = dict(region=key, radius=radius, threshold=threshold)
            if not enough:
                result.append(dict(**info, **counts, status="unresolved"))
                continue
            codes = classify(calls, left, right, threshold)
            values, rows = cells(codes, calls[:, outer].mean(axis=1), version, rev)
            result.append(dict(**info, **counts, status="usable", **values))
            details.extend(dict(**info, **row) for row in rows)
    return result, details


def run(d, dest):
    totals, details = [], []
    for name, batch in (("initial", panel(d, False)), ("new", independent(d))):
        for k, s, item in batch:
            if not s["pass"]:
                continue
            a, b = describe(k, item)
            totals.extend(dict(panel=name, **r) for r in a)
            details.extend(dict(panel=name, **r) for r in b)
    require(len(totals) == 83 * 9, "Wrong number of annotation settings")
    dest.mkdir(parents=True, exist_ok=True)
    write(dest / "patterns.csv", totals)
    write(dest / "states.csv", details)
    print(
        len(totals),
        "annotation settings,",
        sum(r["status"] == "unresolved" for r in totals),
        "unresolved",
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    run(d, args.out or d / "aggregate")
