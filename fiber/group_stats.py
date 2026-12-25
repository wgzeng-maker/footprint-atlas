"""Numerical definitions shared between the measured and predicted maps."""

import numpy as np

LABELS = ("LL", "LH", "HL", "HH")
MIN_COUNT = 5


def require(condition, message):
    if not condition:
        raise ValueError(message)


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
