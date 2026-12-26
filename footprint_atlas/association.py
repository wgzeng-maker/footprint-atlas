"""Keep pilot selection, later association estimates and original coverage separate.

All pair statistics are functions of stored predictions. Each input sequence
is assumed to have independent blocks of 16 draws in corresponding order.
"""

from dataclasses import dataclass

import numpy as np

from . import design, effects, pairs
from .core import check

from .association_view import FIELDS, MEASURED, detail

__all__ = ["Options", "compute", "FIELDS", "detail", "SCALE"]

SCALE = 35 * effects.DENOMINATOR**2


@dataclass(frozen=True)
class Options:
    guard: int = 5
    separation: int = 50
    links: int = 5
    common: bool = False
    shared: bool = False

    def __post_init__(self):
        check(-1 <= self.guard <= 1024, "Guard must be -1 to 1024")
        check(
            self.separation > 0 and 0 <= self.links <= 1000,
            "Positive separation and 0 to 1000 highlighted links required",
        )


def nominate(ledger, separation, limit):
    """Choose from early evidence only, without reusing an endpoint."""
    if not limit:
        return []
    allowed = (
        (ledger[:, 1] - ledger[:, 0] >= separation)
        & (ledger[:, 4] > 0)
        & (ledger[:, 3] != 0)
    )
    k = np.flatnonzero(allowed)
    selected = []
    used = set()
    for index in k[np.argsort(-abs(ledger[k, 3]), kind="stable")]:
        low, high = ledger[index, :2]
        if low in used or high in used:
            continue
        selected.append(int(index))
        used.update((low, high))
        if len(selected) == limit:
            break
    return selected


def _batch(x, y, i, j):
    """Skip every incomplete pair in this section. Preserve the other sections."""
    d, h = np.zeros(len(i), dtype=np.int64), np.full(len(i), -1, dtype=np.int64)
    if len(x) != 64 or len(y) != 64:
        return d, h
    keep = (x >= 0).all(0) & (y >= 0).all(0)
    mask = keep[i] & keep[j]
    if mask.any():
        keys = np.cumsum(keep) - 1
        a = effects.section(x[:, keep], y[:, keep], (keys[i[mask]], keys[j[mask]]))
        d[mask] = a.d
        h[mask] = a.h
    return d, h


def _all_splits(x, y, i, j):
    """Obtain integer sums across all assignments, skipping incomplete data."""
    u, v = np.zeros((2, len(i)), np.int64)
    h = np.full(len(i), -1, np.int64)
    if len(x) != 128 or len(y) != 128:
        return u, v, h
    keep = (x >= 0).all(0) & (y >= 0).all(0)
    idx = np.flatnonzero(keep[i] & keep[j])
    if len(idx):
        keys = np.cumsum(keep) - 1
        ij = keys[i[idx]], keys[j[idx]]
        w, a = (effects.tables(z[:, keep], ij, 8) for z in (x, y))
        for lo in range(0, len(idx), 1024):
            sl = slice(lo, lo + 1024)
            e = effects.divisions(w[:, :, sl], a[:, :, sl])
            for out, value in ((u, e.squared), (v, e.linear), (h, e.weight)):
                out[idx[sl]] = value.sum(0)
    return u, v, h


def evidence(pos, x, y, calls, opt):
    ij = np.triu_indices(len(pos), 1)
    i, j = ij
    ledger = np.zeros((len(i), len(FIELDS)), np.int64)
    ledger[:, 0] = pos[i]
    ledger[:, 1] = pos[j]
    for start, col in ((0, 3), (64, 5), (128, 7)):
        ledger[:, col], ledger[:, col + 1] = _batch(
            x[start : start + 64], y[start : start + 64], i, j
        )
    ledger[:, 9], ledger[:, 10], ledger[:, 11] = _all_splits(x[64:192], y[64:192], i, j)
    if calls is not None and len(calls):
        check(len(calls) < 10**8, "Measurement depth exceeds the supported range")
        cells = pairs.counts(calls, ij)
        partial = pairs.partial_counts(calls, ij, cells)
        ledger[:, MEASURED:] = np.column_stack((cells, partial))
    else:
        ledger[:, MEASURED:] = -1
    probes = nominate(ledger, opt.separation, opt.links)
    if probes:
        ledger[probes, 2] = np.arange(1, len(probes) + 1)
    return ledger, probes


def summarize(ledger, separation, has_original):
    keep = ledger[:, 1] - ledger[:, 0] >= separation
    present = keep & (ledger[:, 11] >= 0)
    weighted = present & (ledger[:, 11] > 0)

    def component(c):
        # Sum in floating point to avoid overflow on very large grids.
        return float(ledger[present, c].mean() / SCALE) if present.any() else None

    num, den = component(9), component(11)
    raw = ledger[:, MEASURED : MEASURED + 4]
    called = raw.sum(1)
    a, b, c, d = raw.T
    eligible = (called >= 20) & (a * d + b * c > 0)

    def count(m):
        return int(np.count_nonzero(m))

    return dict(
        pairs=len(ledger),
        in_scope=count(keep),
        pilot_complete=count(keep & (ledger[:, 4] >= 0)),
        later_complete=count(present),
        supported=count(weighted),
        recorded=count(keep & eligible) if has_original else None,
        recorded_supported=count(weighted & eligible) if has_original else None,
        numerator=num,
        weight=den,
        squared_points=1e4 * num / den if den else None,
    )


def sites(w, tag, retained, opt, blocked):
    ids = {t: {int(p): i for i, p in enumerate(w.positions[t])} for t in ("WT", tag)}
    measured = w.measured.get("WT")
    for p in sorted(set(ids["WT"]) | set(ids[tag])):
        if p not in ids["WT"]:
            status = "gained"
        elif p not in ids[tag]:
            status = "lost"
        elif p in w.uncertain:
            status = "uncertain"
        elif blocked:
            status = "blocked_grid"
        elif p not in retained:
            status = "guard" if not opt.common else "common_exclusion"
        else:
            status = "retained"
        r = dict(position=p, status=status, observed=None, original_protected=None)
        if measured is not None and len(measured) and p in ids["WT"]:
            v = measured[:, ids["WT"][p]]
            r.update(
                observed=int((v >= 0).sum()), original_protected=int((v == 1).sum())
            )
        for t, label in (("WT", "original"), (tag, "alternative")):
            x = w.predictions[t][:192, ids[t][p]] if p in ids[t] else None
            for section, sl in (("pilot", slice(64)), ("later", slice(64, 192))):
                v = None if x is None else x[sl]
                r[label + "_" + section + "_called"] = (
                    None if v is None else int((v >= 0).sum())
                )
                r[label + "_" + section + "_protected"] = (
                    None if v is None else int((v == 1).sum())
                )
        yield r


def compute(w, tag, opt):
    cfg = design.Settings(guard=opt.guard, shared=opt.shared)
    g = design.grid(w, tag, cfg, groups=opt.common)
    # A common grid must include all alternatives or the window is blocked.
    common_change = opt.common and any(
        not np.array_equal(w.positions["WT"], p) for p in w.positions.values()
    )
    blocked = g.blocked or (common_change and not opt.shared)
    pos = g.retained[:0] if blocked else g.retained
    nodes = list(sites(w, tag, set(map(int, pos)), opt, blocked))
    n_ref, n_alt = (len(w.predictions[t]) for t in ("WT", tag))
    measured = w.measured.get("WT")
    n = 0 if measured is None else len(measured)
    if len(pos) >= 2:
        x, y = g.rows(w, tag, slice(192))
        calls = measured[:, g.wt[g.mask]] if n else None
        ledger, selected = evidence(pos, x, y, calls, opt)
    else:
        ledger = np.empty((0, len(FIELDS)), dtype=np.int64)
        selected = []
    info = summarize(ledger, opt.separation, bool(n))
    if blocked:
        reason = "changed_grid"
    elif not info["in_scope"]:
        reason = "no_eligible_pair"
    elif min(n_ref, n_alt) < 192:
        reason = "few_draws"
    elif not info["later_complete"]:
        reason = "missing_predictions"
    elif not info["supported"]:
        reason = "no_informative_pair"
    elif (
        info["later_complete"] < info["in_scope"]
        or info["pilot_complete"] < info["in_scope"]
    ):
        reason = "partial"
    else:
        reason = "computed"
    rec = dict(
        window=w.name,
        edit=w.key(tag),
        version=tag,
        source=w.label,
        substitutions=len(w.edits[tag]),
        grid_changed=g.changed,
        common_change=bool(common_change),
        comparison=reason,
        positions=len(nodes),
        retained=len(pos),
        original_rows=n_ref,
        alternative_rows=n_alt,
        measured_original=n or None,
        mixed_pilot=bool(w.archive_original and w.name in ("R00", "R01")),
        **info,
        probes=[detail(ledger[index]) for index in selected],
    )
    return rec, nodes, ledger
