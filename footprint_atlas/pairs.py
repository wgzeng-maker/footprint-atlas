"""Every eligible pair is counted. Only a small labeled sample goes into the picture."""

from dataclasses import dataclass
import numpy as np

from .core import check, scan
from .design import grid
from .cooccurrence import PARTIAL, payload
from . import pair_evidence, pair_limits, pair_repeat, shift_scan, thresholds

PAIR_COLUMNS = (
    "left",
    "right",
    "wt00",
    "wt01",
    "wt10",
    "wt11",
    "alt00",
    "alt01",
    "alt10",
    "alt11",
    "pilot_delta",
    "later_a_delta",
    "later_b_delta",
    "large",
    "quiet_endpoints",
    "pilot_choice",
)
COUNT_COLUMNS = PAIR_COLUMNS + tuple(
    prefix + key for prefix in ("wt", "alt") for key in PARTIAL
)
MEASURED_COLUMNS = COUNT_COLUMNS + thresholds.COLUMNS


@dataclass
class Counted:
    info: dict
    table: np.ndarray


def counts(x, ij):
    """Counts on directly observed endpoints. Missing cells enter none of the four."""
    z = (x == 0).astype(float)
    o = (x == 1).astype(float)
    mixed = z.T @ o
    return np.column_stack(
        ((z.T @ z)[ij], mixed[ij], mixed.T[ij], (o.T @ o)[ij])
    ).astype(np.int64)


def partial_counts(x, ij, cells):
    """Recover 0?, 1?, ?0, ?1 and ?? from observed site and pair totals."""
    zero, one = [(x == k).sum(0, dtype=np.int64) for k in (0, 1)]
    i, j = ij
    a, b, c, d = cells.T
    single = np.column_stack(
        [zero[i] - a - b, one[i] - c - d, zero[j] - a - c, one[j] - b - d]
    )
    out = np.column_stack([single, len(x) - cells.sum(1) - single.sum(1)])
    check((out >= 0).all(), "Inconsistent pair and site totals")
    return out


def agreement_range(known, n):
    """The exact range follows from choosing all unresolved pairs equal or unequal."""
    same = known[:, 0] + known[:, 3]
    return same / n, (same + n - known.sum(1)) / n


def extract_evidence(row, n_ref, n_alt, predicted, *, detail=False):
    left, right = map(int, row[:2])
    wt, alt = [list(map(int, row[s : s + 4])) for s in (2, 6)]

    def bound(x, n):
        return [(x[0] + x[3]) / n, 1 - (x[1] + x[2]) / n]

    l1, h1 = bound(wt, n_ref)
    l2, h2 = bound(alt, n_alt)
    missed = [0] * 10 if predicted else list(map(int, row[16:26]))
    more = (
        dict(evidence=pair_evidence.payload(wt + missed[:5], alt + missed[5:]))
        if detail
        else {}
    )
    return dict(
        left=left,
        right=right,
        wt=wt,
        alt=alt,
        paired_wt=payload(wt + missed[:5]),
        paired_alt=payload(alt + missed[5:]),
        **more,
        low=l2 - h1,
        high=h2 - l1,
        large=bool(row[13]),
        quiet=bool(row[14]) if predicted else None,
        pilot_choice=bool(row[15]) if predicted else None,
        pilot=int(row[10]) / 64 if predicted else None,
        first=int(row[11]) / 64 if predicted else None,
        second=int(row[12]) / 64 if predicted else None,
    )


def summarize(w, tag, cfg, *, measured=False):
    g = grid(w, tag, cfg)
    p = g.retained
    x, y = g.rows(w, tag, slice(None if measured else 192), measured)
    meta = dict(
        status="scored",
        targets=len(p),
        n_ref=len(x) if measured else max(len(x) - 64, 0),
        n_alt=len(y) if measured else max(len(y) - 64, 0),
        pairs=0,
        large=None,
        quiet=None,
        examples=[],
    )

    columns = COUNT_COLUMNS if measured else PAIR_COLUMNS

    def unresolved(reason):
        return Counted(
            dict(meta, status=reason), np.empty((0, len(columns)), dtype=np.int64)
        )

    if not measured and min(len(x), len(y)) < 192:
        meta.update(n_ref=0, n_alt=0)
    if g.blocked:
        return unresolved("grid_changed")
    if len(p) < 2:
        return unresolved("few_sites")
    if measured and not min(len(x), len(y)):
        return unresolved("no_rows")
    if not measured:
        if min(len(x), len(y)) < 192:
            return unresolved("few_draws")
        if (x < 0).any() or (y < 0).any():
            return unresolved("missing_calls")
    ij = np.triu_indices(len(p), 1)
    i, j = ij
    a, b = (x, y) if measured else (x[64:], y[64:])
    wt, alt = counts(a, ij), counts(b, ij)
    co = np.minimum(wt.sum(1), alt.sum(1))
    meta.update(
        pairs=len(i), jointly_read=int((co > 0).sum()), supported=int((co >= 5).sum())
    )
    table = np.zeros((len(i), len(columns)), dtype=np.int64)
    table[:, 0] = p[i]
    table[:, 1] = p[j]
    table[:, 2:6] = wt
    table[:, 6:10] = alt
    pilot_choice = []
    if measured:
        table[:, 16:21] = partial_counts(a, ij, wt)
        table[:, 21:26] = partial_counts(b, ij, alt)
        # Mark directions robust to arbitrary missing calls on these rows.
        # This is deliberately independent of sampling uncertainty.
        u, v = agreement_range(wt, len(a))
        s, t = agreement_range(alt, len(b))
        strength = np.maximum(0, np.maximum(s - v, u - t))
        large = (co >= 5) & (100 * strength + 1e-12 >= cfg.pair_points)
        quiet = np.zeros(len(i), dtype=bool)
        if not (co >= 5).any():
            meta["status"] = "few_joint_reads"
    else:
        pilot, first, second = (
            scan(x[start : start + 64], y[start : start + 64], ij)
            for start in (0, 64, 128)
        )
        later = first + second
        check(
            np.array_equal(alt[:, 0] + alt[:, 3] - wt[:, 0] - wt[:, 3], later.same),
            "Agreement count mismatch",
        )
        table[:, 10:13] = np.stack([pilot.same, first.same, second.same], axis=1)
        same = (first.same * second.same) > 0
        strength = np.minimum(abs(first.same), abs(second.same)) * same / 64.0
        large = 100 * strength >= cfg.pair_points
        small = (abs(pilot.delta) * 100 <= 64 * cfg.site_points) & (
            abs(later.delta) * 100 <= 128 * cfg.site_points
        )
        quiet = (
            (pilot.same * later.same > 0)
            & (abs(pilot.same) * 100 >= 64 * cfg.pair_points)
            & (abs(later.same) * 100 >= 128 * cfg.pair_points)
            & small[i]
            & small[j]
        )
        k = int(abs(pilot.same).argmax())
        table[k, 15] = 1
        pilot_choice = [k]
        meta.update(
            quiet=int(quiet.sum()),
            whole_quiet=bool(small.all()),
            pilot_repeated=bool(
                large[k] and np.sign(first.same[k]) == np.sign(pilot.same[k])
            ),
        )
    table[:, 13] = large
    table[:, 14] = quiet
    meta["large"] = int(large.sum()) if meta["status"] == "scored" else None

    # Show the strongest repeated links, the most interesting quiet links,
    # and the winner fixed using the pilot only. Always retain the complete table.
    def best(mask, n):
        at = np.flatnonzero(mask)
        return list(at[np.argsort(-strength[at], kind="stable")[:n]])

    chosen = best(large, 4) + best(quiet, 4) + pilot_choice
    if measured and not chosen and (co >= 5).any():
        chosen = [int(np.argmax(co))]
    meta["information"], additional = pair_limits.overview(table, cfg.pair_points)
    if not measured:
        indices, blocks = pair_repeat.tables(x, y)
        meta["repeat"], fixed = pair_repeat.inspect_blocks(
            indices, blocks, p, cfg.pair_points
        )
        original = (
            w.measured.get("WT") if w.archive_original or cfg.mode == "both" else None
        )
        meta["shifts"] = shift_scan.choose(
            indices, blocks, p, meta["repeat"], w.positions["WT"], original
        )
        additional.extend(fixed)
    meta["examples"] = [
        extract_evidence(table[k], len(a), len(b), not measured, detail=True)
        for k in dict.fromkeys(chosen + additional)
    ]
    return Counted(meta, table)
