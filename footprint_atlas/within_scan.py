"""Screen original and single-edit predictions on one locked site grid per window."""

from collections import defaultdict
import csv
import gzip
from pathlib import Path
import numpy as np

from . import data, shapes, within as fit, group_change as groups, store, pair_gap
from .core import check
from .within_view import LABEL

HERE = Path(__file__).resolve().parent
ENGINE = HERE / "_engine"
if ENGINE.is_dir():
    from ._engine.hidden.limits import lower, upper
else:
    from hidden.limits import lower, upper

EXTRA = (ENGINE if ENGINE.is_dir() else HERE.parent) / "hidden" / "extra.csv.gz"
DIGEST = "8e7fac1cb890e44461365695537a91285b2f839597e99d70f7b4b9ab2c101c5f"


def supplements(blocks):
    """Read only the checksum-locked archive supplied with the software."""
    check(store.digest(EXTRA) == DIGEST, "Additional predictions have changed")
    sizes = {b.name: len(b.positions["WT"]) for b in blocks if b.archive_original}
    out = defaultdict(dict)
    with gzip.open(EXTRA, "rt", encoding="ascii", newline="") as f:
        for r in csv.DictReader(f):
            name, tag, n = r["window"], r["version"], int(r["n"])
            check(name in sizes and tag not in out[name], "Unexpected follow-up panel")
            bits = np.frombuffer(bytes.fromhex(r["calls"]), dtype=np.uint8)
            out[name][tag] = np.unpackbits(bits, bitorder="little").reshape(
                n, sizes[name]
            )
    check(
        sum(len(q) - 1 for q in out.values()) == 102 and len(out) == 9,
        "Additional prediction inventory",
    )
    return out


def example():
    """Construct an example with a smaller outcome in a growing group."""
    pos = np.array([12, 31, 64, 92])
    tables = {"WT": [24, 16, 4, 20], "G47T": [15, 1, 25, 23]}
    values = {}
    for tag, counts in tables.items():
        code = np.repeat([0, 1, 2, 3], counts)
        pair = np.column_stack((code // 2, code % 2))
        values[tag] = np.tile(
            np.column_stack([np.arange(64) % 2, pair, np.arange(64) % 2]), (3, 1)
        ).astype(np.uint8)
    return data.Block(
        "demo",
        0,
        100,
        {t: pos for t in tables},
        values,
        {},
        {"G47T": (47,)},
        "Constructed illustration",
        "synthetic",
    )


def pilot_weight(rank, edits):
    check(1 <= rank <= edits, "Invalid pilot rank")
    return 0.5 * (1 / edits + 1 / (rank * (rank + 1)))


def stable(t, alpha):
    """Sufficient condition for the margins to admit unchanged group responses.

    The oriented directions themselves are separate tests. This diagnostic
    bounds both baseline probabilities and the sizes of the two changes.
    """
    n = t["n"]

    def low(k):
        return lower(n, k, alpha / 8)

    def high(k):
        return upper(n, k, alpha / 8)

    x, y = t["w10"] + t["w11"], t["w01"] + t["w11"]
    dx = low(t["x_up"]) - high(t["x_down"])
    drop = high(t["y_down"]) - low(t["y_up"])
    return int(
        dx > 0
        and drop >= 0
        and (1 - high(y)) * dx >= high(x) * drop
        and low(y) * dx >= (1 - low(x)) * drop
    )


def evaluate_groups(first, last, tests):
    x, y = last
    n = len(x)
    counts = fit.counts(x)
    m, b = y[:, 0].mean(), y[:, 1].mean()
    limits = groups.intervals(m, b) if 0 < m < 1 else None
    odds = (
        groups.fixed_odds(counts, m, b)
        if min(counts) > 0 and 0 < m < 1 and 0 < b < 1
        else None
    )
    for group in (0, 1):
        a = x[x[:, 0] == group, 1]
        c = y[y[:, 0] == group, 1]
        stats = {}
        if tests and len(a) and len(c):
            w = groups.weights(*first, group)
            for key, block in (("row", 1), ("block", 16)):
                ev = groups.evidence(x, y, group, w, block).test(tests)
                stats[key + "_adjusted"] = ev["adjusted"]
                stats[key + "_bound"] = ev["bound"]
        yield dict(
            group=group,
            orig_n=len(a),
            orig_pos=int(a.sum()),
            edit_n=len(c),
            edit_pos=int(c.sum()),
            orig=float(a.mean()) if len(a) else None,
            changed=float(c.mean()) if len(c) else None,
            low=float(limits[group][0]) if limits else None,
            high=float(limits[group][1]) if limits else None,
            odds=float(odds[group]) if odds else None,
            original_fraction=len(a) / n,
            edited_fraction=len(c) / n,
            **stats,
        )


def original(grid, lock, x):
    if grid.original is None:
        return {}
    obs = fit.encode(grid.original, lock)
    vectors = (np.array([0]), np.array([1]))
    nine = pair_gap.tables(obs, vectors)[:, 0]
    model = pair_gap.tables(x, vectors)[:, 0]
    detail = pair_gap.gap(nine, model)
    return dict(
        **fit.measured(grid.original, lock),
        cells=list(map(int, nine)),
        gap=detail["distance"],
        event=detail["event"],
        forced=detail["obs_min"],
        predicted=detail["pred_in"],
    )


def review(w, grid, k, more, minimum, tests):
    tag = grid.tags[k]
    a, b = grid.versions[0], grid.versions[k]
    m = len(grid.sites)
    row = dict(
        window=w.name,
        edit=w.key(tag),
        tag=tag,
        base=int(w.edits[tag][0]),
        sites=m,
        ordered=m * (m - 1),
        qualified=0,
    )
    pick = fit.select(a[:64], b[:64], minimum)
    if not pick:
        row["status"] = "no selection"
        return row
    x, y = a[64:], b[64:]
    if tag in more:
        ix = np.searchsorted(w.positions["WT"], grid.sites)
        extra = more[tag]
        check(len(extra) in (64, 320, 832, 3392), "Unexpected archive depth")
        x = np.vstack([x, more["WT"][: len(extra), ix]])
        y = np.vstack([y, extra[:, ix]])
    if len(x) > 128:
        row["initial"] = fit.evaluate(x[:128], y[:128], pick)
    score = fit.evaluate(x, y, pick)
    first = [fit.encode(r[:64], pick) for r in (a, b)]
    last = [fit.encode(r, pick) for r in (x, y)]
    row.update(
        qualified=pick.choices,
        x=int(grid.sites[pick.group]),
        y=int(grid.sites[pick.target]),
        x_event=pick.x,
        y_event=pick.y,
        pilot=pick.pilot_p,
        groups=list(evaluate_groups(first, last, tests)),
        original=original(grid, pick, last[0]),
        **score,
    )
    return row


def mark(row, rank, n, looks, synthetic):
    weight = pilot_weight(rank, n)
    row.update(rank=rank, weight=weight)
    if synthetic:
        row["status"] = "illustration"
        for k in ("p_x", "p_y", "p_with", "row_p", "block_p"):
            row.pop(k)
        return
    row.update(
        adjusted=min(1.0, looks * row["row_p"] / weight),
        uniform=min(1.0, looks * row["row_p"] * n),
        block_adjusted=min(1.0, looks * row["block_p"] / weight),
        stable=int(row["signs"] and stable(row, 0.05 * weight / looks)),
    )
    qualified = row["adjusted"] <= 0.05 and row["feasible"]
    row["status"] = (
        "row candidate"
        if qualified
        else "signs only"
        if row["signs"]
        else "did not repeat"
    )


def run(
    blocks, source, *, guard=5, shared=False, minimum=5, depth=192, base_only=False
):
    check(1 <= minimum <= 32, "Set --min-group from 1 through 32")
    check(
        192 <= depth <= 100000 and depth % 32 == 0,
        "Set --rows to at least 192 in blocks of 32",
    )
    check(source == "input" or depth == 192, "--rows is only for external input")
    check(source == "archive" or not base_only, "--base-only requires --archive")
    n = sum(len(v) == 1 for w in blocks for v in w.edits.values())
    check(n > 0, "Supply one or more single-letter edits")
    synthetic = source == "demo"
    # Preserve the five-look correction in a base-only replay of the archive.
    looks = 5 if source == "archive" else 1
    extra = supplements(blocks) if source == "archive" and not base_only else {}
    rows = []
    windows = []
    for w in blocks:
        singles = sum(len(v) == 1 for v in w.edits.values())
        if not singles:
            windows.append(
                dict(
                    window=w.name,
                    total=len(w.edits),
                    singles=0,
                    grid=[],
                    removed=0,
                    guarded=0,
                    unverified=0,
                )
            )
            continue
        grid = shapes.prepare(w, guard, shared, minimum=1, depth=depth)
        all_sites = set(w.positions["WT"]).intersection(
            *(set(w.positions[k]) for k in grid.tags[1:])
        )
        bad = len(all_sites.intersection(w.uncertain))
        windows.append(
            dict(
                window=w.name,
                total=len(w.edits),
                singles=singles,
                grid=list(map(int, grid.sites)),
                removed=grid.removed,
                unverified=bad,
                guarded=len(all_sites) - bad - len(grid.sites),
            )
        )
        for k in range(1, len(grid.tags)):
            rows.append(
                review(
                    w,
                    grid,
                    k,
                    extra.get(w.name, {}),
                    minimum,
                    0 if synthetic else 2 * n * looks,
                )
            )
    rows.sort(key=lambda r: (r.get("pilot", 2.0), r["window"], r["tag"]))
    for rank, r in enumerate(rows, 1):
        if r["qualified"]:
            mark(r, rank, n, looks, synthetic)
    check(len(rows) == n, "Single-edit inventory mismatch")
    return dict(
        format=LABEL,
        source=source,
        guard=guard,
        shared=shared,
        minimum=minimum,
        depth=depth,
        extra=bool(extra),
        looks=looks,
        windows=windows,
        edits=rows,
    )
