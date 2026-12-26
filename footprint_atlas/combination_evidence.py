"""Keep the pilot's event fixed on later model draws and the measured original."""

from functools import lru_cache
from itertools import product

import numpy as np

from .combination_math import additive, tail
from .combination_search import codes, BATCH
from .core import check


@lru_cache(maxsize=64)
def _states(family, event):
    """For every possible ternary row, can a completion lie in or out of E?"""
    width = {"site": 1, "pair": 2, "triangle": 3}[family]
    full = np.asarray(list(product(range(2), repeat=width)))
    yes = np.isin(codes(full, tuple(range(width)), family), event)
    partial = np.asarray(list(product((-1, 0, 1), repeat=width)))
    ok = np.all((partial[:, None, :] < 0) | (partial[:, None, :] == full), axis=-1)
    return (ok & yes).any(axis=1), (ok & ~yes).any(axis=1)


def coverage(rows, h, event):
    if rows is None or not h.columns:
        return None
    x = rows[:, h.columns]
    n = len(x)
    out = dict(
        n=n, complete=int((x >= 0).all(1).sum()), blank=int((x < 0).all(1).sum())
    )
    if not event:
        # There is no selected nonempty event. Count geometry only.
        return out
    if h.span:
        need = h.span[-1]
        low = (x == 1).sum(1)
        high = low + (x < 0).sum(1)
        yes, no = low >= need, high < need
        if event == (0,):
            yes, no = no, yes
    else:
        can_in, can_out = _states(h.family, tuple(event))
        ix = (x.astype(int) + 1) @ (3 ** np.arange(x.shape[1] - 1, -1, -1))
        yes, no = ~can_out[ix], ~can_in[ix]
    inside = int(yes.sum())
    outside = int(no.sum())
    return dict(**out, inside=inside, outside=outside, unknown=n - inside - outside)


def histogram(values, size):
    # [sample, version, cell]. Only binary or four-cell histograms.
    versions, r = values.shape
    check(
        (versions, r) == (3, 3 * BATCH),
        "Expected three batches for WT and both single edits",
    )
    cells = values.reshape(3, 3, BATCH)
    ids = cells + np.arange(9).reshape(3, 3, 1) * size
    return (
        np.bincount(ids.ravel(), minlength=9 * size)
        .reshape(3, 3, size)
        .transpose(1, 0, 2)
        .tolist()
    )


def pair_status(x, cols):
    """Feasibility of each local 2x2 table, on each of three batches."""
    bits = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        tables = histogram(codes(x, (cols[i], cols[j]), "pair"), 4)
        bits.append([not additive(*row)[2] for row in tables])
    return [list(z) for z in zip(*bits, strict=True)]


def check_event(hit, x, sites, observed, total):
    """Test only when E is non-empty. Keep all opportunities in total."""
    check(type(total) is int and total > 0, "Require a positive screen size")
    q, event, score = hit.violation
    base = dict(
        family=hit.family,
        searched=hit.searched,
        eligible=hit.eligible,
        tied=hit.tied,
        sites=[int(sites[c]) for c in hit.columns],
        span=list(hit.span),
        event=list(event),
        coverage=coverage(observed, hit, event),
    )
    if not q:
        return dict(**base, status="unresolved")
    values = codes(x, hit.columns, hit.family, hit.span)
    tables = histogram(values, len(q))
    check(tuple(map(tuple, tables[0])) == hit.pilot, "Direct pilot counts disagree")
    base.update(tables=tables)
    if hit.family == "triangle":
        pairs = pair_status(x, hit.columns)
        check(all(pairs[0]), "Invalid pilot pair margins for a triple")
        base["valid_pairs"] = pairs
    if not event:
        return dict(**base, status="no warning")
    membership = np.zeros(len(q), dtype=np.int8)
    membership[list(event)] = 1
    y = membership[values.astype(int)]
    row = y[0] - y[1] - y[2]
    change = row.reshape(3, BATCH).sum(1).tolist()
    check(change[0] == score, "Pilot event does not witness the claimed shortfall")
    later = row[BATCH:]
    m = int(np.count_nonzero(later))
    prob = tail(m, change[1] + change[2])
    passed = min(change) * 20 >= BATCH and 20 * total * prob <= 1
    status = (
        "passed" if passed else "repeated" if min(change) * 20 >= BATCH else "weakened"
    )
    return dict(
        **base,
        status=status,
        change=change,
        m=m,
        p=float(prob),
        blocks=later.reshape(-1, 16).sum(1).tolist(),
    )


def case(space, grid, i, j, total):
    """One edit pair. The discovery code sees only the pilot draws."""
    x = grid.versions[[0, i, j]]
    return [
        check_event(hit, x, grid.sites, grid.original, total)
        for hit in space.choose(i, j)
    ]
