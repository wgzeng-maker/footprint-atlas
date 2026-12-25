"""Paired region rankings, fixed budgets and whole-chromosome sensitivity."""

import math
import numpy as np
from signals import check, METHODS, OUTCOMES

DEFAULT = (287, 790)
RANDOM = "uniform"
RULES = (*METHODS, RANDOM)
COMPARISONS = (
    ("pairs", "sites"),
    ("sites", "uniform"),
    ("pairs", "uniform"),
    ("sites", "window"),
    ("sites", "peak_site"),
    ("pairs", "peak_pair"),
)


def prepared(rows):
    rows = sorted(
        (r for r in rows if r["status"] == "scored"), key=lambda r: r["region"]
    )
    check(len(rows) >= 3, "Fewer than three supported regions")
    check(len({r["region"] for r in rows}) == len(rows), "Region reused")
    return rows


def matrix(rows, fields):
    data = np.array([[float(r[k]) for k in fields] for r in rows])
    check(np.isfinite(data).all(), "Invalid score")
    return data


def choose_k(n, fraction):
    a, b = fraction
    check(0 < a <= b, "Invalid budget")
    return (n * a + b - 1) // b


def ranking(rows, fraction=DEFAULT):
    scores = matrix(rows, METHODS)
    order = np.argsort(-scores, axis=0, kind="stable")
    rank = 1 + order.argsort(axis=0)
    n = len(rows)
    k = choose_k(n, fraction)
    selected = rank <= k
    table, regions = [], []
    both = np.logical_and(*selected[:, :2].T)
    for j, m in enumerate(METHODS):
        cut = scores[order[k - 1, j], j]
        table.append(
            dict(
                method=m,
                regions=n,
                slots=k,
                cutoff=cut,
                tied=int((scores[:, j] == cut).sum()),
                tied_kept=int(((scores[:, j] == cut) & selected[:, j]).sum()),
                common_with_sites=int((selected[:, 0] & selected[:, j]).sum()),
                common_with_pairs=int((selected[:, 1] & selected[:, j]).sum()),
            )
        )
    for i, r in enumerate(rows):
        regions.append(
            dict(
                region=r["region"],
                **dict(zip(METHODS, rank[i], strict=True)),
                slot="both"
                if both[i]
                else "sites"
                if selected[i, 0]
                else "pairs"
                if selected[i, 1]
                else "other",
            )
        )
    return table, regions


def rerank(rows, copies, fraction=DEFAULT):
    """Exact weighted replication, including cases where only some copies fit."""
    pilot = matrix(rows, METHODS)
    later = matrix(rows, OUTCOMES)
    copies = np.asarray(copies)
    check(
        copies.ndim == 2
        and copies.shape[1] == len(rows)
        and np.issubdtype(copies.dtype, np.integer)
        and copies.min() >= 0,
        "Expected nonnegative chromosome multiplicities per region",
    )
    n = copies.sum(1)
    check(n.min() > 0, "Empty resample")
    k = choose_k(n, fraction)
    out = np.empty((len(n), len(RULES), len(OUTCOMES)))
    out[:, -1] = (copies @ later) / n[:, None]
    for j, order in enumerate(np.argsort(-pilot, axis=0, kind="stable").T):
        take = copies[:, order]
        # At a tied boundary, the region label (presorted) breaks the tie.
        before = np.cumsum(take, axis=1) - take
        size = np.minimum(take, np.maximum(k[:, None] - before, 0))
        check(np.array_equal(size.sum(1), k), "Budget mismatch")
        out[:, j] = (size @ later[order]) / k[:, None]
    return out


def resample(rows, n=10000, seed=74123, fraction=DEFAULT):
    names, idx = np.unique([r["chromosome"] for r in rows], return_inverse=True)
    m = len(names)
    check(m >= 2, "Need at least two chromosomes")
    copies = np.eye(m, dtype=int)[idx].T
    fixed = rerank(rows, np.ones((1, len(rows)), dtype=int), fraction)[0]
    omit = rerank(rows, 1 - copies, fraction)
    rng = np.random.default_rng(seed)
    pick = rng.integers(m, size=(n, m))
    count = np.zeros((n, m), dtype=np.int32)
    np.add.at(count, (np.arange(n)[:, None], pick), 1)
    # Bound workspace even for a larger comparison.
    boot = np.concatenate(
        [
            rerank(rows, c[:, idx], fraction)
            for c in np.array_split(count, math.ceil(n / 500))
        ]
    )
    return names, fixed, omit, boot


def summarize(rows, n=10000):
    names, fixed, omit, boot = resample(rows, n)
    output, influence = [], []
    for a, b in COMPARISONS:
        j, k = RULES.index(a), RULES.index(b)
        lo, hi = np.quantile(boot[:, j] - boot[:, k], [0.025, 0.975], axis=0)
        delta = omit[:, j] - omit[:, k]
        for s, y in enumerate(OUTCOMES):
            output.append(
                dict(
                    method=a,
                    against=b,
                    outcome=y,
                    first=fixed[j, s],
                    second=fixed[k, s],
                    gap=fixed[j, s] - fixed[k, s],
                    lower=lo[s],
                    upper=hi[s],
                    omit_min=delta[:, s].min(),
                    omit_max=delta[:, s].max(),
                    positive=int((delta[:, s] > 0).sum()),
                    chromosomes=len(names),
                )
            )
            for c, v in zip(names, delta[:, s], strict=True):
                influence.append(dict(method=a, against=b, outcome=y, omit=c, gap=v))
    return output, influence


def alternatives(main, last):
    largest = min(main, key=lambda r: (-float(r["agreement"]), r["region"]))
    panels = [
        ("original", main, DEFAULT),
        ("quarter", main, (1, 4)),
        ("half", main, (1, 2)),
        ("omit_largest", [r for r in main if r is not largest], DEFAULT),
        ("reverse_split", last, DEFAULT),
    ]
    out = []
    for name, rows, fraction in panels:
        selected = choose_k(len(rows), fraction)
        scores = rerank(rows, np.ones((1, len(rows)), dtype=int), fraction)[0]
        for method, values in zip(RULES, scores, strict=True):
            out.append(
                dict(
                    panel=name,
                    n=len(rows),
                    budget=selected,
                    method=method,
                    **dict(zip(OUTCOMES, values, strict=True)),
                )
            )
    return out
