"""Compare pilot ranking rules under matched edit budgets and alternate splits."""

from collections import Counter
from math import comb, ceil
import numpy as np

from gates import repeat
from triage import scores, reason

RULES = ("mean", "peak", "mae", "rms", "cross", "pair", "surplus", "motif", "random")


def rotations(key, x, y, p, q, guard):
    for i in (0, 1, 2) if guard == 5 else (0,):
        f, a, b = (q[j] for j in (i, (i + 1) % 3, (i + 2) % 3))
        use = slice(64 * i, 64 * i + 64)
        r = scores(x[use], y[use], p, f)
        yield dict(
            edit=key,
            guard=guard,
            block=i + 1,
            **r,
            decision=reason(r),
            target=int(repeat(a, b, 10).any()),
            strict=int(np.any((a.hits() != 0) & (a.hits() == b.hits()))),
        )


def capacity(rows, rules):
    counts = Counter(r["edit"][:3] for r in rows)
    for method in rules:
        chosen = [r for r in rows if method(r)]
        windows = len({r["edit"][:3] for r in chosen})
        yield dict(
            kept=len(chosen),
            windows_retained=windows,
            detected=sum(r["target"] for r in chosen),
            full_draws=192 * (len(rows) + len(counts)),
            screened_draws=64 * (len(rows) + len(counts))
            + 128 * (len(chosen) + windows),
        )


def robustness(rows):
    for guard, block in sorted({(r["guard"], r["block"]) for r in rows}):
        cohort = [r for r in rows if r["guard"] == guard and r["block"] == block]
        tests = {
            "mean": lambda r: r["mean"] > 0.05,
            "site": lambda r: r["peak"] > 0.05,
            "combined": lambda r: r["decision"] != "defer",
        }
        for name, results in zip(tests, capacity(cohort, tests.values()), strict=True):
            yield dict(
                guard=guard,
                block=block,
                method=name,
                edits=len(cohort),
                hits=sum(r["target"] for r in cohort),
                **results,
            )


def draw_estimate(rows, k):
    n = len(rows)
    counts = Counter(r["edit"][:3] for r in rows)
    return sum(1 - comb(n - m, k) / comb(n, k) for m in counts.values())


def rank(rows, method, k):
    """Deterministic tie break plus sharp worst and best hit totals at the cutoff."""
    n = len(rows)
    if not 1 <= k <= n:
        raise ValueError("Out-of-range edit budget")
    base = 64 * (len(rows) + len({r["edit"][:3] for r in rows}))
    if method == "random":
        windows = draw_estimate(rows, k)
        return dict(
            windows=windows,
            draws=base + 128 * (k + windows),
            tied=n,
            **{
                target: k * sum(r[target] for r in rows) / n
                for target in ("target", "classifier", "deep")
            },
        )
    ordered = sorted(rows, key=lambda r: (-r[method], r["edit"]))
    cutoff = ordered[k - 1][method]
    high = [r for r in ordered if r[method] > cutoff]
    tie = [r for r in ordered if r[method] == cutoff]
    left = k - len(high)
    locked = sum(r["target"] for r in high)
    available = sum(r["target"] for r in tie)
    chosen = ordered[:k]
    windows = len({r["edit"][:3] for r in chosen})
    cost = base + 128 * (k + windows)
    return dict(
        windows=windows,
        draws=cost,
        tied=len(tie),
        cutoff=cutoff,
        min_hits=locked + max(0, left - (len(tie) - available)),
        max_hits=locked + min(left, available),
        **{
            target: sum(r[target] for r in chosen)
            for target in ("target", "classifier", "deep")
        },
        **({"draws_without_pilot": 192 * (k + windows)} if method == "motif" else {}),
    )


def joined(tables):
    primary = {r["edit"]: r for r in tables["primary"]}
    flags = {r["edit"]: r for r in tables["gates"]}
    for r in tables["rotations"]:
        if r["guard"] != 5 or r["block"] != 1:
            continue
        row, hit = primary[r["edit"]], flags[r["edit"]]
        if r["target"] != hit["pair_10"] or abs(r["peak"] - row["pilot_peak"]) > 1e-9:
            raise ValueError("Changed split")
        weight = -1.0
        if row["motif_status"] == "scored":
            weight = max(0.0, row["wt_bits"]) * max(
                0.0, row["wt_bits"] - row["edit_bits"]
            )
        yield dict(
            **r,
            motif=weight,
            classifier=hit["rule_10"],
            deep=hit.get("best_extra_10", 0),
            extra=int("extra_n" in hit),
        )


def comparison(tables):
    base = list(joined(tables))
    for panel in ("all", "singles", "doubles", "R", "W", "extra"):
        data = [
            r
            for r in base
            if panel == "all"
            or r["edit"][0] == panel
            or (panel == "singles" and "+" not in r["edit"])
            or (panel == "doubles" and "+" in r["edit"])
            or (panel == "extra" and r["extra"])
        ]
        n = len(data)
        sizes = {sum(r["peak"] > 0.05 for r in data)}
        if panel == "all":
            sizes.update(ceil(n * percent / 100) for percent in (10, 20, 30, 50))
        for k in sorted(sizes):
            for method in RULES:
                yield dict(
                    panel=panel,
                    edits=n,
                    budget=k,
                    method=method,
                    hits=sum(r["target"] for r in data),
                    classifier_hits=sum(r["classifier"] for r in data),
                    deep_hits=sum(r["deep"] for r in data),
                    **rank(data, method, k),
                )
