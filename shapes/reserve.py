"""Test the fixed sign contrasts at available depths. Keep row and seed assumptions distinct."""

import argparse
from math import prod
import numpy as np

from activation.tables import table
from hidden.saved import load, tails
from hidden.limits import lower
from hidden.association import common_odds_test
from footprint_atlas import data, shapes, reversal
from footprint_atlas.core import check
from .location import additional
from .run import OUT

DEPTHS = (64, 320, 832, 3392)
TESTS = 10 * (1 + 2 * len(DEPTHS))
ALPHA = 0.05 / TESTS


def cp_bound(n, u, v, alpha=ALPHA):
    # A positive limit is all that can establish a contradiction here.
    # A missing lower limit is never replaced by an assertion of nonnegativity.
    check(0 <= u and 0 <= v and u + v <= n and n > 0, "Bad sign counts")
    if u <= v:
        return None
    d = lower(n, u + v, alpha / 2)
    favorable = lower(u + v, u, alpha / 2)
    bound = d * (2 * favorable - 1)
    return bound if bound > 0 else None


def assess(z):
    check(
        len(z) > 0 and len(z) % 16 == 0 and np.isin(z, [-1, 0, 1]).all(),
        "Invalid seed blocks",
    )
    n = len(z)
    u = int((z == 1).sum())
    v = int((z == -1).sum())
    blocks = z.reshape(-1, 16).mean(1)
    lb = (ALPHA * prod(1 + blocks)) ** (1 / len(blocks)) - 1
    return dict(
        n=n,
        up=u,
        down=v,
        change=float(z.mean()),
        row_p=reversal.tail(u, v),
        block_p=reversal.block_p(blocks),
        row_bound=cp_bound(n, u, v),
        block_bound=float(lb) if lb > 0 else None,
    )


def summarize(group):
    out = {"smallest": min(r["change"] for r in group)}
    for key in ("row", "block"):
        p = max(r[key + "_p"] for r in group)
        limit = min(r[key + "_bound"] or 0.0 for r in group)
        out.update(
            {
                key + "_p": p,
                key + "_adjusted": min(1.0, p * TESTS),
                key + "_min": limit or None,
                key + "_error": limit / 2 or None,
            }
        )
    return out


def cells(x):
    bits = x.astype(int)
    return np.bincount(bits[:, 0] * 2 + bits[:, 1], minlength=4)


def decompose(x, y):
    """Symmetric exact decomposition into change in composition and within groups."""
    a, b = cells(x).reshape(2, 2), cells(y).reshape(2, 2)
    check(min(a.sum(1).min(), b.sum(1).min()) > 0, "Empty conditioning group")
    g, h = a.sum(1) / len(x), b.sum(1) / len(y)
    p, q = a[:, 1] / a.sum(1), b[:, 1] / b.sum(1)
    within = 0.5 * (g + h) @ (q - p)
    composition = 0.5 * (h - g) @ (p + q)
    delta = y[:, 1].mean() - x[:, 1].mean()
    check(abs(delta - within - composition) < 1e-12, "Decomposition mismatch")
    return dict(
        before0=float(p[0]),
        after0=float(q[0]),
        before1=float(p[1]),
        after1=float(q[1]),
        delta=float(delta),
        composition=float(composition),
        within=float(within),
    )


def paired(label, x, y, sites):
    k = len(x) // 2
    check(
        x.shape == y.shape and k % 16 == 0 and len(x) == 2 * k,
        "Unequal counts or split seed",
    )
    tails = [
        common_odds_test(cells(u), cells(v))
        for u, v in ((x[:k], y[k:]), (x[k:], y[:k]))
    ]
    for order, (a, b) in enumerate([sites, sites[::-1]]):
        i, j = (order, 1 - order)
        yield dict(
            **label,
            group=a,
            target=b,
            n=len(x),
            **decompose(x[:, [i, j]], y[:, [i, j]]),
            odds_1=tails[0],
            odds_2=tails[1],
            odds_p=max(tails),
        )


def signed(grid, versions):
    x = grid.versions
    pick = reversal.select(x[:, :64])
    check(pick is not None, "Missing pilot choice")
    ix = [pick.left, pick.right]
    sites = [int(grid.sites[i]) for i in ix]
    check(grid.original is not None, "Missing original WT")
    measured = grid.original[:, ix]
    base = dict(
        window=grid.name,
        left=sites[0],
        right=sites[1],
        reads=len(measured),
        left_called=int((measured[:, 0] >= 0).sum()),
        right_called=int((measured[:, 1] >= 0).sum()),
        both=int((measured >= 0).all(1).sum()),
    )
    tests = []
    boxes = []
    changes = []
    for name, (ia, ib) in [("together", pick.together), ("apart", pick.apart)]:
        a, b = grid.tags[ia], grid.tags[ib]
        pre = x[ia, 64:][:, ix]
        post = x[ib, 64:][:, ix]
        n = min(len(versions.get(a, [])), len(versions.get(b, [])))
        check(n == 0 or n in DEPTHS, "Unbudgeted evaluation depth")
        batch = {"original": (pre, post)}
        if n:
            extra_a = versions[a][:n, ix]
            extra_b = versions[b][:n, ix]
            batch["extra"] = (extra_a, extra_b)
            batch["combined"] = (np.vstack([pre, extra_a]), np.vstack([post, extra_b]))
            if grid.name == "R02" and n > 320:
                batch["suffix"] = (extra_a[320:], extra_b[320:])
        else:
            batch["combined"] = (pre, post)
        for stage, (xx, yy) in batch.items():
            heading = dict(
                window=grid.name, stage=stage, contrast=name, before=a, after=b
            )
            for c, site in enumerate(sites):
                sign = -1 if (c == 1 and name == "apart") else 1
                z = sign * (yy[:, c].astype(int) - xx[:, c].astype(int))
                report = assess(z)
                # The suffix is descriptive. It was not among the nine formal looks.
                if stage == "suffix":
                    for key in ("row_p", "block_p", "row_bound", "block_bound"):
                        report[key] = None
                tests.append(dict(**heading, site=site, sign=sign, **report))
            if grid.name == "R02":
                for t, arr in ((a, xx), (b, yy)):
                    boxes.append(
                        dict(
                            **heading,
                            version=t,
                            n=len(arr),
                            **{
                                f"n{ij}": int(v)
                                for ij, v in zip(
                                    ("00", "01", "10", "11"), cells(arr), strict=True
                                )
                            },
                        )
                    )
                changes.extend(paired(heading, xx, yy, sites))
    summary = []
    for stage in ("original", "extra", "combined"):
        these = [t for t in tests if t["stage"] == stage]
        if len(these) == 4:
            summary.append(
                dict(
                    **base,
                    stage=stage,
                    n1=these[0]["n"],
                    n2=these[2]["n"],
                    **summarize(these),
                )
            )
        else:
            check(stage == "extra", "Skipped selection")
    return tests, summary, boxes, changes


def collect():
    full = tails(load())
    labels = ("details", "reserve", "joint", "conditional")
    out = {k: [] for k in labels}
    for w in data.files("archive"):
        if w.name.startswith("R"):
            grid = shapes.prepare(w)
            results = signed(grid, additional(w, grid, full))
            for k, v in zip(labels, results, strict=True):
                out[k].extend(v)
    # Scientific notation keeps small tails distinguishable from zero.
    for key in ("details", "reserve", "conditional"):
        for result in out[key]:
            for name, v in result.items():
                if name.endswith(("_p", "_adjusted")) and v is not None:
                    result[name] = f"{v:.10e}"
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    results = collect()
    for k, v in results.items():
        table(k, v, args.write, OUT)
    for t in results["reserve"]:
        if t["window"] == "R02":
            print(
                t["stage"],
                t["n1"],
                t["n2"],
                "adjusted paired-row and whole-block p",
                t["row_adjusted"],
                t["block_adjusted"],
            )


if __name__ == "__main__":
    main()
