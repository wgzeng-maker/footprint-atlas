"""How much variation across edits can be summarized by a common direction?"""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np

from activation.tables import table
from association.design import assignments
from footprint_atlas import data, directions as d, shapes as sh
from footprint_atlas.core import check

OUT = Path(__file__).resolve().with_name("results")
GUARDS = (5, 49)
KEYS = ("signal", "square", "area", "mean", "one", "two", "three", "own")
VIEWS = d.VIEWS
RATIOS = ("mean", "one", "two", "three", "own", "ratio")


def split(panel, group):
    yield "all", group
    if panel == "W":
        yield "no_pilot", [w for w in group if not w["historical"]]
        for chrom in ("chr8", "chr16"):
            yield chrom, [w for w in group if w["chrom"] == chrom]
    else:
        yield "no_R01", [w for w in group if w["window"] != "R01"]


def to_dict(vals):
    return dict(zip(KEYS, map(float, vals), strict=True))


def to_row(vals, *, individual=False):
    m = to_dict(vals)
    return dict(
        signal=m["signal"] * 1e4,
        square=m["square"] * 1e8,
        area=m["area"] * 1e8,
        **sh.summarize(m, single=individual),
    )


def reduce_panel(records):
    """Ratios always use the unrounded sums, never means of noisy ratios."""
    summary = []
    deletion = []
    for panel in ("R", "W"):
        for guard in GUARDS:
            for view in VIEWS:
                sub = [
                    w
                    for w in records
                    if w["guard"] == guard
                    and w["view"] == view
                    and w["window"].startswith(panel)
                ]
                check(len(sub) == (10 if panel == "R" else 100), "Panel size")
                for group, rows in split(panel, sub):
                    m = np.stack([r["results"] for r in rows])
                    n = len(rows)
                    check(m.shape == (n, 1 + 8, len(KEYS)) and n > 1, "Block panel")
                    full = m[:, 0]
                    label = dict(panel=panel, guard=guard, view=view, group=group)
                    stats = to_row(full.mean(0))
                    contrib = {}
                    for j, k in enumerate(("signal", "square", "area")):
                        top = int(np.argmax(full[:, j]))
                        contrib[k + "_top"] = rows[top]["window"]
                        contrib[k + "_share"] = sh.signal_fraction(
                            full[top, j], full[:, j].sum()
                        )
                        contrib[k + "_positive"] = int((full[:, j] > 0).sum())
                    summary.append(dict(**label, n=n, **stats, **contrib))
                    if group != "all":
                        continue
                    for source, mats in (
                        ("window", (full.sum(0) - full) / (n - 1)),
                        ("seed", m.mean(0)[1:]),
                    ):
                        for j, values in enumerate(mats):
                            omitted = (
                                rows[j]["window"] if source == "window" else str(j + 4)
                            )
                            deletion.append(
                                dict(
                                    **label,
                                    source=source,
                                    omitted=omitted,
                                    **to_row(values),
                                )
                            )
    return summary, deletion


def coverage(grid):
    obs = grid.original
    check(obs is not None, "Missing original measurements")
    counts = (obs >= 0).sum(0)
    return dict(
        sites=len(grid.sites),
        pairs=len(grid.sites) * (len(grid.sites) - 1) // 2,
        wt_reads=len(obs),
        unseen=int((counts == 0).sum()),
        below20=int((counts < 20).sum()),
        complete=int((obs >= 0).all(1).sum()),
        called=float((obs >= 0).mean()),
    )


def gather():
    maps = {r["window"]: r["region"].split(":")[0] for r in assignments()}
    windows = data.checked(data.files("archive"), "predicted")
    seen = Counter()
    records = []
    checks = []
    claims = []
    for w in windows:
        for guard in GUARDS:
            grid = sh.prepare(w, guard)
            check(grid.removed == 0, "Unexpected grid change")
            pilot = int(w.name.startswith("W") and len(grid.tags) < 1 + len(w.edits))
            if guard == 5:
                seen[w.name[0]] += len(grid.tags) - 1
                seen["historical"] += pilot
                row, comparison = sh.contradiction(grid)
                tests = 100 if w.name[0] == "W" else 10
                row["row_bonferroni"] = min(1.0, row["row_p"] * tests)
                row["block_bonferroni"] = min(1.0, row["block_p"] * tests)
                checks.append(row)
                for item in comparison:
                    for key in ("row_p", "block_p"):
                        item[key] = f"{item[key]:.10e}"
                    claims.append(item)
            cov = coverage(grid)
            for view, res in d.compare(grid.versions).items():
                matrix = np.stack([res[k] for k in KEYS], axis=1)
                records.append(
                    dict(
                        window=w.name,
                        chrom=maps[w.name],
                        guard=guard,
                        view=view,
                        historical=pilot,
                        versions=len(grid.tags),
                        **cov,
                        results=matrix,
                    )
                )
    check(seen == {"R": 439, "W": 303, "historical": 8}, "Window inventory")
    by_window = [
        dict(
            **{k: v for k, v in r.items() if k != "results"},
            **to_row(r["results"][0], individual=True),
        )
        for r in records
    ]
    summary, deletion = reduce_panel(records)
    return dict(
        windows=by_window,
        pooled=summary,
        omit=deletion,
        reversals=checks,
        claims=claims,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    results = gather()
    for name, rows in results.items():
        table(name, rows, args.write, OUT)
    for r in results["pooled"]:
        if r["view"] == "whole" and r["group"] == "all":
            print(
                r["panel"],
                "guard",
                r["guard"],
                "one site-derived direction",
                f"{r['one']:.1%}",
                "estimated area ratio",
                f"{r['ratio']:.4f}",
            )
    for panel in "RW":
        rows = [r for r in results["reversals"] if r["window"].startswith(panel)]
        print(
            panel,
            "all four sign checks",
            sum(r["all_four"] for r in rows),
            "of",
            len(rows),
            "passing row and block checks",
            sum(max(r["row_bonferroni"], r["block_bonferroni"]) <= 0.05 for r in rows),
        )


if __name__ == "__main__":
    main()
