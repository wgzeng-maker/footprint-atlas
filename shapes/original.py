"""Check selected original predictions with partial observations, then split every window."""

import argparse
from math import log, sqrt
import numpy as np

from activation.tables import table
from footprint_atlas import (
    data,
    cooccurrence as co,
    directions,
    shapes,
    reversal,
    pair_gap as pg,
)
from footprint_atlas.core import check
from hidden.saved import load, tails
from .location import additional
from .run import OUT
from association.design import assignments


def single(x, t):
    ids = np.array([t[0]]), np.array([t[1]])
    return list(map(int, pg.tables(x, ids)[:, 0]))


def baseline(grid, extra):
    pred = grid.versions
    pick = reversal.select(pred[:, : directions.PILOT])
    if pick is None:
        return
    pair = pick.left, pick.right
    obs = single(grid.original, pair)
    model = pred[0, 64:]
    versions = {"main": model}
    if grid.name == "R02":
        versions["extended"] = np.vstack([model, extra["WT"]])
    for label, rows in versions.items():
        p = single(rows, pair)
        joint = pg.gap(obs, p)
        min_p = joint.pop("min_p")
        yield dict(
            window=grid.name,
            phase=label,
            left=int(grid.sites[pair[0]]),
            right=int(grid.sites[pair[1]]),
            reads=sum(obs),
            draws=sum(p),
            **{"r" + k: v for k, v in zip(co.COMPLETE + co.PARTIAL, obs, strict=True)},
            **{"p" + k: v for k, v in zip(co.COMPLETE, p[:4], strict=True)},
            **co.payload(obs),
            predicted=co.payload(p)["q"],
            **joint,
            raw=f"{min_p:.10e}",
            family=f"{min(min_p * 14 * 110 * 5, 1.0):.10e}",
        )


def challenge(grid, permutation, chrom):
    obs = grid.original
    p = grid.versions[0]
    i, j = np.triu_indices(len(grid.sites), 1)

    def get(x, y):
        return pg.discrepancy(pg.tables(x, (i, j)), pg.tables(y, (i, j)))

    a, b = np.split(obs[permutation], [len(obs) // 2])
    early, first = get(a, p[:64])
    later, last = get(b, p[64:])
    for radius in (1, 50):
        keep = grid.sites[j] - grid.sites[i] >= radius
        for rule in ("gain", "all", "site"):
            pick = pg.choose(early, keep, rule)
            info = dict(
                window=grid.name,
                chrom=chrom,
                minimum=radius,
                rule=rule,
                pairs=int(keep.sum()),
                pilot=len(a),
                check=len(b),
            )
            row = dict(
                left=None,
                right=None,
                event="",
                training=0.0,
                initial_gain=0.0,
                fixed=0.0,
                margin=0.0,
                score=0.0,
            )
            if pick:
                idx, cut = pick
                target = float(later[cut, idx] / last)
                margin = float(max(0, later[pg.MARGINS, idx].max()) / last)
                row.update(
                    left=int(grid.sites[i[idx]]),
                    right=int(grid.sites[j[idx]]),
                    event=pg.names(cut),
                    training=float(early[cut, idx] / first),
                    initial_gain=float(
                        (early[cut, idx] - max(0, early[pg.MARGINS, idx].max())) / first
                    ),
                    fixed=target,
                    margin=margin,
                    score=target - margin if rule == "gain" else target,
                )
            yield dict(**info, **row)


def summarize(rows):
    for panel in ("W", "R"):
        for radius in (1, 50):
            for test in ("gain", "fixed", "all", "site"):
                key = "gain" if test == "fixed" else test
                cells = [
                    r
                    for r in rows
                    if r["window"][0] == panel
                    and r["minimum"] == radius
                    and r["rule"] == key
                ]
                n = len(cells)
                active = np.array([bool(z["event"]) for z in cells])
                counts = np.array([z["check"] for z in cells])
                gain = test == "gain"
                pilot = np.array(
                    [r["initial_gain" if gain else "training"] for r in cells]
                )
                check_values = np.array(
                    [r["fixed" if test == "fixed" else "score"] for r in cells]
                )
                mean = float(check_values.mean())

                def penalty(depth):
                    # Empty selections have both score and range zero.
                    denom = (1 / counts[active] + 1 / depth).sum() / n**2
                    return (2 if gain else 1) * sqrt(0.5 * log(8 / 0.05) * denom)

                chrom = np.array([z["chrom"] for z in cells])

                def average(name):
                    return (
                        float(check_values[chrom == name].mean())
                        if (chrom == name).any()
                        else None
                    )

                yield dict(
                    panel=panel,
                    minimum=radius,
                    rule=test,
                    n=n,
                    eligible_pairs=sum(z["pairs"] for z in cells),
                    chosen=int(active.sum()),
                    positive=int((check_values > 0).sum()),
                    early=float(pilot.mean()),
                    held=mean,
                    chr8=average("chr8"),
                    chr16=average("chr16"),
                    low_omit=float((check_values.sum() - check_values.max()) / (n - 1)),
                    high_omit=float(
                        (check_values.sum() - check_values.min()) / (n - 1)
                    ),
                    row_limit=mean - penalty(128) if panel == "W" else None,
                    seed_limit=mean - penalty(8) if panel == "W" else None,
                )


def collect():
    rng = np.random.default_rng(827)
    rows = []
    check_rows = []
    more = tails(load())
    meta = {r["window"]: r["region"].split(":")[0] for r in assignments()}
    for w in data.checked(data.files("archive"), "predicted"):
        grid = shapes.prepare(w)
        check(grid.original is not None, "Unsupported original")
        extra = additional(w, grid, more) if grid.name == "R02" else {}
        rows.extend(baseline(grid, extra))
        check_rows.extend(
            challenge(grid, rng.permutation(len(grid.original)), meta[w.name])
        )
    check(len(rows) == 110 and len(check_rows) == 660, "Incomplete tests")
    return dict(
        original=rows, selected=check_rows, discrepancy=list(summarize(check_rows))
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = collect()
    for name, rows in out.items():
        table(name, rows, args.write, OUT)
    for r in out["discrepancy"][:4]:
        print(
            r["panel"],
            r["rule"],
            "pilot",
            f"{r['early']:.1%}",
            "held",
            f"{r['held']:.1%}",
        )


if __name__ == "__main__":
    main()
