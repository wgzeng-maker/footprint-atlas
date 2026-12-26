"""Find what the edited joint table contributes beyond the margins."""

import argparse
from collections import Counter
import numpy as np

from activation.tables import table
from footprint_atlas import data, group_change as gc, shapes, within as fit
from footprint_atlas.core import check
from hidden.association import common_odds_test
from hidden.saved import load, tails
from .run import OUT
from .location import additional
from .within import EDITS, LOOKS, weight

FAMILY = 2 * EDITS * LOOKS
FOCUS = "R02-G1404T"


def case(grid, extra):
    for k, tag in enumerate(grid.tags[1:], 1):
        pick = fit.select(grid.versions[0, :64], grid.versions[k, :64])
        if pick is None:
            continue
        key = grid.name + "-" + tag
        x, y = [fit.encode(grid.versions[j], pick) for j in (0, k)]
        a, b = x[64:], y[64:]
        pilot = (x[:64], y[:64])
        yield key, "original", pilot, a, b, pick
        if tag in extra:
            a = np.vstack([a, fit.encode(extra["WT"][: len(extra[tag])], pick)])
            b = np.vstack([b, fit.encode(extra[tag], pick)])
            yield key, "extended", pilot, a, b, pick


def analyze(key, stage, pilot, x, y, pick):
    counts = fit.counts(x)
    m = y[:, 0].mean()
    n = y[:, 1].mean()
    limits = gc.intervals(m, n) if 0 < m < 1 else None
    match = (
        gc.fixed_odds(counts, m, n)
        if min(counts) > 0 and 0 < m < 1 and 0 < n < 1
        else None
    )
    for group in (0, 1):
        a = x[x[:, 0] == group, 1]
        b = y[y[:, 0] == group, 1]
        enough = len(a) > 0 and len(b) > 0
        w = gc.weights(*pilot, group)
        raw = {}
        for label, step in [("row", 1), ("block", 16)]:
            result = gc.evidence(x, y, group, w, step).test(FAMILY)
            for metric, v in result.items():
                raw[label + "_" + metric] = v if metric == "bound" else f"{v:.10e}"
        yield dict(
            edit=key,
            stage=stage,
            n=len(x),
            group=group,
            orig_n=len(a),
            orig_pos=int(a.sum()),
            edit_n=len(b),
            edit_pos=int(b.sum()),
            orig=float(a.mean()) if len(a) else None,
            changed=float(b.mean()) if len(b) else None,
            drop=float(a.mean() - b.mean()) if enough else None,
            low=float(limits[group][0]) if limits else None,
            high=float(limits[group][1]) if limits else None,
            odds=float(match[group]) if match else None,
            u=w[0],
            v=w[1],
            **raw,
        )


def focus(x, y, pick, rank):
    n = len(x)
    check(n == 3520 and pick.x == pick.y == 1, "Selected R02 example changed")
    # Here X and Y are both the protection event after encoding.
    lock = fit.Lock(0, 1, 1, 1, pick.pilot_p, pick.choices)
    w = fit.counts(x)
    t = fit.counts(y)
    x1, y1 = t[2] + t[3], t[1] + t[3]
    scenarios = []
    for label, z in (
        ("fewest_11", max(0, x1 + y1 - n)),
        ("observed", t[3]),
        ("most_11", min(x1, y1)),
    ):
        c = (n - x1 - y1 + z, y1 - z, x1 - z, z)
        scenarios.append(
            dict(
                example=label,
                n=n,
                **dict(zip(["n00", "n01", "n10", "n11"], c, strict=True)),
                **fit.terms(w, c),
            )
        )
    cut = n // 2
    p1 = common_odds_test(fit.counts(x[:cut]), fit.counts(y[cut:]))
    p2 = common_odds_test(fit.counts(x[cut:]), fit.counts(y[:cut]))
    stat = fit.evaluate(x, y, lock)
    mu = -stat["dy"]
    depth = []
    for size in [128, 320, 512, 960]:
        trials = [
            fit.evaluate(x[k : k + size], y[k : k + size], lock)
            for k in range(0, n - size + 1, size)
        ]
        depth.append(
            dict(
                n=size,
                batches=len(trials),
                unused=n % size,
                signs=sum(t["signs"] for t in trials),
                feasible=sum(t["signs"] * t["feasible"] for t in trials),
                direct=sum(t["row_p"] * EDITS * LOOKS <= 0.05 for t in trials),
                weighted=sum(t["row_p"] * LOOKS <= 0.05 * weight(rank) for t in trials),
            )
        )
    power = min(1.0, 0.05 / (EDITS * LOOKS) * (1 + mu) ** (n // 16))
    checks = [
        dict(
            n=n,
            change=stat["dy"],
            composition=stat["composition"],
            within=stat["within"],
            fixed0=stat["fixed0"],
            fixed1=stat["fixed1"],
            odds0=w[0] * w[3] / (w[1] * w[2]),
            odds1=t[0] * t[3] / (t[1] * t[2]),
            odds_a=p1,
            odds_b=p2,
            odds_test=max(p1, p2),
            block_power=power,
        )
    ]
    return dict(completions=scenarios, depth=depth, example=checks)


def collect():
    more = tails(load())
    cases = []
    out = {}
    checks = []
    ranked = []
    chosen = None
    for window in data.checked(data.files("archive"), "predicted"):
        grid = shapes.prepare(window)
        for key, stage, pilot, x, y, pick in case(grid, additional(window, grid, more)):
            cases.extend(analyze(key, stage, pilot, x, y, pick))
            if stage == "original":
                ranked.append((pick.pilot_p, key))
            if key == FOCUS:
                if stage == "extended":
                    chosen = x, y, pick
                    for n in (448, 960, 1472, 3520):
                        checks.extend(analyze(key, "prefix", pilot, x[:n], y[:n], pick))
                    checks.extend(analyze(key, "suffix", pilot, x[960:], y[960:], pick))
    check(chosen is not None, "Missing focused comparison")
    rank = [k for _, k in sorted(ranked)].index(FOCUS) + 1
    out.update(focus(*chosen, rank))
    # Truncated and suffix checks only show stability. No extra formal looks.
    for row in checks:
        if row["n"] != 3520:
            for k in list(row):
                if k.startswith(("row_", "block_")):
                    row[k] = None
    totals = Counter((t["stage"], t["edit"][0]) for t in cases)
    summary = []
    for (stage, panel), n in sorted(totals.items()):
        group = [z for z in cases if z["stage"] == stage and z["edit"][0] == panel]
        summary.append(
            dict(
                stage=stage,
                panel=panel,
                groups=n,
                decreases=sum(z["drop"] is not None and z["drop"] > 0 for z in group),
                row=sum(z["row_bound"] is not None for z in group),
                block=sum(z["block_bound"] is not None for z in group),
            )
        )
    check(
        len(cases) == 2 * (719 + 101) and len(out) == 3, "Changed nomination inventory"
    )
    out.update(group_panel=summary, groups=cases, depth_groups=checks)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = collect()
    for k, rows in out.items():
        table(k, rows, args.write, OUT)
    for t in out["group_panel"]:
        print(
            t["stage"],
            t["panel"],
            "tested",
            t["groups"],
            "row and block limits above zero",
            t["row"],
            t["block"],
        )


if __name__ == "__main__":
    main()
