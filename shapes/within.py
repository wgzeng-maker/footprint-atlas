"""Which selected changes in group frequencies would predict the wrong sign?"""

import argparse
from collections import Counter, defaultdict
import numpy as np

from activation.tables import table
from footprint_atlas import data, shapes, within as fit
from footprint_atlas.core import check
from hidden.limits import lower, upper
from hidden.saved import load, tails
from .location import additional
from .run import OUT

EDITS = 742
LOOKS = 5


def stable(t, alpha):
    """Sufficient condition for compatible population margins, under iid row pairs.

    Bound x0,y0 in both directions, the increase x1-x0 from below and
    the decrease y0-y1 from above. Separate cells within the latter two
    differences cost two tails each. Only report for oriented transfers.
    """
    n = t["n"]
    low = lambda k: lower(n, k, alpha / 8)  # noqa: E731
    high = lambda k: upper(n, k, alpha / 8)  # noqa: E731
    x, y = t["w10"] + t["w11"], t["w01"] + t["w11"]
    dx = low(t["x_up"]) - high(t["x_down"])
    drop = high(t["y_down"]) - low(t["y_up"])
    # The sign checks must separately establish that Y went down.
    return int(
        dx > 0
        and drop >= 0
        and (1 - high(y)) * dx >= high(x) * drop
        and low(y) * dx >= (1 - low(x)) * drop
    )


def weight(rank):
    check(1 <= rank <= EDITS, "Invalid pilot rank")
    return 0.5 * (1 / EDITS + 1 / (rank * (rank + 1)))


def evaluate(w, grid, tag, k, pick, extra):
    orig = grid.versions[0, 64:]
    alt = grid.versions[k, 64:]
    q = fit.measured(grid.original, pick)
    key = dict(
        window=w.name,
        edit=tag,
        x=int(grid.sites[pick.group]),
        y=int(grid.sites[pick.target]),
        x_event=pick.x,
        y_event=pick.y,
    )
    for stage in ("original", "combined"):
        if stage == "combined" and tag in extra:
            n = len(extra[tag])
            check(n in (64, 320, 832, 3392), "Unplanned extension")
            orig = np.vstack([orig, extra["WT"][:n]])
            alt = np.vstack([alt, extra[tag]])
        z = fit.evaluate(orig, alt, pick)
        yield dict(**key, stage=stage, **z, **q)


def study():
    data_extra = tails(load())
    choices = []
    rows = []
    for w in data.checked(data.files("archive"), "predicted"):
        grid = shapes.prepare(w)
        extra = additional(w, grid, data_extra)
        for k, tag in enumerate(grid.tags[1:], 1):
            a = grid.versions[0, :64]
            b = grid.versions[k, :64]
            pick = fit.select(a, b)
            coords = dict(
                x=None, y=None, x_event=None, y_event=None, qualified=0, pilot=None
            )
            if pick:
                coords.update(
                    x=int(grid.sites[pick.group]),
                    y=int(grid.sites[pick.target]),
                    x_event=pick.x,
                    y_event=pick.y,
                    qualified=pick.choices,
                    pilot=pick.pilot_p,
                )
                rows.extend(evaluate(w, grid, tag, k, pick, extra))
            size = len(grid.sites)
            choices.append(
                dict(window=w.name, edit=tag, ordered=size * (size - 1), **coords)
            )
    check(len(choices) == EDITS, "Single edit inventory")
    choices.sort(
        key=lambda v: (
            v["pilot"] if v["pilot"] is not None else 2.0,
            v["window"],
            v["edit"],
        )
    )
    ranking = {}
    for i, q in enumerate(choices, 1):
        if q["qualified"]:
            ranking[q["window"], q["edit"]] = i
            q["pilot"] = f"{q['pilot']:.10e}"
            q["rank"] = i
        else:
            q["rank"] = None
    look = defaultdict(list)
    for r in rows:
        k = ranking[r["window"], r["edit"]]
        r["rank"] = k
        r["weight"] = weight(k)
        r["adjusted"] = min(1.0, LOOKS * r["row_p"] / weight(k))
        r["uniform"] = min(1.0, LOOKS * r["row_p"] * EDITS)
        r["block_adjusted"] = min(1.0, LOOKS * r["block_p"] / weight(k))
        r["stable"] = int(r["signs"] and stable(r, 0.05 * weight(k) / LOOKS))
        r["candidate"] = int(r["adjusted"] <= 0.05 and r["feasible"])
        look[r["stage"], r["window"][0]].append(r)
    rows.sort(key=lambda r: (r["rank"], r["stage"]))
    summary = []
    panels = Counter(r["window"][0] for r in choices)
    for stage, panel in sorted(look):
        group = look[stage, panel]
        summary.append(
            dict(
                stage=stage,
                panel=panel,
                edits=panels[panel],
                chosen=len(group),
                extended=sum(r["n"] > 128 for r in group),
                all_signs=sum(r["signs"] for r in group),
                feasible_signs=sum(r["signs"] * r["feasible"] for r in group),
                passing=sum(r["adjusted"] <= 0.05 for r in group),
                block=sum(r["block_adjusted"] <= 0.05 for r in group),
                uniform=sum(r["uniform"] <= 0.05 for r in group),
                stable=sum(r["candidate"] * r["stable"] for r in group),
                candidates=sum(r["candidate"] for r in group),
                original_positive=sum(
                    r["candidate"] and r["low"] is not None and r["low"] > 0.5
                    for r in group
                ),
            )
        )
    for r in rows:
        for key in (
            "p_x",
            "p_y",
            "p_with",
            "row_p",
            "block_p",
            "adjusted",
            "uniform",
            "block_adjusted",
        ):
            r[key] = f"{r[key]:.10e}"
    return dict(nominated=choices, within=rows, within_panel=summary)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = study()
    for name, rows in out.items():
        table(name, rows, args.write, OUT)
    for r in out["within_panel"]:
        print(
            r["stage"],
            r["panel"],
            r["chosen"],
            "selected locations,",
            r["candidates"],
            "passing with empirical compatibility",
        )


if __name__ == "__main__":
    main()
