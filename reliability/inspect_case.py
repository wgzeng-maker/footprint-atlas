"""Rebuild selected examples from the measured rows in the compact archive."""

from __future__ import annotations

import argparse

import numpy as np

from benchmark import cycle, hidden
from gaps import retained
from logic import APART, CATS, TOGETHER, Analysis, Label, bounds
from project import OUT, panel
from records import DATA, read


def window(group, name):
    for w in read(DATA / (group + ".bin.gz")):
        if w.key == name:
            return w
    raise ValueError("Source window unavailable")


def marks(x):
    return " ".join("oP?"[int(a)] for a in x)


def ratio(show, whole):
    return f"{show}/{whole}   ({100 * show / whole:.1f}%)" if whole else "undefined"


def lost_percentage(all_rows=False):
    # Deliberately large failure in the active donor experiment, upstream coordinates.
    w = window("active", "chr12:105086496-105088610")
    i, j = np.searchsorted(w.p, [704, 797])
    ii, jj = np.array([i]), np.array([j])
    ref = Label.prepare(w.x, w.p)
    use = ref.complete(ii, jj)
    y = ref.classes(ii, jj)
    obs = hidden(w, "donor")
    model = Analysis(obs, w.p)
    z, _ = model.evidence(ii, jj)
    f = bounds(z, use)
    rows = np.flatnonzero(use.ravel())
    src = cycle(w)
    count = int(((y > 0) & use).sum())
    joint = int(((y == TOGETHER) & use).sum())
    if (len(rows), count, joint) != (20, 19, 14):
        raise AssertionError("Example changed")
    text = [
        f"{w.key}    704 to 797    Active region",
        "The caller labels both endpoints long on 19 of 20 eligible rows.",
        "On five of those 19, an accessible mark separates the runs.",
        "",
        "Marks in order    " + "  ".join(map(str, w.p[i : j + 1])),
        "P protected    o accessible    ? reading hidden",
        "Other = at least one endpoint lacks a long label.",
        "",
        "Row    Before    After      Recorded   Fill o     Fill P     Donor",
    ]
    for r in rows:
        if not all_rows and y[r, 0] != APART:
            continue
        text.append(
            f"{w.index[r]:3d}    {marks(w.x[r, i : j + 1])}   {marks(obs[r, i : j + 1])}    {CATS[y[r, 0]]:<11}{CATS[z.low[r, 0]]:<11}{CATS[z.high[r, 0]]:<10}{w.index[src[r]]:>4}"
        )
    text.extend(
        [
            "",
            "Share joined among molecules with both endpoints long",
            f"  Before hiding             {ratio(joint, count)}",
            "  Fill all gaps accessible  " + ratio(int(f["same_min"][0]), int(f["parent_min"][0])),
            "  Fill all gaps protected   " + ratio(int(f["same_max"][0]), int(f["parent_max"][0])),
            f"  Allow different fills     {100 * f['lo'][0]:.1f}% to {100 * f['hi'][0]:.1f}%",
            "",
            "This example was chosen for a large discrepancy. All five exceptions",
            "lost both endpoints. Each fill applies across the entire molecule.",
            "Different fills can change which rows enter the percentage.",
            "The 20 rows are a locally complete subset of 143 original reads.",
        ]
    )
    return "\n".join(text)


def hidden_break(group, name):
    cases = panel.read(OUT / (group + "_lost.csv.gz"))
    case = next((r for r in cases if r["region"] == name and r["mode"] == "context"), None)
    if case is None:
        raise ValueError("No saved context example for this region")
    w = window(group, name)
    index = int(np.flatnonzero(w.index == int(case["row"]))[0])
    a = w.x[index : index + 1]
    hold = retained(w, "context")
    end = [int(case["left"]), int(case["right"])]
    i, j = np.searchsorted(w.p, end)
    r, s = np.searchsorted(w.p[hold], end)
    padded = np.where(hold, a, -1)
    rows = [
        ("Full list", a, w.p, i, j),
        ("Remove sites", a[:, hold], w.p[hold], r, s),
        ("Restore as ?", padded, w.p, i, j),
    ]
    text = [
        f"{name}    Read {case['row']}    {group.capitalize()} region",
        "P protected    o accessible    - deleted column    ? missing mark",
        "",
    ]
    texts = []
    tests = []
    for key, x, p, u, v in rows:
        obj = Analysis(x, p)
        z, q = obj.evidence(np.array([u]), np.array([v]))
        options = [
            tag
            for tag, ok in zip(CATS, (z.low[0, 0] == 0, z.split_real[0, 0], z.high[0, 0] == 2))
            if ok
        ]
        part = case["sparse"] if key == "Remove sites" else marks(x[0, u : v + 1]).replace(" ", "")
        texts.append(
            f"{key:<15}" + "".join(f"{value:>6}" for value in part) + "    " + " or ".join(options)
        )
        tests.append(options)
    if tests[0] != ["separate"] or tests[1] != ["joined"] or "separate" not in tests[2]:
        raise AssertionError("Lost break changed")
    text.extend(
        [
            "Position       " + "".join(f"{p:>6}" for p in w.p[i : j + 1]),
            *texts,
            "",
            "We hid a class of previously measured positions on the same DNA.",
            "The omitted accessible mark breaks the run. With the smaller list,",
            "the remaining labels can look decisive. Adding back the positions",
            "as unknown restores the possibility of a break.",
            "",
            "Only the endpoints and interior are drawn. The caller also uses",
            "surrounding sites. The displayed spacing is schematic.",
        ]
    )
    return "\n".join(text)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--all", action="store_true", help="Show all 20 reference rows for the population example"
    )
    cli.add_argument(
        "--lost", metavar="REGION", help="A region in results/*_lost.csv.gz, using the context test"
    )
    cli.add_argument("--group", choices=("active", "background"), default="active")
    args = cli.parse_args()
    print(hidden_break(args.group, args.lost) if args.lost else lost_percentage(args.all))
