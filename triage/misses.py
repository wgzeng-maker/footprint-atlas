"""Which missed flags survived at the fixed pair in additional stored draws?"""

import argparse
from collections import Counter, defaultdict

from .flags import OUT, ROOT, require, data, emit
from .frontier import GLOBAL, order


def misses():
    groups = defaultdict(list)
    pilots = data(OUT / "pilots.csv")
    for r in pilots:
        if r["window"].startswith("R"):
            groups[r["window"], int(r["offset"])].append(r)
    first = {r["edit"]: int(r["loss_regions"]) for r in data(OUT / "decisions.csv")}
    n = {
        r["method"]: int(r["prefix"])
        for r in data(OUT / "frontier.csv")
        if r["group"] == "R" and not r["omitted"]
    }
    keep = {
        m: {r["edit"] for _, g in order(groups, m)[: n[m]] for r in g} for m in GLOBAL
    }
    flags = {r["edit"]: int(r["pair10"]) for r in data(OUT / "flags.csv.gz")}
    for r in data(ROOT.parent / "hidden/results/gates.csv"):
        e = r["edit"]
        if e not in first:
            continue
        require(flags[e] == int(r["pairs_10"]), "Wrong number of flagged pairs")
        if not flags[e]:
            continue
        yield dict(
            edit=e,
            primary=first[e],
            **{m: int(e in keep[m]) for m in GLOBAL},
            left=r["at"],
            right=r["other"],
            extra=r["extra_n"],
            change=r["extra_agreement"],
            again=r["best_extra_10"],
        )


def run(write=False):
    rows = list(misses())
    require(len(rows) == 56, "R primary labels")
    emit("followup.csv", rows, write, OUT)
    for m in ("primary", *GLOBAL):
        print(
            m,
            "missed flags by extra result",
            Counter(r["again"] or "missing" for r in rows if not r[m]),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
