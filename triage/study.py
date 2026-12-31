"""Compute and verify the position budgets and the association between alternatives."""

import argparse
from . import budget, design, siblings, risk
from .flags import OUT, data, emit, require


def run(write=False):
    rows, bases = design.pilots()
    emit("pilots.csv", rows, write, OUT)
    emit("positions.csv", bases, write, OUT)
    # Only after the rankings are fixed do we read held labels.
    flags = {r["edit"]: r for r in data(OUT / "flags.csv.gz")}
    links = siblings.network(data(OUT / "pairs.csv.gz"))
    require(
        set(flags) == {r["edit"] for r in rows}
        and all(len(links[k]) == int(v["pair10"]) for k, v in flags.items()),
        "Inconsistent edit inventory",
    )
    groups = budget.position_data(rows, bases, flags)
    summary = list(budget.summary(groups))
    emit("budget.csv", summary, write, OUT)
    comparisons = list(siblings.ordered(rows, links, bases))
    emit("substitutions.csv.gz", comparisons, write, OUT)
    emit("transfer.csv", siblings.stats(comparisons), write, OUT)
    emit("context.csv", siblings.context(rows, flags), write, OUT)
    emit("audit.csv", risk.report(summary), write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
