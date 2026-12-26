"""Apply the declared comparisons to the losses on equally weighted constructs."""

from collections import defaultdict
from itertools import product
from math import sqrt
from pathlib import Path
from statistics import fmean
import argparse

from patches.tables import data, emit, require

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
COUNTS = (5, 6, 7, 8)
COMPARISONS = {"early": ("independent", "common"), "change": ("early", "peer")}


def fmt(num):
    return f"{num:.7f}"


def collect(rows, labels, background, position):
    index = defaultdict(dict)
    for row in rows:
        d = index[tuple(row[name] for name in labels)]
        k = (int(row[background]), int(row[position]), row["model"])
        require(k not in d, "Repeated score")
        d[k] = row
    return index


def scores(index, labels, positions):
    """The pooled mean weights designs equally, regardless of depth or link count."""
    for key, rows in index.items():
        tags = dict(zip(labels, key, strict=True))
        for name in sorted({k[-1] for k in rows}):
            for b in (0, 1, 2):
                # zero here denotes the equal average, never a third DNA background.
                zs = [
                    rows[q, j, name]
                    for q, j in product((b,) if b else (1, 2), positions)
                ]
                n = len(zs)
                values = dict(
                    designs=n,
                    rmse=fmt(sqrt(fmean(float(z["mse"]) for z in zs))),
                    mae=fmt(fmean(float(z["mae"]) for z in zs)),
                )
                if "within" in zs[0]:
                    values["within_rmse"] = fmt(
                        sqrt(fmean(float(z["within"]) for z in zs))
                    )
                if "observed" in zs[0]:
                    values["actual"] = fmt(
                        100 * fmean(float(z["observed"]) for z in zs)
                    )
                    values["prediction"] = fmt(
                        100 * fmean(float(z["predicted"]) for z in zs)
                    )
                yield dict(**tags, background=b or "both", model=name, **values)


def evaluate(index, labels, positions, comparisons):
    """A strict improvement over each comparator in every required comparison."""
    for key, rows in index.items():
        tags = dict(zip(labels, key, strict=True))
        for name, benchmarks in comparisons.items():
            for base in benchmarks:
                deltas = {
                    (q, j): float(rows[q, j, base]["mse"])
                    - float(rows[q, j, name]["mse"])
                    for q, j in product((1, 2), positions)
                }
                avg = fmean(deltas.values())
                omissions = {
                    p: fmean(z for (_, j), z in deltas.items() if j != p)
                    for p in positions
                }
                worst = min(omissions, key=omissions.get)
                diff = omissions[worst]
                yield dict(
                    **tags,
                    model=name,
                    baseline=base,
                    gain=fmt(avg),
                    worst_omitted=worst,
                    worst_gain=fmt(diff),
                    clear=avg > 1e-8 and diff > 1e-8,
                )


def combined(tests, by):
    grouped = defaultdict(list)
    for r in tests:
        key = tuple(r[k] for k in (*by, "model"))
        grouped[key].append(r)
    for key, rows in grouped.items():
        for m in {r["baseline"] for r in rows}:
            z = [r for r in rows if r["baseline"] == m]
            require(
                len(z) == len({(r["series"], r["rep"], r["view"]) for r in z}) == 8,
                "Missing comparison",
            )
        primary = [r for r in rows if r["view"] == "gapped"]
        wins = sum(
            all(
                float(u["gain"]) > 1e-8
                for u in primary
                if (u["series"], u["rep"]) == (s, r)
            )
            for s, r in product(("main", "control"), ("1", "2"))
        )
        yield dict(
            zip((*by, "model"), key, strict=True),
            primary_wins=wins,
            total=4,
            smallest_gain=min(float(r["gain"]) for r in rows),
            smallest_leave_one_gain=min(float(r["worst_gain"]) for r in rows),
            passed=all(r["clear"] for r in rows),
        )


def inputs():
    for s in ("main", "control"):
        for suffix, mode in (("", "full"), ("-scaled", "scaled")):
            for r in data(OUT / (s + suffix + ".csv.gz")):
                if r["target"] in ("1", "2") and r.get("source", "other") == "other":
                    yield dict(r, view=r["method"], mode=mode)


LABELS = ("series", "early", "late", "rep", "view", "kind", "mode")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    write = p.parse_args().write
    index = collect(inputs(), LABELS, "target", "sites")
    estimates = list(scores(index, LABELS, COUNTS))
    primary = [
        r
        for r in estimates
        if r["view"] == "gapped" and r["early"] == "120" and r["background"] == "both"
    ]
    tests = list(
        evaluate(
            {k: v for k, v in index.items() if k[1] == "120"},
            LABELS,
            COUNTS,
            COMPARISONS,
        )
    )
    emit("scores.csv.gz", estimates, write, OUT)
    emit("primary.csv", primary, write, OUT)
    emit("omit.csv", tests, write, OUT)
    emit("decision.csv", combined(tests, ("kind", "mode")), write, OUT)


if __name__ == "__main__":
    main()
