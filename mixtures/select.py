"""Select a reporter and three samples on the first replicate. No held scores."""

import argparse
import csv
from functools import lru_cache
import gzip
from pathlib import Path
import numpy as np

from activation.extract import require, SCHEDULE
from activation.tables import table
from exposure import controls, spike_source
from expression import source
from . import geometry

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
BASE = ("sites", "counts", "joint")
VIEWS = {"sort": BASE + ("three", "eight"), "time": BASE}
SORTS = tuple(f"{d}-{label}" for d in source.DOSES for label in ("OFF", "ON"))
TIMES = tuple(map(str, SCHEDULE))
COLUMNS = {"sort": SORTS, "time": TIMES}
FILE = ROOT / "scores.csv.gz"


def timecourse(rep):
    series = {}
    with (ROOT.parent / "activation" / "panel.csv").open(
        encoding="ascii", newline=""
    ) as f:
        for r in csv.DictReader(f):
            if (
                r["series"] != "main"
                or int(r["rep"]) != rep
                or int(r["sites"]) not in controls.HIGH
            ):
                continue
            key = int(r["background"]), int(r["sites"])
            vec = np.array(r["patterns"].split("|"), np.int64)
            require(
                len(vec) == 1 << key[1]
                and vec.min() >= 0
                and vec.sum() == int(r["molecules"]),
                "Time course histogram",
            )
            branch = series.setdefault(key, {})
            require(r["minute"] not in branch, "Repeated time")
            branch[r["minute"]] = vec
    require(
        len(series) == 12 and all(set(x) == set(TIMES) for x in series.values()),
        "Time series",
    )
    return {
        f"b{g}_{n}sites": np.array([series[g, n][t] for t in TIMES])
        for g, n in sorted(series)
    }


def matrix(rows):
    m = np.zeros((8, 1 << 14), np.int64)
    for r in rows:
        j = SORTS.index(r["dose"] + "-" + r["sort"])
        c, n = controls.decode(r)
        require(not m[j].any(), "Repeated sample")
        m[j, c] = n
    require(np.all(m.sum(1) > 0), "Incomplete sorted samples")
    return m


def sorted_hist(rep, mode, assay):
    return matrix(
        [
            r
            for r in spike_source.stored()
            if int(r["rep"]) == rep and r["mode"] == mode and r["assay"] == assay
        ]
    )


@lru_cache(maxsize=5)
def bits(n):
    return ((np.arange(1 << n)[:, None] >> np.arange(n - 1, -1, -1)) & 1).astype(float)


@lru_cache(maxsize=1)
def three():
    z = bits(14)
    return np.column_stack(
        [z[:, :7].sum(1) >= 4, z[:, 7:10].sum(1) >= 2, z[:, 10:].sum(1) >= 2]
    ).astype(float)


def layout(n, view):
    z = bits(n)
    if view == "joint":
        return None, False
    if view == "sites":
        return z, True
    if view == "counts":
        return z.sum(axis=1).astype(int), False
    require(n == 14 and view in ("three", "eight"), "Unknown view")
    if view == "three":
        return three(), True
    return (three() @ np.array([4, 2, 1])).astype(int), False


def view_of(h, view):
    n = h.shape[1].bit_length() - 1
    require(1 << n == h.shape[1], "Need all binary patterns")
    z, linear = layout(n, view)
    if z is None:
        return geometry.probabilities(h), False
    if linear:
        return geometry.probabilities(h) @ z, True
    return geometry.probabilities([np.bincount(z, weights=v) for v in h]), False


def to_scores(w, n, view):
    z, linear = layout(n, view)
    if z is None:
        return w
    if not linear:
        return w[:, z]
    # A negative coefficient is a positive weight on the complemented call.
    return w @ z.T - np.minimum(w, 0).sum(axis=1, keepdims=True)


def choose(series, view):
    winner = None
    for design, h in series.items():
        z, linear = view_of(h, view)
        key, v, w = geometry.search(z, linear)
        if winner is None or v.min() > winner[2].min() + geometry.EPS:
            scores = to_scores(w, h.shape[1].bit_length() - 1, view).clip(0, 1)
            test = geometry.probabilities(h[list(key)]) @ scores.T
            require(
                np.allclose(
                    geometry.margins(test).reshape(3, 2).min(axis=1),
                    v,
                    rtol=0,
                    atol=1e-9,
                ),
                "Chosen scores",
            )
            winner = design, key, v, scores
    return winner


def select(rep):
    choices, weights = [], []
    series = {
        "time": timecourse(rep),
        "sort": {"reporter": sorted_hist(rep, "dedup", "reporter")},
    }
    for study, views in VIEWS.items():
        for view in views:
            name, key, v, f = choose(series[study], view)
            task = dict(study=study, train=rep, view=view, design=name)
            x, y, z = (COLUMNS[study][i] for i in key)
            choices.append(
                dict(
                    **task,
                    a=x,
                    b=y,
                    c=z,
                    gap_a=float(v[0]),
                    gap_b=float(v[1]),
                    gap_c=float(v[2]),
                    minimum=float(v.min()),
                )
            )
            for j, vec in enumerate(f):
                weights.append(
                    dict(
                        **task,
                        middle=j,
                        score="|".join(format(float(t), ".12g") for t in vec),
                    )
                )
    return choices, weights


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    selected, weights = select(1)
    table("selected", selected, args.write, directory=RESULTS)
    raw = source.content(weights)
    if args.write:
        FILE.write_bytes(gzip.compress(raw, mtime=0))
    require(gzip.decompress(FILE.read_bytes()) == raw, "Saved scores differ")
    for x in selected:
        print(
            x["study"],
            x["view"],
            x["design"],
            x["a"],
            x["b"],
            x["c"],
            f"{x['minimum']:.2%}",
        )


if __name__ == "__main__":
    main()
