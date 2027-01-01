"""Compare fixed and shared odds for a reversal at one nominated trio per edit."""

import argparse
import numpy as np

from footprint_atlas import data, sides
from hidden.association import tables, odds_agreement, METHODS
from triage.flags import require, emit, data as records
from .study import OUT
from .terminal import read
from .verify_sides import triples


def nominate(seq, positions):
    m = len(positions)
    x, y = np.triu_indices(m, 1)
    grid = triples(m)
    # Avoid a separate rounding step on each probability. Calculate all
    # advantages first, then compare in millionths of a unit of probability.
    left, middle, right = grid
    scores = {k: [] for k in METHODS}
    for start in (64, 128):
        wt, edited = [tables(z[start : start + 64], (x, y)) for z in seq]
        original = (wt[:, 0] + wt[:, 3] + 1) / 66
        pred = odds_agreement(wt, edited)

        def values(rate):
            a = np.zeros((m, m))
            a[x, y] = rate
            return np.rint((a[left, middle] - a[middle, right]) * 1_000_000).astype(
                np.int32
            )

        before = -values(original)
        for k, v in pred.items():
            scores[k].extend([before, values(v)])
    for k, q in scores.items():
        a = np.minimum.reduce(q)
        b = -np.maximum.reduce(q)
        best = np.maximum(a, b)
        z = best.argmax()
        yield (
            k,
            tuple(positions[g[z]] for g in grid),
            1 if a[z] > b[z] else -1,
            int(best[z]),
        )


def run(doc, write=False):
    eligible = {
        r["edit"]: r
        for r in records(OUT / "side_control.csv")
        if r["method"] == "pairs"
    }
    selected = []
    windows = {w["name"]: w for w in doc["windows"]}
    for block in data.files("archive"):
        w = windows[block.name]
        for r in w["edits"]:
            if r["edit"] not in eligible:
                continue
            obs = eligible.pop(r["edit"])
            coords = r["sites"]
            ix = np.searchsorted(w["sites"], coords)
            seq = [block.predictions[t][:, ix] for t in ("WT", r["version"])]
            for k, p, d, v in nominate(seq, coords):
                if k == "direct":
                    require(
                        p == tuple(int(obs[q]) for q in ("left", "middle", "right"))
                        and d == int(obs["direction"]),
                        "Smoothed ranking changed",
                    )
                est = sides.estimates(w, r, p)

                def margins(g):
                    return -d * g[0]["score"], d * g[1]["score"]

                selected.append(
                    dict(
                        edit=r["edit"],
                        method=k,
                        left=p[0],
                        middle=p[1],
                        right=p[2],
                        direction=d,
                        weakest=v,
                        n=est["Pooled"][0]["n"],
                        **dict(
                            zip(
                                ("wt1", "alt1", "wt2", "alt2"),
                                (*margins(est["Half 1"]), *margins(est["Half 2"])),
                                strict=True,
                            )
                        ),
                    )
                )
    require(not eligible and len(selected) == 404, "Unmatched selections")
    emit("side_odds.csv", selected, write, OUT)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(read(), p.parse_args().write)
