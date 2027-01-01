"""Enumerate subsets directly from the public prediction matrices to check the graph calculation."""

from functools import lru_cache
from itertools import combinations
from math import comb
import numpy as np

from footprint_atlas import data
from .flags import OUT, data as read, require


@lru_cache(maxsize=5)
def indices(n):
    return np.array(list(combinations(range(n), 3)), dtype=np.int32).T


def agreement(a):
    # Count matching calls by a dot product of the +/-1 signs.
    signed = a.astype(np.int32) * 2 - 1
    return (len(a) + signed.T @ signed) // 2


def check():
    saved = {
        (r["edit"], r["trial"], int(r["cutoff"])): r
        for r in read(OUT / "anchor_edits.csv.gz")
    }
    raw = {(r["edit"], int(r["cutoff"])): r for r in read(OUT / "three_sites.csv.gz")}
    cases = count = 0
    for w in data.checked(data.files("archive"), "predicted"):
        for t, p in w.edits.items():
            if len(p) != 1:
                continue
            edit = w.key(t)
            valid = np.abs(w.positions[t] - p[0]) > 5
            sites = w.positions[t][valid]
            x, y = [w.predictions[tag][:, valid] for tag in ("WT", t)]
            require(min(x.min(), y.min()) >= 0, "Missing calls")
            n = len(sites)
            db, dc = (
                agreement(y[k : k + 64]) - agreement(x[k : k + 64]) for k in (64, 128)
            )
            for q in (10, 15, 20):
                a = raw.pop((edit, q))
                both = (db * dc > 0) & (100 * np.minimum(abs(db), abs(dc)) >= 64 * q)
                require(int(a["pairs"]) == both.sum() // 2, "Wrong edge count")
                if not both.any():
                    require(
                        all(int(a[k]) == 0 for k in ("first16", "last16", "triples")),
                        "Unexpected hits",
                    )
                    continue
                i, j, k = indices(n)
                count += comb(n, 3)
                contained = both[i, j] | both[i, k] | both[j, k]
                linked = both.any(axis=0)
                touch = linked[i] | linked[j] | linked[k]
                require(int(a["triples"]) == contained.sum(), "Triple mismatch")
                for name, start in (("first16", 0), ("last16", 48)):
                    sl = slice(start, start + 16)
                    z = saved.pop((edit, name, q))
                    cases += 1
                    # Archive calls are uint8, so subtract on a signed scale.
                    score = np.abs(
                        y[sl].sum(0, dtype=np.int64) - x[sl].sum(0, dtype=np.int64)
                    )
                    total = score[i] + score[j] + score[k]
                    tied = total == total.max()
                    chosen = np.flatnonzero(tied)[0]
                    triple = tuple(int(u[chosen]) for u in [i, j, k])
                    require(
                        tuple(sites[list(triple)])
                        == tuple(map(int, z["shortlist"].split("|"))),
                        "Selected sites",
                    )
                    require(int(z["options"]) == tied.sum(), "Ties")
                    for values, metric in [(touch, "anchor"), (contained, "inside")]:
                        require(
                            int(z["tie_" + metric]) == values[tied].sum(), "Tie range"
                        )
                        require(bool(int(z[metric])) == values[chosen], "Choice")
                    require(int(z["touched"]) == touch.sum(), "Opportunities")
                    delta = agreement(y[sl]) - agreement(x[sl])
                    b = np.unravel_index(np.argmax(np.triu(abs(delta), 1)), delta.shape)
                    if b == (0, 0):
                        b = (0, 1)
                    require(
                        tuple(sites[list(b)]) == (int(z["left"]), int(z["right"]))
                        and delta[b] == int(z["trial_change"]),
                        "Pilot pair",
                    )
                    require(both[b] == int(z["best_pair"]), "Pilot follow-up")
    require(not raw and not saved, "Missing comparisons")
    print(
        f"All {cases} flagged trial choices checked directly. Enumerated {count:,} triples across retained edit and cutoff combinations."
    )


if __name__ == "__main__":
    check()
