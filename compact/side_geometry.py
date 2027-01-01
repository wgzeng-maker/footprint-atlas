"""How much do guard distances and observed coverage change the extra-row check?"""

import argparse
from itertools import combinations
import numpy as np

from footprint_atlas import sides
from triage.direct import agree, extras
from triage.flags import data, emit, unpack, require, coordinates
from .verify_sides import triples
from .study import OUT


def measurements(raw):
    n = int(raw["rows"])
    pos = list(map(int, raw["sites"].split("|")))
    a = np.frombuffer(bytes.fromhex(raw["calls"]), np.uint8).reshape(n, -1)
    masks = [
        int.from_bytes(np.packbits(t > 0, bitorder="little"), "little") for t in a.T
    ]
    return dict(zip(pos, masks, strict=True)), dict(zip(pos, a.T, strict=True))


def constraints(idx, p, masks):
    i, j, k = triples(len(idx))
    coords = np.array(idx)
    yield "default", np.ones(len(i), bool)
    distance = abs(coords - p)
    d = np.minimum(np.minimum(distance[i], distance[j]), distance[k])
    for min_dist in (10, 20, 50):
        yield "guard" + str(min_dist), d > min_dist
    yield "spaced", (coords[j] - coords[i] >= 50) & (coords[k] - coords[j] >= 50)
    counts = [masks[a] for a in idx]
    depth = np.fromiter(
        ((a & b & c).bit_count() for a, b, c in combinations(counts, 3)),
        np.int32,
        count=len(i),
    )
    for min_depth in (20, 50, 100):
        yield "calls" + str(min_depth), depth >= min_depth


def ranking(idx, panels, mode):
    i, j, k = triples(len(idx))
    estimates = []
    for t in (64, 128):
        for matrix, d in zip(panels, (-1, 1), strict=True):
            m = len(idx)
            z = np.zeros((m, m), np.int32)
            if mode == "pairs":
                for a, b in combinations(range(m), 2):
                    z[a, b] = 64 * agree(matrix, idx[a], idx[b], t, 64)
            else:
                y = np.array(
                    [((matrix[a] >> t) & ((1 << 64) - 1)).bit_count() for a in idx],
                    np.int32,
                )
                z = np.outer(y, y) + np.outer(64 - y, 64 - y)
            estimates.append(d * (z[i, j] - z[j, k]))
    x = np.minimum.reduce(estimates)
    y = -np.maximum.reduce(estimates)
    return np.maximum(x, y), np.where(x > y, 1, -1)


def details(obs, pool, w, tag, p, d):
    tables = np.stack([obs[x] for x in p]).astype(np.int32)
    tables = (tables + 2) % 3  # Archive 0 missing, 1 accessible and 2 protected
    hist = np.bincount(np.array([9, 3, 1]) @ tables, minlength=27)
    a = sides.support(hist.tolist())
    h = min(pool[w, t][0] for t in ("WT", tag)) // 2
    x, y, z = p
    tests = []
    for start in (0, h):
        for t, direction in zip(("WT", tag), (-d, d), strict=True):
            q = pool[w, t][1]
            tests.append(
                direction * (agree(q, x, y, start, h) - agree(q, y, z, start, h))
            )
    return dict(
        complete=a["complete"],
        total=a["n"],
        weakest=min(tests),
        h=h,
        repeat=int(10 * min(tests) >= h),
        concordant=int(-d * (a["cells"][1] - a["cells"][2]) > 0),
        forced=int(min(-d * k for k in a["score"]) > 0),
    )


def nominations():
    raw = unpack()
    pool = extras(raw)
    refs = {
        r["window"]: measurements(r)
        for r in data(OUT.parents[1] / "footprint_atlas/mouse.csv.gz")
    }
    compare = {
        (r["edit"], r["method"]): r
        for r in data(OUT / "side_control.csv")
        if r["method"] in ("pairs", "sites")
    }
    for w, t in sorted(pool):
        if t == "WT" or "+" in t:
            continue
        edit = w + "-" + t
        idx = coordinates(raw[w], t)
        trios = triples(len(idx))
        known, obs = refs[w]
        methods = {
            m: ranking(idx, [raw[w]["WT"], raw[w][t]], m) for m in ("pairs", "sites")
        }
        original = {}
        for rule, ok in constraints(idx, int(t[1:-1]), known):
            for method, (strength, sign) in methods.items():
                out = dict(edit=edit, method=method, rule=rule, trios=int(ok.sum()))
                if ok.any():
                    best = int(np.where(ok, strength, -4097).argmax())
                    p = tuple(idx[a[best]] for a in trios)
                    d = int(sign[best])
                    row = dict(
                        **out,
                        left=p[0],
                        middle=p[1],
                        right=p[2],
                        sign=d,
                        margin=int(strength[best]),
                        **details(obs, pool, w, t, p, d),
                    )
                    if rule == "default":
                        original[method] = (best, row["repeat"])
                        prev = compare.pop((edit, method))
                        require(
                            p
                            == tuple(int(prev[c]) for c in ("left", "middle", "right"))
                            and int(prev["weakest"]) == row["margin"]
                            and int(prev["direction"]) == d,
                            "Default mismatch",
                        )
                        require(
                            min(int(prev[c]) for c in ("wt1", "alt1", "wt2", "alt2"))
                            == row["weakest"],
                            "Later counts",
                        )
                    b, repeats = original[method]
                    yield dict(
                        **row, retained=int(ok[b]), survive=int(ok[b] and repeats)
                    )
                else:
                    yield dict(
                        **out,
                        left="",
                        middle="",
                        right="",
                        sign="",
                        margin="",
                        complete="",
                        total="",
                        weakest="",
                        h="",
                        repeat=0,
                        concordant=0,
                        forced=0,
                        retained=0,
                        survive=0,
                    )
    require(not compare, "Unevaluated controls")


def summarize(rows):
    for rule in dict.fromkeys(r["rule"] for r in rows):
        for method in ("pairs", "sites"):
            g = [r for r in rows if r["rule"] == rule and r["method"] == method]
            hits = [r for r in g if r["repeat"]]

            def key(r):
                return r["edit"][:3], r["left"], r["middle"], r["right"]

            yield dict(
                rule=rule,
                method=method,
                edits=len(g),
                any=sum(r["trios"] > 0 for r in g),
                retained=sum(r["retained"] for r in g),
                survive=sum(r["survive"] for r in g),
                repeated=len(hits),
                regions=len({r["edit"][:3] for r in hits}),
                distinct=len({key(r) for r in hits}),
                concordant=sum(r["concordant"] for r in hits),
                forced=sum(r["forced"] for r in hits),
                distinct_forced=len({key(r) for r in hits if r["forced"]}),
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    write = p.parse_args().write
    all_rows = list(nominations())
    emit("side_geometry.csv.gz", all_rows, write, OUT)
    emit("side_distances.csv", summarize(all_rows), write, OUT)
