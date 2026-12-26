"""Compare the two original mutation intervals on left-out base positions."""

import argparse
from collections import defaultdict
import csv
import hashlib
from statistics import mean

import numpy as np
from activation.tables import table
from footprint_atlas import (
    data,
    directions as d,
    shapes as sh,
    stretch as st,
    reversal as rev,
)
from footprint_atlas.core import check
from hidden.saved import load, tails
from .run import OUT, GUARDS, VIEWS

DESIGN = OUT.parents[1] / "visibility/results/design.csv"
FIELDS = (
    "signal",
    "same",
    "other",
    "pooled",
    "both",
    "correct",
    "early_half",
    "late_half",
    "magnitude",
    "substitution",
)
DEPTH = 320


def intervals():
    raw = DESIGN.read_bytes()
    check(
        hashlib.sha256(raw).hexdigest()
        == "eb31d8bfbcd6ec8ca024025007e484c30178630cc80b25a5039e1d2bd6473f60",
        "Candidate interval table changed",
    )
    edited = defaultdict(set)
    retained = defaultdict(set)
    for r in csv.DictReader(raw.decode("ascii").splitlines()):
        w, t = r["window"], r["version"]
        edited[w].add(int(t[1:-1]))
        if int(r["included"]):
            retained[w].add(t)
    edges = {}
    for w, items in edited.items():
        b = np.array(sorted(items))
        left, right = np.split(b, np.where(np.diff(b) > 1)[0] + 1)
        edges[w] = list(map(int, [left[0], left[-1], right[0], right[-1]]))
    check(
        len(edges) == 10 and sum(map(len, retained.values())) == 439,
        "Unexpected candidate panel",
    )
    return edges, retained


def additional(w, grid, more):
    """Same ordered grid and prefix of the additional WT draws."""
    original = None
    versions = {}
    sites = np.searchsorted(w.positions["WT"], grid.sites)
    for tag in grid.tags[1:]:
        pair = more.get((w.name, tag))
        if pair is None:
            continue
        ref, alt = pair
        if original is not None:
            n = min(len(ref), len(original))
            check(np.array_equal(original[:n], ref[:n]), "Unmatched WT prefix")
        if original is None or len(ref) > len(original):
            original = ref
        versions[tag] = alt[:, sites]
    if original is not None:
        versions["WT"] = original[:, sites]
    return versions


def extra_signs(grid, versions):
    lock = rev.select(grid.versions[:, :64])
    if lock is None:
        return
    claims = list(lock.claims())
    involved = {grid.tags[k] for a, b, j, s in claims for k in (a, b)}
    n = min((len(versions.get(t, [])) for t in involved), default=0)
    if n < 64:
        return
    for a, b, j, sign in claims:
        x, y = grid.tags[a], grid.tags[b]
        z = (versions[y][:n, j].astype(int) - versions[x][:n, j].astype(int)) * sign
        up, down = int((z == 1).sum()), int((z == -1).sum())
        yield dict(
            window=grid.name,
            before=x,
            after=y,
            site=int(grid.sites[j]),
            sign=sign,
            n=n,
            up=up,
            down=down,
            directed=float(z.mean()),
            row_p=f"{rev.tail(up, down):.10e}",
            block_p=f"{rev.block_p(z.reshape(-1, d.BLOCK).mean(1)):.10e}",
        )


def cross_grams(x, y):
    """Cross-kernels for every pilot version and a subset with extra rows."""
    m, n, p = x.shape
    v, s, r = y.shape
    check(p == r and n == d.PILOT and s % d.BLOCK == 0, "Cross-product sizes")
    train = (2 * x.astype(np.float32) - 1).reshape(-1, p)
    check_blocks = (
        (2 * y.astype(np.float32) - 1).reshape(v, -1, d.BLOCK, p).transpose(1, 0, 2, 3)
    )
    base = (p + 1) * np.arange(m * v, dtype=np.int64).reshape(m, 1, v, 1)
    lut = d.kernels(p)
    out = []
    for z in check_blocks:
        h = ((p - train @ z.reshape(-1, p).T) * 0.5).astype(np.int32)
        ix = h.reshape(m, n, v, d.BLOCK) + base
        counts = np.bincount(ix.ravel(), minlength=m * v * (p + 1)).reshape(
            m * v, p + 1
        )
        out.append((counts @ lut).T.reshape(len(VIEWS), m, v) / (n * d.BLOCK))
    return d.responses(np.stack(out, axis=1)).transpose(0, 2, 1, 3)


def extra_data(grid, versions):
    ids = [k for k, t in enumerate(grid.tags[1:]) if len(versions.get(t, [])) >= DEPTH]
    if not ids:
        return None
    y = np.stack(
        [versions[t][:DEPTH] for t in ["WT", *[grid.tags[i + 1] for i in ids]]]
    )
    cross = cross_grams(grid.versions[:, :64], y)
    test = np.stack(
        [np.diag(st.off_diagonal(g)) for g in d.responses(d.raw_products(y))]
    )
    return cross, test, np.array(ids)


def assess(grid, raw, extra, base, side, change):
    for j, (view, mat) in enumerate(zip(VIEWS, raw, strict=True)):
        standard = st.moments(mat)
        sources = {"main": standard}
        if extra is not None:
            cross, test, ids = extra
            sources["extra"] = st.Moments(
                standard.gram, standard.train, cross[j], test[j], ids
            )
        for stage, m in sources.items():
            metrics = st.learn(m, base, side, change)
            weight = st.balance(base[m.indices], side[m.indices])
            for z, k in enumerate(m.indices):
                yield dict(
                    stage=stage,
                    window=grid.name,
                    guard=grid.guard,
                    view=view,
                    version=grid.tags[k + 1],
                    base=int(base[k]),
                    interval="right" if side[k] else "left",
                    weight=float(weight[z]),
                    **{
                        key: float(metrics[key][z])
                        * (1e4 if key in FIELDS[:5] else 1.0)
                        for key in FIELDS
                    },
                )


def group(rows, fields):
    cells = defaultdict(list)
    for r in rows:
        cells[tuple(r[k] for k in fields)].append(r)
    for k, q in sorted(cells.items()):
        yield dict(zip(fields, k, strict=True)), q


def windows(scores):
    for keys, rows in group(scores, ["stage", "window", "guard", "view"]):
        check(abs(sum(r["weight"] for r in rows) - 1) < 1e-9, "Total base weight")
        yield dict(
            **keys,
            intervals=len(set(r["interval"] for r in rows)),
            bases=len(set(r["base"] for r in rows)),
            edits=len(rows),
            **{k: sum(t["weight"] * t[k] for t in rows) for k in FIELDS},
        )


def pooled(rollup):
    for keys, rows in group(rollup, ["stage", "guard", "view"]):
        for label, f in [
            ("all", lambda z: True),
            ("no_R01", lambda z: z["window"] != "R01"),
            ("balanced", lambda z: z["intervals"] == 2),
        ]:
            if label == "balanced" and keys["stage"] == "main":
                continue
            take = [r for r in rows if f(r)]
            check(len(take) > 1, "Too few window scores")
            denom = mean(r["signal"] for r in take)
            aligns = {
                k: sh.signal_fraction(mean(r[k] for r in take), denom)
                for k in FIELDS[1:5]
            }
            gain = [r["same"] - r["other"] for r in take]
            win = [r["same"] - r["pooled"] for r in take]
            leave = [(sum(gain) - v) / (len(gain) - 1) for v in gain]
            yield dict(
                **keys,
                subset=label,
                n=len(take),
                signal=denom,
                **aligns,
                **{k: mean(t[k] for t in take) for k in FIELDS[5:]},
                advantage=mean(gain),
                positive=sum(z > 0 for z in gain),
                vs_pooled=mean(win),
                wins=sum(z > 0 for z in win),
                min_omit=min(leave),
                max_omit=max(leave),
            )


def sparse(rows):
    for keys, subset in group(rows, ["guard", "view", "edits"]):
        for name in ("R", "R_no_R01", "W"):
            which = [
                r
                for r in subset
                if r["window"][0] == name[0]
                and (name != "R_no_R01" or r["window"] != "R01")
            ]
            if not which:
                continue
            yield dict(
                **keys,
                group=name,
                n=len(which),
                triples=sum(r["triples"] for r in which),
                fraction=sh.signal_fraction(
                    mean(r["one"] for r in which), mean(r["signal"] for r in which)
                ),
            )


def collect():
    edges, retained = intervals()
    more = tails(load())
    triples = []
    scores = []
    signs = []
    for w in data.checked(data.files("archive"), "predicted"):
        dense = w.name.startswith("R")
        for guard in GUARDS:
            grid = sh.prepare(w, guard)
            if not dense and len(grid.tags) != 3:
                continue
            base = np.array([w.edits[t][0] for t in grid.tags[1:]])
            change = np.array([t[0] + t[-1] for t in grid.tags[1:]])
            side = np.full(len(base), -1)
            raw = d.raw_products(grid.versions)
            if dense:
                check(
                    set(grid.tags[1:]) == retained[w.name], "Missing candidate changes"
                )
                a, b, c, e = edges[w.name]
                check(
                    (((base >= a) & (base <= b)) | ((base >= c) & (base <= e))).all(),
                    "Invalid edit offsets",
                )
                side = (base >= c).astype(int)
                later = additional(w, grid, more)
                if guard == 5:
                    signs.extend(extra_signs(grid, later))
                scores.extend(
                    assess(grid, raw, extra_data(grid, later), base, side, change)
                )
            for r in st.subsamples(raw, side):
                triples.append(dict(window=w.name, guard=guard, **r))
    rollup = list(windows(scores))
    check(len(scores) == (439 + 100) * 2 * len(VIEWS), "Missing or additional edit")
    return dict(
        thin_windows=triples,
        thin=list(sparse(triples)),
        later_signs=signs,
        **{f"held_{k}": [z for z in scores if z["guard"] == k] for k in GUARDS},
        bases=rollup,
        stretch=list(pooled(rollup)),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    out = p.parse_args()
    results = collect()
    for name, entries in results.items():
        table(name, entries, out.write, OUT)
    for r in results["stretch"]:
        if r["view"] == "whole" and r["subset"] == "all":
            print(
                r["stage"],
                r["guard"],
                "same stretch vs other",
                f"{r['same']:.1%}",
                f"{r['other']:.1%}",
                "balanced accuracy"
                if r["stage"] == "main"
                else "accuracy in available intervals",
                f"{r['correct']:.1%}",
            )


if __name__ == "__main__":
    main()
