"""Independently verify design sizes, overlapping examples and repeated simulator calls."""

from collections import defaultdict
from functools import lru_cache
import math
import re

import numpy as np
from scipy.stats import binom

from triage.flags import data, require
from .study import OUT

ROOT = OUT.parent.parent


def top(n, p, r):
    # The positive-part expectation equals np P(Bin(n-1,p)>=k)-k P(Bin(n,p)>k).
    k = binom.isf(r, n, p)
    excess = n * p * binom.sf(k - 1, n - 1, p) - k * binom.sf(k, n, p)
    return k + excess / r


def verify_designs():
    settings = data(OUT / "depth.csv")
    require(len(settings) == 12, "Design count")
    for row in settings:
        q = (1 + int(row["target"]) / 100) / 2
        alpha = 0.05 / int(row["claims"])
        low = int(row["necessary"])
        high = int(row["sufficient"])
        n = np.arange(1, high + 1)
        k = binom.isf(alpha, n, 0.55)
        mix = (alpha - binom.sf(k, n, 0.55)) / binom.pmf(k, n, 0.55)
        roc = binom.sf(k, n, q) + mix * binom.pmf(k, n, q)
        require(
            np.all(roc[: low - 1] < 0.8) and roc[low - 1] >= 0.8, "Lower size mismatch"
        )
        threshold = top(n, 0.55, alpha)
        slack = n - threshold - top(n, 1 - q, 0.10)
        require(np.all(slack[:-1] < 0) and slack[-1] >= 0, "Sufficient size mismatch")
        signed = 2 * threshold[-1] - high
        for field, val in (
            ("best_previous", roc[low - 2]),
            ("best_at_floor", roc[low - 1]),
            ("slack_previous", slack[-2]),
            ("slack", slack[-1]),
            ("lead_points", 100 * signed / high),
            ("votes_single", math.ceil(signed)),
            ("votes_block16", math.ceil(16 * signed)),
        ):
            require(abs(float(row[field]) - val) < 1e-6, field)
    for r in data(OUT / "region_power.csv"):
        target = int(r["chance"]) / 100
        n = int(r["informative"])
        threshold = 1 + int(binom.isf(0.05, n, 0.5))
        require(int(r["wins_required"] or n + 1) == threshold, "Region rule mismatch")
        for p, f in ((0.5, "false_positive"), (target, "power")):
            require(
                abs(float(r[f]) - binom.sf(threshold - 1, n, p)) < 1e-9,
                "Sign tail mismatch",
            )
        if r["first_80"] == "1":
            sizes = np.arange(1, n + 1)
            win = binom.sf(binom.isf(0.05, sizes, 0.5), sizes, target)
            require(np.all(win[:-1] < 0.8) and win[-1] >= 0.8, "First region count")
    print(
        "Verified all 12 depth bounds at every size through the reported limits and 42 region checks."
    )


def counts():
    # Re-read the extra vectors row major. Use physical column numbers only after lookup.
    grids = {}
    for r in data(ROOT / "variants/draws.csv.gz"):
        w = r["window"]
        positions = tuple(int(z) for z in r["positions"].split("|"))
        require(grids.setdefault(w, positions) == positions, "Different readout grid")
    samples = {}
    for r in data(ROOT / "hidden/extra.csv.gz"):
        w, tag, n = r["window"], r["version"], int(r["n"])
        p = grids[w]
        x = np.unpackbits(
            np.frombuffer(bytes.fromhex(r["calls"]), dtype=np.uint8), bitorder="little"
        )
        samples[w, tag] = x[: n * len(p)].reshape(n, len(p)).astype(np.int8)
    passing = defaultdict(dict)
    checked = 0
    for row in data(OUT / "side_odds.csv") + data(OUT / "side_control.csv"):
        f = row["method"]
        if f not in ("sites", "reference", "pairs", "shared"):
            continue
        e = row["edit"]
        w, tag = e.split("-")
        p = tuple(int(row[k]) for k in ("left", "middle", "right"))
        j = [grids[w].index(i) for i in p]
        n = int(row["n"])
        scores = []
        for key, direction in (("WT", -1), (tag, 1)):
            m = samples[w, key][:n, j]
            # +/-1 encodings, in signed integer arithmetic.
            a, b, c = 2 * m.T - 1
            val = (a - c) * b // 2 * direction * int(row["direction"])
            scores.extend(np.sum(val.reshape(2, n // 2), axis=1))
        require(
            scores == [int(row[k]) for k in ("wt1", "wt2", "alt1", "alt2")],
            "Wrong extra calls",
        )
        if min(scores) * 20 >= n:
            passing[f][e] = p
        checked += 1
    require(checked == 404, "Missing nominations")
    for r in data(OUT / "side_groups.csv"):
        names = r["members"].split("|")
        w = r["window"]
        positions = tuple(int(r[k]) for k in ("left", "middle", "right"))
        y = [e.split("-")[1] for e in names]
        n = int(r["depth"])
        require(
            all(passing[r["method"]][e] == positions for e in names), "Group assignment"
        )
        selected = np.array([samples[w, t][:n] for t in y])
        common = selected[
            :,
            :,
            [
                j
                for j, p in enumerate(grids[w])
                if all(abs(p - int(t[1:-1])) > 5 for t in y)
            ],
        ]
        z = selected[:, :, [grids[w].index(i) for i in positions]]
        z = z @ np.array([4, 2, 1])
        codes = np.array([0, 1, 0, -1, -1, 0, 1, 0])[z]
        tables = np.array([np.bincount(i, minlength=8) for i in z])
        for field, values in (
            ("net", codes.sum(axis=1)),
            ("votes", codes),
            ("trio_tables", tables),
            ("trio_rows", z),
            ("shared_grids", common),
            ("full_grids", selected),
        ):
            require(
                len(np.unique(values, axis=0)) == int(r["distinct_" + field]), field
            )
        if len(names) > 1:
            for field, v in (("rows", z), ("calls", common)):
                i, j = np.triu_indices(len(names), 1)
                d = (v[i] != v[j]).reshape(len(i), -1).sum(1)
                require(
                    int(r["min_different_" + field]) == d.min()
                    and int(r["max_different_" + field]) == d.max(),
                    "Row distances",
                )
    print(
        "Verified 404 nominations and the pattern, order and full-grid comparisons from unpacked calls."
    )
    return passing


def independent(items, gap, edits):
    # Include/exclude by vertex on the whole multi-region graph.
    ids = sorted(items)
    points = []
    for e in ids:
        s = set(items[e])
        if edits:
            s.add(int(e[5:-1]))
        points.append({i + d for i in s for d in range(gap + 1)})
    bad = [
        sum(
            1 << j
            for j, b in enumerate(ids)
            if b[:3] == a[:3]
            and (a[5:-1] == b[5:-1] or not points[i].isdisjoint(points[j]))
        )
        for i, a in enumerate(ids)
    ]

    @lru_cache(maxsize=None)
    def search(mask):
        if not mask:
            return 0, 1
        i = mask.bit_length() - 1
        a, b = search(mask & ~bad[i])
        c, d = search(mask ^ (1 << i))
        if a + 1 > c:
            return a + 1, b
        if a + 1 < c:
            return c, d
        return c, b + d

    return search((1 << len(ids)) - 1)


def motifs():
    # Compute log odds on both sequence orientations by a matrix sliding sum.
    labels = {
        r["region"]: r["window"] for r in data(ROOT / "support/provenance/recount.csv")
    }
    dna = {
        labels[r["region"]]: r["context"]
        for r in data(ROOT / "visibility/inputs/contexts.csv.gz")
        if r["group"] == "active" and r["region"] in labels
    }
    counts = (
        np.array(
            [
                list(map(int, re.findall(r"\d+", s)))
                for s in (ROOT / "hidden/MA0139.1.txt").read_text().splitlines()[1:]
            ]
        )
        + 0.5
    )
    pwm = np.log2(counts / counts.sum(axis=0)) + 2
    for row in data(OUT / "side_motifs.csv"):
        e = row["edit"]
        seq = dna[e[:3]]
        x = np.array(["ACGT".index(b) for b in seq])
        x = np.lib.stride_tricks.sliding_window_view(x, 19)
        scores = np.stack(
            [m[x, np.arange(19)].sum(axis=1) for m in (pwm, pwm[::-1, ::-1])]
        )
        require(
            np.count_nonzero(scores >= 12) == int(row["matches"]), "CTCF match count"
        )
        p = int(row["overlapping_start"]) - 510
        strand = int(row["overlapping_strand"] == "-")
        require(
            abs(scores[strand, p] - float(row["overlapping_score"])) < 1e-6,
            "CTCF score",
        )
        if row["distance"]:
            positions = np.nonzero(scores >= 12)[1] + 510
            i = int(e[5:-1])
            require(
                min(np.maximum(0, abs(i - positions - 9) - 9)) == int(row["distance"]),
                "CTCF distance",
            )


def run():
    verify_designs()
    passing = counts()
    for r in data(OUT / "side_spacing.csv"):
        z = independent(passing[r["method"]], int(r["gap"]), int(r["include_edits"]))
        require(z == (int(r["maximum"]), int(r["ties"])), "Disjoint count mismatch")
    for r in data(OUT / "side_reuse.csv"):
        if r["region"] != "all":
            continue
        hits = passing[r["method"]]
        require(
            len(hits) == int(r["edits"])
            and len({k[:-1] for k in hits}) == int(r["bases"]),
            "Reuse",
        )
        require(
            len({(k[:3], v[1]) for k, v in hits.items()}) == int(r["middles"]),
            "Middle count",
        )
    motifs()
    print(
        "Verified disjoint sets and ties in 40 comparisons and independent CTCF scores."
    )


if __name__ == "__main__":
    run()
