"""Enumerate every eligible trio without pruning, then test equal-size nominations."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import chain
import math

import numpy as np
from footprint_atlas import data, sides, within_scan
from triage.flags import require, emit
from .terminal import read
from .study import OUT


@lru_cache(maxsize=3)
def triples(n):
    """Lexicographic L < M < R. At most 140 retained sites in this archive."""
    v = np.arange(n)
    ids = np.nonzero(
        (v[:, None, None] < v[None, :, None]) & (v[None, :, None] < v[None, None, :])
    )
    require(len(ids[0]) == math.comb(n, 3), "Incomplete triple grid")
    return tuple(i.astype(np.int32) for i in ids)


def enumerate_lists(xs, positions, controls):
    # Dot products of +/-1 calls give twice the number agreeing minus n.
    # Use 1/(64*64) as common units to avoid floating point.
    signed = 2 * xs.astype(np.int32) - 1
    totals = signed.sum(1, dtype=np.int32)
    dot = (signed.transpose(0, 2, 1) @ signed) * 32
    direct = 2048 + dot
    baseline = 2048 + totals[:, :, None] * totals[:, None, :] // 2
    require(
        (totals % 2 == 0).all() and xs.shape[:2] == (4, 64), "Unexpected archive sizes"
    )
    left, mid, right = triples(len(positions))
    for key in (
        ("pairs", "sites", "original", "residual") if controls else ("pairs", "sites")
    ):
        if key == "pairs":
            scores = direct
        elif key == "sites":
            scores = baseline
        else:
            scores = direct.copy()
            for b in (0, 2):
                guess = baseline[b + 1]
                if key == "residual":
                    guess = guess + direct[b] - baseline[b]
                    n = totals[b + 1]
                    guess = np.clip(
                        guess,
                        32 * abs(n[:, None] + n[None, :]),
                        4096 - 32 * abs(n[:, None] - n[None, :]),
                    )
                scores[b + 1] = guess
        # Visit every candidate even if the per-pair filter could eliminate it.
        low = 4097
        high = -4097
        for batch, s in enumerate(scores):
            value = s[left, mid] - s[mid, right]
            if batch % 2 == 0:
                value = -value
            low = np.minimum(low, value)
            high = np.maximum(high, value)
        pos = low > -high
        best = np.maximum(low, -high)
        chosen = int(best.argmax())
        hits = np.count_nonzero(best >= 410)
        yield (
            key,
            dict(
                sites=[positions[t[chosen]] for t in (left, mid, right)],
                direction=1 if pos[chosen] else -1,
                margin=int(best[chosen]),
                scale=4096,
                hits=int(hits),
            ),
        )


def recount(x, trio):
    a, b, c = x[:, trio].T.astype(np.int32)
    hist = np.bincount(4 * a + 2 * b + c, minlength=8)
    u, v, w, z = map(int, hist[:4] + hist[7:3:-1])
    return (u, v, z, w)


def test_selected(x, seq, trio, stage):
    for j, k in enumerate(("First", "Second")):
        for b in (0, 1):
            require(
                stage[k][b]["cells"] == recount(x[2 * j + b], trio),
                "Search pattern counts",
            )
    if not seq:
        require("Half 1" not in stage, "Unexpected extra calls")
        return
    for b, matrix in enumerate(seq):
        for name, a in zip(
            ("Half 1", "Half 2", "Pooled"), [*np.split(matrix, 2), matrix], strict=True
        ):
            require(
                stage[name][b]["cells"] == recount(a, trio), "Additional pattern counts"
            )


def run(doc, write=False):
    blocks = list(data.files("archive"))
    extras = within_scan.supplements(blocks)
    windows = {w["name"]: w for w in doc["windows"]}
    nominations = []
    counts = Counter()
    for block in blocks:
        w = windows.pop(block.name)
        for i, j, k, h in w.get("trios", ()):
            cols = [w["sites"].index(a) for a in (i, j, k)]
            rows = block.measured["WT"][:, cols]
            raw = Counter(tuple(map(int, r)) for r in rows)
            codes = [(-1 if a == 2 else a) for a in range(3)]
            require(
                h
                == [
                    raw[left, mid, right]
                    for left in codes
                    for mid in codes
                    for right in codes
                ],
                "Measured codes",
            )
        for row in w["edits"]:
            pos = row["sites"]
            v = row["version"]
            check = row["sides"]
            require(
                pos == [p for p in w["sites"] if abs(p - int(v[1:-1])) > 5], "Guard"
            )
            require(
                check["tested"] == math.comb(len(pos), 3) and check["skipped"] == 0,
                "Coverage",
            )
            counts["tested"] += check["tested"]
            idx = np.searchsorted(block.positions["WT"], pos)
            tags = ("WT", v)
            x = np.stack(
                [
                    block.predictions[tag][s : s + 64, idx]
                    for s in (64, 128)
                    for tag in tags
                ]
            )
            pool = extras.get(block.name, {})
            seq = []
            if v in pool and "WT" in pool:
                n = min(len(pool[tag]) for tag in tags)
                seq = [pool[tag][:n, idx] for tag in tags]
            for key, t in enumerate_lists(x, pos, bool(seq)):
                if key in ("pairs", "sites"):
                    counts[key] += t["hits"]
                    if t["hits"]:
                        item = check[key]
                        require(
                            item["sites"] == t["sites"]
                            and item["direction"] == t["direction"]
                            and item["hits"] == t["hits"]
                            and item["margin"] * 4096 == t["margin"] * item["scale"],
                            "Wrong winner or count " + row["edit"],
                        )
                    else:
                        require(key not in check, "Unexpected winner")
                if not seq and not t["hits"]:
                    continue
                stage = sides.estimates(w, row, t["sites"])
                loc = [pos.index(k) for k in t["sites"]]
                test_selected(x, seq, loc, stage)
                if seq:

                    def signed(name, sign):
                        a, b = stage[name]
                        return -a["score"] * sign, b["score"] * sign

                    nominations.append(
                        dict(
                            edit=row["edit"],
                            method=key,
                            left=t["sites"][0],
                            middle=t["sites"][1],
                            right=t["sites"][2],
                            direction=t["direction"],
                            weakest=t["margin"],
                            n=n,
                            **dict(
                                zip(
                                    ("wt1", "alt1", "wt2", "alt2"),
                                    chain.from_iterable(
                                        signed(v, t["direction"])
                                        for v in ("Half 1", "Half 2")
                                    ),
                                    strict=True,
                                )
                            ),
                        )
                    )
    require(
        not windows and len(nominations) == 404 and counts["tested"] == 88405415,
        "Incomplete census",
    )
    print(
        "Verified all 742 searches and selected molecular pattern counts",
        dict(counts),
        flush=True,
    )
    emit("side_control.csv", nominations, write, OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(read(), parser.parse_args().write)
