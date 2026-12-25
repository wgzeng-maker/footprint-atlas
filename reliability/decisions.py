"""Secondary evaluation: estimator error and independent read halves in native data."""

from __future__ import annotations

from collections import Counter

import numpy as np

from logic import TOGETHER, Evidence, bounds, divide
from project import panel, seed

BANDS = ("20-69", "70-139", "140-250")
EST = ("joined", "paper", "two_flanks", "sharp", "gap_mid", "exact_mid")
LABELS = ("all", "common", "common_any_split", "common_all_joined")
EPS = 1e-12


def half(w):
    rng = np.random.default_rng(seed("halves/" + w.key))
    partition = np.zeros((len(w.x), 1), bool)
    partition[rng.permutation(len(w.x))[: len(w.x) // 2]] = True
    return partition


def subset(z, ix):
    return Evidence(z.low[:, ix], z.high[:, ix], z.split_real[:, ix], z.split_gap[:, ix])


def estimates(passed, truth, pred, masks, eligible, ok):
    estimates = {"joined": np.ones_like(truth)}
    for k in ("paper", "two_flanks", "sharp"):
        accepted = masks[k][:, ok] & eligible[:, ok]
        estimates[k] = divide(
            (accepted & (pred[:, ok] == TOGETHER)).sum(0), accepted.sum(0), np.nan
        )
    estimates["gap_mid"] = (passed["gap"] + passed["hi"]) / 2
    estimates["exact_mid"] = (passed["lo"] + passed["hi"]) / 2
    return estimates


def loss(scores, guess, truth, g):
    common = np.isfinite(guess["sharp"]) & np.isfinite(guess["paper"])
    some = truth < 1.0
    for label, base in zip(
        LABELS, (np.ones_like(common), common, common & some, common & ~some), strict=True
    ):
        if not base.any():
            continue
        a = scores[label]
        a["n"] += base.sum()
        a["up"] += (base & (truth > 0.5)).sum()
        a["down"] += (base & (truth < 0.5)).sum()
        a["all_joined"] += (base & ~some).sum()
        a["any_split"] += (base & some).sum()
        for name, val in guess.items():
            keep = base & np.isfinite(val)
            delta = val[keep] - truth[keep]
            a[name + "_n"] += len(delta)
            a[name + "_ae"] += np.abs(delta).sum()
            a[name + "_bias"] += delta.sum()
            a[name + "_outside"] += (keep & ((val < g["lo"] - EPS) | (val > g["hi"] + EPS))).sum()
            if label != "all" and name != "two_flanks":
                if not np.array_equal(keep, base):
                    raise AssertionError("Not common")
                a[name + "_minus_paper"] += (
                    np.abs(delta) - np.abs(guess["paper"][keep] - truth[keep])
                ).sum()


def decide(stats, span, g):
    for k, here in zip(BANDS, (span < 70, (span >= 70) & (span < 140), span >= 140), strict=True):
        if not here.any():
            continue
        a = stats[k]
        lo = g["lo"][here]
        hi = g["hi"][here]
        gap = g["gap"][here]
        a["n"] += len(lo)
        a["width"] += (hi - lo).sum()
        a["gain"] += (lo - gap).sum()
        a["up"] += (lo > 0.5).sum()
        a["down"] += (hi < 0.5).sum()
        a["new"] += ((lo > 0.5) & (gap <= 0.5)).sum()
        a["empty"] += (g["parent_min"][here] == 0).sum()


def choose(selected, w, first, z, i, j):
    if first.sum() < 20:
        return selected
    a = bounds(z, first)
    ok = (a["parent_min"] >= 10) & (a["lo"] > 0.5) & (a["gap"] <= 0.5)
    if not ok.any():
        return selected
    ix = np.flatnonzero(ok)
    top = ix[np.lexsort((j[ix], i[ix], -a["parent_min"][ix], -a["lo"][ix]))[0]]
    rank = (a["lo"][top], a["parent_min"][top], -i[top], -j[top])
    if selected is not None and rank <= selected[0]:
        return selected
    # Hold the candidate's data, without using any second-half values to select it.
    return rank, (int(w.p[i[top]]), int(w.p[j[top]])), subset(z, [top])


def check_selection(w, choice, first):
    if choice is None:
        return None
    _, (left, right), z = choice
    out = dict(left=left, right=right, span=right - left)
    for tag, part in (("select", first), ("test", ~first)):
        a = bounds(z, part)
        out[tag + "_rows"] = part.sum()
        for k in (
            "parent_min",
            "parent_max",
            "same_min",
            "same_max",
            "split_min",
            "split_max",
            "gap_split_max",
            "gap",
            "lo",
            "hi",
        ):
            v = a[k][0]
            out[tag + "_" + k] = v if np.isfinite(v) else None
    if out["select_parent_min"] < 10 or out["select_lo"] <= 0.5 or out["select_gap"] > 0.5:
        raise AssertionError("Incorrect selection")
    passes = out["test_rows"] >= 20 and out["test_parent_min"] >= 10
    if not passes:
        status = "too_few"
    elif out["test_lo"] > 0.5:
        status = "exact_only" if out["test_gap"] <= 0.5 else "both"
    elif out["test_hi"] < 0.5:
        status = "reversed"
    else:
        status = "undecided"
    return out | dict(status=status)


class RegionCheck:
    def __init__(self):
        self.candidate = None
        self.first = None
        self.losses = {k: Counter() for k in LABELS}
        self.bands = {k: Counter() for k in BANDS}

    def update(self, w, i, j, z, use, ok, g, y, pred, masks):
        decide(self.bands, w.p[j[ok]] - w.p[i[ok]], g)
        if use is not None:
            if ok.any():
                guess = estimates(g, y, pred, masks, use, ok)
                loss(self.losses, guess, y, g)
        else:
            if self.first is None:
                self.first = half(w)
            self.candidate = choose(self.candidate, w, self.first, z, i, j)

    def collect(self, w, ledger, meta):
        for label, row in self.losses.items():
            if row["n"]:
                ledger["errors"].append(meta | dict(subset=label) | dict(row))
        for name, row in self.bands.items():
            if row["n"]:
                ledger["distance"].append(meta | dict(band=name) | dict(row))
        if self.candidate is not None:
            ledger["repeat"].append(meta | check_selection(w, self.candidate, self.first))


def ledger():
    return {k: [] for k in ("errors", "distance", "repeat")}


def save(group, data, out):
    for k, rows in data.items():
        if k == "errors":
            for row in rows:
                for name in EST:
                    if name != "two_flanks":
                        row.setdefault(name + "_minus_paper", None)
        panel.save(out / (group + "_" + k + ".csv.gz"), rows)
