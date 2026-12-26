"""Predict overlap at a held-out nucleotide using archived SMFNet draws."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from statistics import fmean

from combinations.audit import decode
from patches.tables import data, emit, require
from .study import (
    ROOT,
    OUT,
    Ledger,
    RANGES,
    avg,
    dec,
    estimate,
    odds,
    point,
    ranges,
    score,
)

METHODS = (
    "independent",
    "original_odds",
    "mean_odds",
    "base_neighbor",
    "rate_neighbor",
    "same_dna",
)
BATCHES = ("second", "third")


def base(tag):
    return int(tag[1:-1])


def counts(bits, pair, block):
    mask = (1 << 64) - 1
    i, j = ((bits[x] >> (64 * (1 + BATCHES.index(block)))) & mask for x in pair)
    return (
        (~(i | j) & mask).bit_count(),
        (j & ~i).bit_count(),
        (i & ~j).bit_count(),
        (i & j).bit_count(),
    )


def screen(archive):
    selected = {}
    for r in data(ROOT.parent / "recheck/results/edits.csv.gz"):
        if (r["selection"], r["edits"], r["metric"], r["minimum"]) == (
            "pilot",
            "1",
            "within",
            "5",
        ):
            w, tag = r["edit"].split("-")
            require(
                (w, tag) not in selected and w == r["window"] and r["points"] == "10",
                "Bad candidate",
            )
            selected[w, tag] = (int(r["left"]), int(r["right"])) if r["left"] else None
    require(
        set(selected)
        == {
            (w, t) for w, p in archive.items() for t in p if t != "WT" and "+" not in t
        },
        "Incomplete archive",
    )
    require(
        len(selected) == 742 and sum(bool(p) for p in selected.values()) == 371,
        "Selection mismatch",
    )
    return selected


def training(all_edits, target, pair):
    require(min(abs(x - base(target)) for x in pair) > 5, "Edited site too close")
    return ["WT"] + sorted(
        t
        for t in all_edits
        if base(t) != base(target) and min(abs(x - base(t)) for x in pair) > 5
    )


def nearest(values, distances):
    best = min(distances.values())
    return fmean(values[t] for t, d in distances.items() if d == best)


def predict(key, rates, tag, train, ledger):
    require(
        all(t == "WT" or base(t) != base(tag) for t in train),
        "Leakage at target nucleotide",
    )
    pts = {t: point(h) for t, h in train.items()}
    pad, bands = ranges(key, list(pts.values()), pts["WT"], rates, ledger)
    values = {t: odds(h) for t, h in train.items()}
    seqdist = {t: abs(base(t) - base(tag)) for t in train if t != "WT"}
    ratedist = {
        t: sum(abs(x - y) for x, y in zip(rates, p.rates)) for t, p in pts.items()
    }
    x, y = map(float, rates)
    pred = dict(
        independent=x * y,
        original_odds=estimate(x, y, values["WT"]),
        mean_odds=estimate(x, y, fmean(values.values())),
        base_neighbor=estimate(x, y, nearest(values, seqdist or {"WT": 0})),
        rate_neighbor=estimate(x, y, nearest(values, ratedist)),
    )
    return pad, bands, pred


def run(ledger):
    archive = decode()
    selected = screen(archive)
    panel = defaultdict(list)
    for w, t in selected:
        panel[w].append(t)
    predictions = []
    all_edits = []
    for (w, tag), pair in sorted(selected.items()):
        group = "dense" if len(panel[w]) > 5 else "sparse"
        key = f"{w}-{tag}"
        versions = training(panel[w], tag, pair) if pair else []
        all_edits.append(
            dict(
                edit=key,
                group=group,
                singles=len(panel[w]),
                left=pair[0] if pair else "",
                right=pair[1] if pair else "",
                training_edits=len(versions) - 1 if pair else "",
            )
        )
        if not pair:
            continue
        raw = archive[w]
        for target, source in (BATCHES, BATCHES[::-1]):
            h = counts(raw[tag], pair, target)
            truth = point(h)
            train = {t: counts(raw[t], pair, source) for t in versions}
            pad, bands, pred = predict(
                f"{key}-{target}", truth.rates, tag, train, ledger
            )
            pred["same_dna"] = estimate(
                *map(float, truth.rates), odds(counts(raw[tag], pair, source))
            )
            record = dict(
                window=w,
                edit=key,
                group=group,
                batch=target,
                training=source,
                training_edits=len(versions) - 1,
                left_n=h[2] + h[3],
                right_n=h[1] + h[3],
                both_n=h[3],
                observed=dec(truth.low),
                tolerance=dec(pad),
                **{k: dec(x) for k, x in pred.items()},
            )
            predictions.append(score(record, bands, truth.low))
    return all_edits, predictions


def loss(rows, method, outcome):
    for r in rows:
        p = F(r["left_n"]) / 64 if outcome == "within" else F(1)
        if method in RANGES:
            lo, hi = F(r[method + "_lo"]), F(r[method + "_hi"])
            q = (lo + hi) / 2
        else:
            q = F(r[method])
        yield r["window"], float(abs(q - F(r["both_n"]) / 64) / p)


def aggregate(rows):
    for batch in BATCHES:
        for group in ("all", "dense", "sparse", "original_only"):
            for outcome in ("joint", "within"):
                subset = [
                    r
                    for r in rows
                    if r["batch"] == batch
                    and (
                        group in ("all", r["group"])
                        or (group == "original_only" and not r["training_edits"])
                    )
                    and (outcome == "joint" or r["left_n"] >= 5)
                ]
                if not subset:
                    continue
                for method in RANGES + METHODS:
                    by_window = defaultdict(list)
                    for w, x in loss(subset, method, outcome):
                        by_window[w].append(x)
                    width = hits = tighter = ""
                    if method in RANGES:
                        width = avg(
                            (float(r[method + "_hi"]) - float(r[method + "_lo"]))
                            * (64 / r["left_n"] if outcome == "within" else 1)
                            for r in subset
                        )
                        hits = sum(r[method + "_hit"] for r in subset)
                        if method in ("pairs", "shared", "previous"):
                            tighter = sum(r[method + "_tighter"] for r in subset)
                    yield dict(
                        batch=batch,
                        group=group,
                        outcome=outcome,
                        method=method,
                        n=len(subset),
                        windows=len(by_window),
                        edit_mae_pp=avg(x for v in by_window.values() for x in v),
                        window_mae_pp=avg(fmean(v) for v in by_window.values()),
                        width_pp=width,
                        hits=hits,
                        tighter=tighter,
                    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--refit", action="store_true")
    args = parser.parse_args()
    ledger = Ledger(
        OUT, args.refit or args.write, args.write, filename="mouse_proofs.csv.gz"
    )
    selected, held = run(ledger)
    ledger.finish()
    emit("edits.csv", selected, args.write, OUT)
    emit("mouse.csv.gz", held, args.write, OUT)
    emit("mouse_scores.csv", aggregate(held), args.write, OUT)


if __name__ == "__main__":
    main()
