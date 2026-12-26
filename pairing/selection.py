"""Rotate the nomination block and compare equally sized sets of predictions."""

from collections import defaultdict
import numpy as np

from activation.tables import table
from footprint_atlas.core import check
from . import features, links, nominate, study

TOLERANCE = (0, 15, 50, 147)
FORECASTS = ("base", "full", "mid")
STAGES = ("chosen", "single", "average")


def evaluate(predictions, outcome):
    """Keep the loss of an average distinct from the average of losses."""
    p = predictions / nominate.SCALE
    m = p.mean(1)
    values = {}
    for label, predicted in zip(FORECASTS, (p[:, 0], p[:, 1], m), strict=True):
        loss = predicted**2 + outcome * (1 - 2 * predicted)
        a, b = predicted[1:]
        average = (a + b) / 2
        combined = average**2 + outcome * (1 - 2 * average)
        check(
            np.allclose(
                loss[1:].mean(0) - combined, ((a - b) / 2) ** 2, rtol=0, atol=1e-13
            ),
            "Averaging identity",
        )
        for stage, scores in zip(STAGES, (loss[0], loss[1:], combined), strict=True):
            values[f"{stage}_{label}"] = float(scores.mean())
    return values


def proximity(sites, ids, picks, delta):
    """Each initial pair counts at most once per follow-up ranking."""
    metrics = defaultdict(int)
    for k in (1, 2):
        first = picks[0]
        follow = picks[k]
        gap = abs(sites[:, None, :] - sites[follow][None, :, :]).max(2)
        same = np.sign(delta[0, first, None]) * np.sign(delta[k, follow]) > 0
        for width in TOLERANCE:
            inside = gap <= width
            metrics[f"near{width}"] += int(inside[first].any(1).sum())
            metrics[f"same{width}"] += int((inside[first] & same).any(1).sum())
            metrics[f"area{width}"] += int(inside[ids].any(1).sum())
    return metrics


def rotate(r, seq):
    forecasts = np.array([x for x, raw in seq])
    ids = np.flatnonzero(r.d >= features.CUT)
    target = r.counts["all"]
    sites = np.column_stack([r.positions[k] for k in r.ij])
    for start in range(3):
        blocks = np.roll(forecasts, -start, axis=0)
        picks = np.array([nominate.select(r.ij, ids, a, b) for a, b in blocks])
        check(picks.shape == (3, nominate.TARGET), "Short rotation")
        out = dict(window=r.name, chrom=r.chrom, start=start, eligible=len(ids))
        delta = blocks[:, 1] - blocks[:, 0]
        out.update(proximity(sites, ids, picks, delta))
        for scope, selection in (("top", picks[0]), ("all", ids)):
            keep = selection[target.use[selection]]
            check(len(keep) > 0, "Empty window under rotation")
            out[scope + "_n"] = len(keep)
            scores = evaluate(blocks[:, :, keep], target.target[keep])
            out.update({scope + "_" + key: value for key, value in scores.items()})
        yield out


def check_same(rows):
    first = {r["window"]: r for r in links.read("batches") if r["depth"] == "64"}
    combos = set()
    for row in rows:
        w = row["window"]
        combos.add((w, row["start"]))
        if row["start"]:
            continue
        earlier = first[w]
        for scope in ("top", "all"):
            check(
                row[f"{scope}_n"] == int(earlier[f"{scope}_n"]), "Different denominator"
            )
            for time, stage in (("first", "chosen"), ("later", "average")):
                for model in FORECASTS:
                    delta = (
                        float(earlier[f"{scope}_{time}_{model}"])
                        - row[f"{scope}_{stage}_{model}"]
                    )
                    check(abs(delta) < 1e-9, "Rotation did not reproduce original")
    check(len(rows) == len(combos) == 300 and len(first) == 100, "Missing rotation")


def nearby(rows):
    for width in TOLERANCE:
        n = 2 * nominate.TARGET * len(rows)
        pairs = 2 * sum(r["eligible"] for r in rows)
        area = sum(r[f"area{width}"] for r in rows)
        close = sum(r[f"near{width}"] for r in rows)
        same = sum(r[f"same{width}"] for r in rows)
        share = sum(r[f"area{width}"] / (2 * r["eligible"]) for r in rows) / len(rows)
        yield dict(
            bases=width,
            evaluated=n,
            near=close,
            same=same,
            fraction=close / n,
            same_fraction=same / n,
            eligible=pairs,
            covered=area,
            reference=share,
        )


def contrasts():
    for stage in STAGES:
        yield stage + "_base", stage + "_full"
        yield "half", stage + "_full"
        yield stage + "_mid", stage + "_full"
    for model in FORECASTS:
        yield "chosen_" + model, "single_" + model
        yield "single_" + model, "average_" + model
        yield "chosen_" + model, "average_" + model
    yield "chosen_mid", "single_full"
    yield "chosen_mid", "average_full"


def summarize(rows):
    for mode in ("initial", "rotated"):
        groups = defaultdict(list)
        for r in rows:
            if mode == "rotated" or r["start"] == 0:
                groups[r["window"]].append(r)
        names = sorted(groups)
        chrom = np.array([groups[k][0]["chrom"] for k in names])
        samples = study.stratified(chrom)
        for scope in ("top", "all"):
            total = sum(r[f"{scope}_n"] for g in groups.values() for r in g)
            values = {"half": np.full(len(names), 0.25)}
            for model in FORECASTS:
                for time in STAGES:
                    key = f"{time}_{model}"
                    values[key] = np.array(
                        [
                            np.mean([r[scope + "_" + key] for r in groups[k]])
                            for k in names
                        ]
                    )
            for a, b in contrasts():
                diff = values[a] - values[b]
                lo, hi = np.quantile(diff[samples].mean(1), [0.025, 0.975])
                yield dict(
                    plan=mode,
                    scope=scope,
                    scored=total,
                    windows=len(names),
                    base=a,
                    alternative=b,
                    before=float(values[a].mean()),
                    after=float(values[b].mean()),
                    gain=float(diff.mean()),
                    low=float(lo),
                    high=float(hi),
                    wins=int((diff > 0).sum()),
                    chr8=float(diff[chrom == "chr8"].mean()),
                    chr16=float(diff[chrom == "chr16"].mean()),
                )


def report(rows, write=False):
    check_same(rows)
    for name, data in (
        ("rotations", rows),
        ("selection", list(summarize(rows))),
        ("nearby", list(nearby(rows))),
    ):
        table(name, data, write, directory=study.RESULTS)
    for r in nearby(rows):
        print(
            f"{r['bases']:3} bases within each endpoint   {r['near']} of {r['evaluated']} overlap, {r['same']} in same direction"
        )


if __name__ == "__main__":
    import argparse
    from . import repeat

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    records = []
    option = p.parse_args()
    for _ in repeat.run(study.inputs(), rotations=records, short=True):
        pass
    report(records, option.write)
