"""Calibration, other scoring rules and rearrangements of archived mouse predictions."""

import argparse
import csv
from dataclasses import replace

import numpy as np
from activation.tables import table
from footprint_atlas import data
from footprint_atlas.core import check
from . import features, study

TRIALS = 12
SEED = 95026
FITS = ("raw", "affine", "profile", "paired", "controls", "combined")
SCORES = ("squared", "log_loss", "accuracy")


def measures(w, y, p):
    safe = np.clip(p, 0.001, 0.999)
    return (
        study.brier(w, y, p),
        float(-w @ (y * np.log(safe) + (1 - y) * np.log1p(-safe))),
        float(w @ np.where(p == 0.5, 0.5, np.where(p > 0.5, y, 1 - y))),
    )


def score(regions):
    rows = []
    bins = {k: np.zeros((10, 3)) for k in FITS}
    for chrom, coef, n in study.fits(regions, True):
        train = [study.moments(r, True) for r in regions if r.chrom != chrom]
        check(len(train) == n, "Training split")
        # A forecast using only the raw simulated probability and intercept.
        b = study.coefficients(train, np.array([len(coef) - 4]), penalty=1e-12)
        for r in regions:
            if r.chrom != chrom:
                continue
            preds = study.forecast(r, coef)
            preds["affine"] = np.clip(b[0] + b[-3] * r.raw, 0, 1)
            q = r.counts["all"]
            ok = q.use & (r.d >= features.CUT)
            y = q.target[ok]
            mass = q.total[ok] / q.total[ok].sum()
            for mode in FITS:
                p = preds[mode][ok]
                rows.append(
                    dict(
                        chrom=chrom,
                        window=r.name,
                        method=mode,
                        **dict(zip(SCORES, measures(mass, y, p), strict=True)),
                    )
                )
                group = np.minimum(9, (p * 10).astype(int))
                np.add.at(
                    bins[mode], group, np.column_stack([mass, p * mass, y * mass])
                )
    summary = []
    for model, h in bins.items():
        check(abs(h[:, 0].sum() - len(regions)) < 1e-7, "Calibration mass")
        for i, (wt, p, y) in enumerate(h):
            summary.append(
                dict(
                    method=model,
                    lower=i / 10,
                    weight=wt / len(regions),
                    predicted=p / wt if wt > 0 else None,
                    measured=y / wt if wt > 0 else None,
                )
            )
    return rows, summary


def differences(rows):
    panel = {(r["window"], r["method"]): r for r in rows}
    ids = sorted({k for k, m in panel})
    draws = study.stratified([panel[i, "raw"]["chrom"] for i in ids])
    for base, new in (
        ("profile", "paired"),
        ("controls", "combined"),
        ("raw", "affine"),
        ("profile", "affine"),
        ("affine", "paired"),
    ):
        for key in SCORES:
            a, b = [np.array([panel[i, t][key] for i in ids]) for t in (base, new)]
            diff = (b - a) if key == "accuracy" else (a - b)
            lo, hi = np.quantile(diff[draws].mean(1), [0.025, 0.975])
            yield dict(
                base=base,
                added=new,
                metric=key,
                before=float(a.mean()),
                after=float(b.mean()),
                gain=float(diff.mean()),
                low=float(lo),
                high=float(hi),
                better=int((diff > 0).sum()),
            )


def shuffled(x, ij, rng):
    """Independently permute each column, keeping the same site totals."""
    mixed = rng.permuted(x, axis=0)
    check(np.array_equal(mixed.sum(0), x.sum(0)), "Changed margins")
    p = (x.sum(axis=0) + 1) / (len(x) + 2)
    work = mixed.astype(float)
    both = ((work.T @ work)[ij] + 0.5) / (len(x) + 2)
    return features.q_from_joint(p[ij[0]], p[ij[1]], both)


def buckets(d, p, ij):
    low, high = np.sort(
        np.minimum(3, np.floor(4 * p)).astype(int)[np.stack(ij)], axis=0
    )
    return 16 * (d // 50) + 4 * low + high


def permute(q, key, rng):
    """Permute scores within disjoint strata. A singleton remains in its place."""
    order = np.argsort(key, kind="stable")
    w = rng.permutation(len(q))
    source = w[np.argsort(key[w], kind="stable")]
    check(np.array_equal(key[order], key[source]), "Shuffle strata")
    values = np.empty_like(q)
    values[order] = q[source]
    return values


def compare(regions):
    result = {("profile", "paired"): [], ("controls", "combined"): []}
    for chrom, coef, _ in study.fits(regions, True):
        for r in regions:
            if r.chrom != chrom:
                continue
            pred = study.forecast(r, coef)
            q = r.counts["all"]
            ok = q.use & (r.d >= features.CUT)
            loss = study.assess(r, ok, "all", pred, False)
            for (base, new), values in result.items():
                values.append(loss[base] - loss[new])
    return result


def controls(regions):
    calls = {
        w.name: w.predictions["WT"]
        for w in data.files("archive")
        if w.name.startswith("W")
    }
    buckets_by_key = {}
    for r in regions:
        p = calls[r.name].mean(axis=0)
        buckets_by_key[r.name] = buckets(r.d, p, r.ij)
    for typ in ("original", "columns", "bins"):
        for i in range(1 if typ == "original" else TRIALS):
            rng = np.random.default_rng(SEED + i)
            panel = []
            changed = 0
            total = 0
            for r in regions:
                key = buckets_by_key[r.name]
                if typ == "original":
                    panel.append(r)
                    continue
                if typ == "columns":
                    val = shuffled(calls[r.name], r.ij, rng)
                else:
                    val = permute(r.raw, key, rng)
                ok = (r.d >= features.CUT) & r.counts["all"].use
                changed += int((ok & (np.abs(r.raw - val) > 1e-12)).sum())
                total += int(ok.sum())
                x = r.x.copy()
                x[:, -3:] = np.column_stack(
                    (val, val * np.exp(-r.d / 80), val * np.exp(-r.d / 300))
                )
                panel.append(replace(r, x=x))
            for (base, new), v in compare(panel).items():
                yield dict(
                    mode=typ,
                    seed=SEED + i if i or typ != "original" else None,
                    base=base,
                    added=new,
                    changed=changed / total if total else 0,
                    gain=float(np.mean(v)),
                    better=sum(d > 0 for d in v),
                )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    regions = [r for r in study.inputs() if r.name.startswith("W")]
    rows, summary = score(regions)
    with (study.RESULTS / "windows.csv").open(encoding="ascii", newline="") as stream:
        reference = {
            r["window"]: r
            for r in csv.DictReader(stream)
            if r["panel"] == "W" and r["view"] == "primary"
        }
    for r in rows:
        if r["method"] != "affine":
            check(
                abs(r["squared"] - float(reference[r["window"]][r["method"]])) < 1e-9,
                "Base fit changed",
            )
    delta = list(differences(rows))
    altered = list(controls(regions))
    for stem, items in (
        ("scores", rows),
        ("calibration", summary),
        ("metrics", delta),
        ("shuffle", altered),
    ):
        table(stem, items, args.write, directory=study.RESULTS)
    for item in delta:
        print(item["base"], "to", item["added"], item["metric"], "%.6f" % item["gain"])
    for m in ("columns", "bins"):
        for z in ("paired", "combined"):
            gains = [r["gain"] for r in altered if r["mode"] == m and r["added"] == z]
            print(m, z, "range", min(gains), max(gains))


if __name__ == "__main__":
    main()
