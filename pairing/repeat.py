"""Re-evaluate fixed forecasts on disjoint batches of saved, unedited draws."""

import argparse
import csv
from dataclasses import replace
import gzip
import hashlib
from itertools import combinations
from statistics import mean
import numpy as np

from activation.tables import table
from footprint_atlas import data
from footprint_atlas.core import check
from . import features, links, nominate, study


def blocks(window, reference, additional=None):
    if window.startswith("W"):
        check(len(reference) == 192, "W batch length")
        return tuple(np.split(reference, 3))
    skip = 48 if window == "R01" else 0
    together = np.vstack([reference, additional])
    check(len(together) >= 384 + skip, "R batch length")
    return tuple(np.split(together[skip : skip + 384], 2))


def inputs():
    batches = {w.name: w.predictions["WT"] for w in data.files("archive")}
    path = study.ROOT / "hidden" / "extra.csv.gz"
    check(
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "8e7fac1cb890e44461365695537a91285b2f839597e99d70f7b4b9ab2c101c5f",
        "Additional archive",
    )
    extra = {}
    with gzip.open(path, "rt", encoding="ascii", newline="") as f:
        for r in csv.DictReader(f):
            if r["version"] != "WT":
                continue
            w = r["window"]
            n = int(r["n"])
            check(w not in extra and n % 16 == 0, "Unexpected extra rows")
            raw = np.frombuffer(bytes.fromhex(r["calls"]), dtype=np.uint8)
            extra[w] = np.unpackbits(raw, bitorder="little").reshape(
                n, batches[w].shape[1]
            )
    check(set(extra) == {f"R{i:02}" for i in range(1, 10)}, "Extra window IDs")
    return {
        w: blocks(w, x, extra.get(w))
        for w, x in batches.items()
        if w.startswith("W") or w in extra
    }


def update(r, x):
    d, features_new, cols = features.features(r.positions, x, r.ij)
    check(np.array_equal(r.d, d), "Distance drift")
    return replace(r, x=features_new, columns=cols)


def predict(r, draws, fits):
    from . import trees

    sample = update(r, draws)
    values, fields = trees.matrix(sample, (draws.sum(0) + 1) / (len(draws) + 2))
    probabilities = []
    for mode in nominate.MODES:
        model, feature_ids = fits[r.chrom, mode]
        check(np.array_equal(feature_ids, fields[mode]), "Feature labels")
        p = model.predict(values[:, feature_ids])
        probabilities.append(
            np.rint(np.clip(p, 0, 1) * nominate.SCALE).astype(np.int64)
        )
    return np.array(probabilities), sample.raw


def stability(d):
    """Average product with a different batch and average square in a batch."""
    return (
        float(np.mean([a * b for a, b in combinations(d, 2)])),
        float(np.mean(d * d)),
    )


def panel(r, batch):
    forecasts = np.array([p for p, raw in batch])
    raw = np.array([raw for p, raw in batch])
    delta = forecasts[:, 1] - forecasts[:, 0]
    ids = np.flatnonzero(r.d >= features.CUT)
    selected = np.array([nominate.select(r.ij, ids, a, b) for a, b in forecasts])
    check(selected.shape == (len(batch), nominate.TARGET), "Five disjoint pairs")
    fixed = selected[0]
    scale = nominate.SCALE
    cross, square = stability(delta[:, ids] / scale)
    raw_cross, raw_square = stability(raw[:, ids] - 0.5)
    calls = r.counts["all"]
    props = dict(
        window=r.name, chrom=r.chrom, depth=64 if r.name.startswith("W") else 192
    )
    nominated = []
    for j, k in enumerate(fixed, 1):
        first = int(delta[0, k])
        check(first != 0, "Direction undefined")
        later = delta[1:, k] * (1 if first > 0 else -1)
        details = {}
        for index, tag in enumerate(("first", "next", "last")):
            for z, mode in enumerate(("base", "full")):
                details[f"{tag}_{mode}"] = (
                    int(forecasts[index, z, k]) if index < len(batch) else None
                )
            details[f"{tag}_top"] = (
                int(k in selected[index]) if index < len(batch) else None
            )
        nominated.append(
            dict(
                **props,
                rank=j,
                left=int(r.positions[r.ij[0][k]]),
                right=int(r.positions[r.ij[1][k]]),
                **details,
                initial=abs(first) / scale,
                retained=float(np.mean(later)) / scale,
                same=int((later > 0).sum()),
                repeat=int(sum(k in block for block in selected[1:])),
                half_all=int(np.all(2 * later >= abs(first))),
                support=int(calls.use[k]),
                joint=int(calls.reads[k]),
            )
        )
    out = dict(
        **props,
        eligible=len(ids),
        batch_count=len(batch),
        cross=cross,
        square=square,
        raw_cross=raw_cross,
        raw_square=raw_square,
    )
    for kind, keep in (("all", ids), ("top", fixed)):
        ok = keep[calls.use[keep]]
        out[kind + "_n"] = len(ok)
        for trial, values in (
            ("first", forecasts[0]),
            ("later", forecasts[1:].mean(0)),
        ):
            a, b = values[:, ok] / scale
            for mode, v in (("base", a), ("full", b), ("mid", (a + b) / 2)):
                y = calls.target[ok]
                out[f"{kind}_{trial}_{mode}"] = (
                    float((v * v + y * (1 - 2 * v)).mean()) if len(ok) else None
                )
    return nominated, out


def run(regions, *, rotations=None, short=False):
    from . import trees

    drawing = inputs()
    old = {r["window"]: r for r in links.read("trees")}
    for depth, group in ((64, "W"), (192, "R")):
        if short and depth != 64:
            continue
        train = [
            r if depth == 192 else update(r, drawing[r.name][0])
            for r in regions
            if r.name.startswith("W")
        ]
        fits = {}
        fitted = list(
            trees.score(train, models=nominate.MODES, depth=depth, fitted=fits)
        )
        if depth == 192:
            check(
                all(
                    abs(float(old[x["window"]][m]) - x[m]) < 1e-9
                    for x in fitted
                    for m in nominate.MODES
                ),
                "Original scores",
            )
        for r in regions:
            if not r.name.startswith(group) or r.name not in drawing:
                continue
            seq = [predict(r, b, fits) for b in drawing[r.name]]
            if group == "W" and rotations is not None:
                from . import selection

                rotations.extend(selection.rotate(r, seq))
            yield panel(r, seq)


def summary(picks, windows):
    for depth in (64, 192):
        selected = [r for r in picks if r["depth"] == depth]
        data = [r for r in windows if r["depth"] == depth]

        def avg(key):
            return mean(r[key] for r in data)

        def total(key):
            return sum(r[key] for r in selected)

        n = len(selected)
        check(n == nominate.TARGET * len(data), "Top count")
        yield dict(
            depth=depth,
            windows=len(data),
            eligible=sum(r["eligible"] for r in data),
            pairs=n,
            follow=n * (data[0]["batch_count"] - 1),
            repeats=total("repeat"),
            same=total("same"),
            half_all=total("half_all"),
            initial=total("initial") / n,
            retained=total("retained") / n,
            fraction=total("retained") / total("initial"),
            raw_ratio=avg("raw_cross") / avg("raw_square"),
            ratio=avg("cross") / avg("square"),
        )


def losses(windows):
    for depth in (64, 192):
        for kind in ("all", "top"):
            for batch in ("first", "later"):
                data = [r for r in windows if r["depth"] == depth and r[f"{kind}_n"]]

                def vector(mode):
                    return np.array([r[f"{kind}_{batch}_{mode}"] for r in data])

                a, b, m = map(vector, ("base", "full", "mid"))
                differences = a - b
                fields = {}
                for label in study.CHROMS:
                    mask = [r["chrom"] == label for r in data]
                    fields[label] = (
                        float(differences[mask].mean()) if any(mask) else None
                    )
                yield dict(
                    depth=depth,
                    scope=kind,
                    batch=batch,
                    pairs=sum(r[f"{kind}_n"] for r in data),
                    windows=len(data),
                    base=float(a.mean()),
                    full=float(b.mean()),
                    midpoint=float(m.mean()),
                    gain=float(differences.mean()),
                    wins=int((differences > 0).sum()),
                    **fields,
                )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    picks = []
    windows = []
    rotations = []
    for more, row in run(study.inputs(), rotations=rotations):
        picks.extend(more)
        windows.append(row)
    check(len(windows) == 109, "Missing window")
    totals = list(summary(picks, windows))
    summary_loss = list(losses(windows))
    for key, rows in (
        ("selections", picks),
        ("batches", windows),
        ("repeat", totals),
        ("batch_scores", summary_loss),
    ):
        table(key, rows, args.write, directory=study.RESULTS)
    from . import selection

    selection.report(rotations, args.write)
    for row in totals:
        print(
            f"{row['depth']} draws   {row['repeats']} of {row['follow']} repeat nominations, {row['half_all']} of {row['pairs']} retain half   {row['fraction']:.1%} mean retained"
        )


if __name__ == "__main__":
    main()
