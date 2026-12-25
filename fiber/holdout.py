"""Nonoverlapping regional check of the frozen DNA-only comparison. No imputation."""

import argparse
import io
import json
from pathlib import Path

import numpy as np

from benchmark import write
from extract import readback, digest
from forecast import load_model, query
from panel import select, panel, logits
from sources import require, cache_root, local_write
import location
import scales
import triage

PRIMARY = "far_log_vs_constant"
METRICS = (
    PRIMARY,
    "far_log_gain",
    "far_accuracy",
    "far_constant_accuracy",
    "far_accuracy_gain",
    "log_vs_constant",
    "log_gain",
    "accuracy",
    "constant_accuracy",
    "accuracy_gain",
    "residual_alignment",
    "residual_gain",
    "full_gain",
)


def independent(d):
    old = json.loads((d / "cohort.json").read_text())
    new = json.loads((d / "holdout.json").read_text())
    require(len(old) == 52 and len(new) == 42, "Selection differs")
    previously = {k for k, *_ in old}
    centers = [(c, x) for _, c, x, _, _ in old]
    seen = set()
    for key in previously:
        seen.update(readback(d, key)["keys"])
    output = []
    for key, c, x, a, b in new:
        require(
            key not in previously and c in ("chr1", "chr3", "chr6"), "Invalid holdout"
        )
        require(
            all(c != t or abs(x - y) >= 50000 for t, y in centers),
            "Overlapping windows",
        )
        centers.append((c, x))
        previously.add(key)
        raw = readback(d, key)
        require(str(raw["site_sha"]) == digest(f"{c}:{x}:{a}:{b}"), "Stale input")
        require(not seen.intersection(raw["keys"]), "Molecule used twice")
        seen.update(raw["keys"])
        stats, entry = select(raw)
        output.append((key, stats, entry))
    return output


def all_masked(model, item):
    empty = np.empty((0, 1024), dtype=np.int8)
    profile, context = query(model, item["seqs"], empty)
    require(context.shape == (2, 0, 1024), "Unexpected read-conditioned forecast")
    return profile


def profile(d, key, item):
    with np.load(d / ("masked-" + key + ".npz"), allow_pickle=False) as f:
        require(str(f["dna_hash"]) == digest("".join(item["seqs"])), "Unexpected DNA")
        return f["profile"].astype(float)


def infer(d, refresh=False):
    items = independent(d)
    n = sum(s["pass"] for _, s, _ in items)
    print("Additional regions passing", n, "of", len(items), flush=True)
    if n < 24:
        return
    model = load_model(d)
    for k, _, item in panel(d, True):
        err = float(np.max(abs(all_masked(model, item) - logits(d, k, item)[0])))
        print(k, "maximum difference from original batching", err, flush=True)
        require(err < 0.0002, "Different profile calculation")
    for key, s, item in items:
        if not s["pass"]:
            continue
        path = d / ("masked-" + key + ".npz")
        if path.exists() and not refresh:
            profile(d, key, item)
            continue
        stream = io.BytesIO()
        np.savez_compressed(
            stream,
            profile=all_masked(model, item).astype("f4"),
            dna_hash=np.array(digest("".join(item["seqs"]))),
        )
        local_write(path, stream.getvalue())
        print(key, "profile saved", flush=True)


def summarize(rows):
    """Only the full-panel first metric is eligible for a pass/fail decision."""
    require(len(rows) >= 24, "Too few regions")
    results = []
    for omit in ("", "1", "3", "6"):
        group = [r for r in rows if not omit or not r["region"].startswith(omit + "-")]
        x = np.array([[r[k] for k in METRICS] for r in group])
        n = len(x)
        sample = np.random.default_rng(99317).integers(n, size=(10000, n))
        lo, hi = np.quantile(x[sample].mean(axis=1), [0.025, 0.975], axis=0)
        drop = (x.sum(axis=0) - x) / (n - 1)
        for j, k in enumerate(METRICS):
            result = "descriptive"
            if not omit and k == PRIMARY:
                result = (
                    "held_up"
                    if lo[j] > 0 and drop[:, j].min() > 0
                    else ("worse" if hi[j] < 0 else "unclear")
                )
            results.append(
                dict(
                    setting="omit_chr" + omit if omit else "all",
                    contrast=k,
                    regions=n,
                    positive=int(sum(x[:, j] > 0)),
                    mean=x[:, j].mean(),
                    lower=lo[j],
                    upper=hi[j],
                    omit_low=drop[:, j].min(),
                    omit_high=drop[:, j].max(),
                    decision=result,
                )
            )
    return results


def run(d, dest):
    dest.mkdir(parents=True, exist_ok=True)
    items = independent(d)
    write(dest / "holdout_coverage.csv", [dict(region=k, **s) for k, s, _ in items])
    if sum(s["pass"] for _, s, _ in items) < 24:
        print("Insufficient usable windows. Coverage only.")
        return
    details = []
    bins = []
    ranks = []
    for k, s, item in items:
        if not s["pass"]:
            continue
        z = profile(d, k, item)
        # Use the same position and read-pair code as the initial study.
        # No extra permutation hypothesis is tested on the holdout.
        values, _ = location.evaluate(item, z, np.random.default_rng(0), 0)
        details.append(dict(region=k, **values))
        bins.append(scales.decompose(k, item, z))
        ranks.append(dict(region=k, **triage.endpoints(item, z)))
    summary = summarize(details)
    rank, ordered = triage.rank(ranks)
    write(dest / "holdout.csv", summary)
    write(dest / "holdout_regions.csv", details)
    write(dest / "holdout_scales.csv", scales.summarize(bins))
    write(dest / "holdout_scales_regions.csv", [r for block in bins for r in block])
    write(dest / "holdout_ranking.csv", [rank])
    write(dest / "holdout_ranking_regions.csv", ordered)
    print("Frozen endpoint", summary[0])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory")
    ap.add_argument("--predict", action="store_true")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    d = cache_root(args.directory)
    if args.predict:
        infer(d)
    run(d, args.out or d / "aggregate")
