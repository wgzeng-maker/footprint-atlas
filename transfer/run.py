"""Transfer frozen human spatial coefficients to two measured mouse panels."""

import argparse
import csv
import hashlib
from pathlib import Path
import sys
from collections import defaultdict
from tempfile import TemporaryDirectory
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "reliability"))
from records import read  # noqa: E402

GROUPS = ("active", "background")
MODES = ("complete", "five")
REPEATS = 19_999
MIN_PAIRS = 200
MIN_REGIONS = 50


def coefficients():
    """Load published slopes without importing any prediction or training modules."""
    with (ROOT / "fiber/results/matched_bands.csv").open(newline="") as f:
        values = {
            (r["test_panel"], int(r["band"])): float(r["slope"])
            for r in csv.DictReader(f)
        }
    table = np.array([[values[s, j] for j in range(6)] for s in ("initial", "new")])
    if table.shape != (2, 6) or not np.isfinite(table).all():
        raise ValueError("Bad input slopes")
    return table.mean(axis=0)


def prepare(w):
    pos = w.p.astype(int) - 1024
    left = np.where((pos >= -128) & (pos <= -33))[0]
    right = np.where((pos >= 33) & (pos <= 128))[0]
    inverse = {x: j for j, x in enumerate(pos)}
    dist = np.array(
        [d for d in range(129, 512) if d in inverse and -d in inverse], dtype=int
    )
    mirror_left = np.array([inverse[-d] for d in dist], dtype=int)
    mirror_right = np.array([inverse[d] for d in dist], dtype=int)
    return pos, left, right, dist, mirror_left, mirror_right


def inspect(w, group, mode, beta):
    pos, left_ix, right_ix, dist, mirror_left, mirror_right = prepare(w)
    if mode not in MODES:
        raise ValueError("Unrecognized selection")
    if mode == "five":
        depth = (w.x >= 0).sum(axis=0)

        def best(j):
            return j[np.lexsort((np.abs(pos[j]), -depth[j]))[:5]]

        left_ix, right_ix = best(left_ix), best(right_ix)
    row = dict(
        group=group,
        mode=mode,
        region=w.key,
        chrom=w.info["chrom"],
        molecules=len(w.x),
        left=len(left_ix),
        right=len(right_ix),
        mirrors=len(dist),
        complete=0,
        matched=0,
        tied=0,
        scored=0,
        status="flank_grid",
        baseline="",
        forecast="",
        gain="",
        alignment="",
    )
    empty = np.array([], dtype=float)
    if min(len(left_ix), len(right_ix)) < 5:
        return row, empty
    keep = (w.x[:, np.r_[left_ix, right_ix]] >= 0).all(axis=1)
    row["complete"] = int(keep.sum())
    if row["complete"] < 2:
        row["status"] = "depth"
        return row, empty
    x = w.x[keep]
    left = x[:, left_ix].sum(axis=1)
    right = x[:, right_ix].sum(axis=1)
    delta = left / len(left_ix) - right / len(right_ix)
    bins = defaultdict(list)
    for j, idx in enumerate(w.index[keep]):
        code = (
            left[j] * 2 >= len(left_ix),
            right[j] * 2 >= len(right_ix),
            left[j] + right[j],
        )
        digest = hashlib.sha256(
            f"atlas-flank-1|{group}|{w.key}|{idx}".encode()
        ).digest()
        bins[code].append((digest, j))
    pairs = []
    for code in sorted(bins):
        ids = [j for _, j in sorted(bins[code])]
        pairs.extend(zip(ids[::2], ids[1::2]))
    row["matched"] = len(pairs)
    ij = np.array(pairs, dtype=int).reshape((-1, 2))
    if np.unique(ij).size != ij.size:
        raise ValueError("Reused read")
    a, b = ij.T
    ok = left[a] != left[b]
    row["tied"] = int((~ok).sum())
    a, b = a[ok], b[ok]
    if not len(dist) or not len(a):
        row["status"] = "no_mirror" if not len(dist) else "no_contrast"
        return row, empty
    valid = (x[:, mirror_left] >= 0) & (x[:, mirror_right] >= 0)
    joint = valid[a] & valid[b]
    ok = joint.any(axis=1)
    a, b, joint = a[ok], b[ok], joint[ok]
    if not len(a):
        row["status"] = "no_joint_calls"
        return row, empty
    side = x[:, mirror_left].astype(float) - x[:, mirror_right].astype(float)
    bands = (dist - 129) // 64
    mask = bands[:, None] == np.arange(6)
    counts = joint.astype(int) @ mask
    y = ((side[a] - side[b]) * joint) @ mask / np.maximum(1, counts)
    prediction = (delta[a] - delta[b])[:, None] * beta[None, :]

    def average(z):
        return (z * (counts > 0)).sum(axis=1) / (counts > 0).sum(axis=1)

    baseline = average(y * y)
    err = average((prediction - y) ** 2)
    align = average(prediction * y)
    row.update(
        scored=len(a),
        status="used",
        baseline=baseline.mean(),
        forecast=err.mean(),
        gain=(baseline - err).mean(),
        alignment=align.mean(),
    )
    return row, align


def summarize(group, mode, rows, values):
    selected = [r for r in rows if r["status"] == "used"]
    summary = dict(
        group=group,
        mode=mode,
        regions=len(rows),
        enough_grid=sum(min(r["left"], r["right"]) >= 5 for r in rows),
        possible=sum(
            min(r["left"], r["right"]) >= 5 and r["mirrors"] > 0 for r in rows
        ),
        used=len(selected),
    )
    for key in ("molecules", "complete", "matched", "tied", "scored"):
        summary[key] = sum(r[key] for r in rows)
    if len(selected) < MIN_REGIONS or summary["scored"] < MIN_PAIRS:
        summary.update(decision="insufficient")
        for r in rows:
            for k in ("baseline", "forecast", "gain", "alignment"):
                r[k] = ""
        return summary
    scores = np.array([r["gain"] for r in selected])
    means = np.empty(10000)
    rng = np.random.default_rng(13285)
    for start in range(0, len(means), 500):
        sample = rng.integers(len(scores), size=(500, len(scores)))
        means[start : start + 500] = scores[sample].mean(axis=1)
    lower, upper = np.quantile(means, [0.025, 0.975])
    chrom = np.array([r["chrom"] for r in selected])
    omitted = np.array([scores[chrom != k].mean() for k in sorted(set(chrom))])
    z = np.concatenate([a / len(a) for a in values if len(a)]) / len(selected)
    if abs(z.sum() - np.mean([r["alignment"] for r in selected])) > 1e-12:
        raise ValueError("Incorrect region weights")
    rng = np.random.default_rng(70241)
    extreme = 0
    for start in range(0, REPEATS, 200):
        size = min(200, REPEATS - start)
        signs = 2 * rng.integers(0, 2, (size, len(z)), dtype=np.int8) - 1
        extreme += int(np.sum(signs @ z >= z.sum() - 1e-13))
    p = (1 + extreme) / (1 + REPEATS)
    summary.update(
        baseline=np.mean([r["baseline"] for r in selected]),
        forecast=np.mean([r["forecast"] for r in selected]),
        gain=scores.mean(),
        lower=lower,
        upper=upper,
        positive=int((scores > 0).sum()),
        omit_min=omitted.min(),
        omit_max=omitted.max(),
        alignment=z.sum(),
        p=p,
        decision=(
            "descriptive"
            if mode != "complete"
            else "supported"
            if p <= 0.025 and z.sum() > 0 and lower > 0
            else "inconclusive"
        ),
    )
    return summary


def save(path, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fields, lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow(
                {
                    k: f"{v:.12g}" if isinstance(v, (float, np.floating)) else v
                    for k, v in r.items()
                }
            )


def run(dest):
    beta = coefficients()
    tables = []
    details = []
    for group in GROUPS:
        windows = list(read(ROOT / "reliability" / "inputs" / (group + ".bin.gz")))
        for mode in MODES:
            rows, values = zip(
                *(inspect(w, group, mode, beta) for w in windows), strict=True
            )
            summary = summarize(group, mode, rows, values)
            print(
                group,
                mode,
                summary["used"],
                "regions",
                summary["scored"],
                "pairs",
                summary["decision"],
            )
            tables.append(summary)
            details.extend(rows)
    save(dest / "summary.csv", tables)
    save(dest / "regions.csv", details)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--out", type=Path, help="Write to a new directory instead of comparing"
    )
    opts = ap.parse_args()
    if opts.out:
        opts.out.mkdir(parents=True, exist_ok=False)
        run(opts.out)
    else:
        with TemporaryDirectory() as tmp:
            run(Path(tmp))
            for name in ("summary.csv", "regions.csv"):
                if (Path(tmp) / name).read_bytes() != (
                    HERE / "results" / name
                ).read_bytes():
                    raise ValueError("Different transfer result in " + name)
        print("Reproduced the mouse transfer check.")
