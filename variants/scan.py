"""Rank archived SMFNet edits and draw coverage-aware model summaries, offline."""

import argparse
import csv
import gzip
import hashlib
import re
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "fiber"))
from patterns import classify, cells  # noqa: E402
from networks import graphic, graphml  # noqa: E402
from sources import require  # noqa: E402

SIGNALS = ("profile", "pattern", "within")
SHA = "be7d24753045418d5dfa927ea7f02f3e392e819e962e2ae50f042e06d95126fe"


def load():
    archive = HERE / "draws.csv.gz"
    require(
        hashlib.sha256(archive.read_bytes()).hexdigest() == SHA, "Unexpected archive"
    )
    windows = {}
    with gzip.open(archive, "rt") as f:
        for r in csv.DictReader(f):
            key, t = r["window"], r["version"]
            p = np.array(list(map(int, r["positions"].split("|"))))
            require(
                np.all(np.diff(p) > 0) and p[0] >= 512 and p[-1] < 1536,
                "Bad position grid",
            )
            sites, records = windows.setdefault(key, (p, {}))
            require(t not in records and np.array_equal(p, sites), "Changed grid")
            records[t] = np.unpackbits(
                np.frombuffer(bytes.fromhex(r["calls"]), dtype=np.uint8),
                bitorder="little",
            ).reshape((192, len(p)))
    with gzip.open(ROOT / "visibility/results/screen.csv.gz", "rt") as f:
        expected = {
            (r["window"], r["version"]): int(r["sites"]) for r in csv.DictReader(f)
        }
    require(
        expected
        == {(k, t): len(p) for k, (p, z) in windows.items() for t in z if t != "WT"},
        "Missing or added edit",
    )
    with gzip.open(ROOT / "reliability/inputs/candidates.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            p, z = windows[r["window"]]
            require(r["positions"] == "|".join(map(str, p)), "Historical mask")
            for sample, label in (("WT", "original"), (r["version"], "edited")):
                got = np.packbits(z[sample][64:], bitorder="little").tobytes().hex()
                require(got == r[label], "Different historical predictions")
    return windows


def grid(p, variants, radius, guard):
    edits = sorted({int(i) for t in variants for i in re.findall(r"\d+", t)})
    center = (min(edits) + max(edits)) // 2
    unmasked = np.abs(p[:, None] - edits).min(axis=1) > guard
    left = (p >= center - radius) & (p < center)
    right = (p >= center) & (p < center + radius)
    outer = ~(left | right)
    meta = dict(
        center=center,
        radius=radius,
        guard=guard,
        sites=len(p),
        retained=int(unmasked.sum()),
        left_targets=int(left.sum()),
        right_targets=int(right.sum()),
        outer_targets=int(outer.sum()),
        left=int((unmasked & left).sum()),
        right=int((unmasked & right).sum()),
        outer_left=int((unmasked & outer & (p < center)).sum()),
        outer_right=int((unmasked & outer & (p >= center)).sum()),
    )
    return meta, (left & unmasked, right & unmasked, outer & unmasked, unmasked)


def moment(x, code, outer):
    """Conditional joint counts grouped into the original seeds of 16 samples."""
    require(
        len(x) >= 32 and len(x) % 16 == 0, "Require at least two complete seed batches"
    )
    h = np.eye(4)[code].reshape((-1, 16, 4))
    y = x[:, outer].reshape((-1, 16, int(outer.sum())))
    return h.mean(axis=1), np.einsum("bds,bdj->bsj", h, y) / 16


def distinct(z, p):
    """Average a state-specific joint moment times a frequency from another batch."""
    n = len(z)
    return (z.sum(axis=0) * p.sum(axis=0)[:, None] - np.einsum("bsj,bs->sj", z, p)) / (
        n * (n - 1)
    )


def vector(x, y, a, b, outer, keep):
    px, mx = moment(x, a, outer)
    py, my = moment(y, b, outer)
    return (
        x[:, keep].mean(axis=0) - y[:, keep].mean(axis=0),
        (px - py).mean(axis=0),
        distinct(mx, py) - distinct(my, px),
    )


def split_score(x, y, a, b, outer, keep):
    h = len(x) // 2
    u, v = [
        vector(x[j], y[j], a[j], b[j], outer, keep)
        for j in (slice(0, h), slice(h, None))
    ]
    return {
        name: np.sum(alpha * beta) / n
        for name, alpha, beta, n in zip(
            SIGNALS, u, v, (keep.sum(), 1, outer.sum()), strict=True
        )
    }


def compare(window, t, x, y, meta, masks, threshold):
    lft, rgt, outer, keep = masks
    key = window + "-" + t
    row = dict(
        region=key,
        window=window,
        version=t,
        changes=1 + t.count("+"),
        threshold=threshold,
        n_ref=len(x) - 64,
        n_alt=len(y) - 64,
        **meta,
    )
    if min(lft.sum(), rgt.sum(), outer.sum()) < 5:
        return dict(**row, status="unresolved"), []
    a, b = [classify(z, lft, rgt, threshold) for z in (x, y)]
    values = {}
    for stage, j in (("screen", slice(0, 64)), ("check", slice(64, 192))):
        scores = split_score(x[j], y[j], a[j], b[j], outer, keep)
        values.update({stage + "_" + k: v for k, v in scores.items()})
    n = len(a) - 64
    levels, states = cells(
        np.r_[a[64:], b[64:]],
        np.concatenate([x[64:, outer], y[64:, outer]]).mean(axis=1),
        np.repeat([0, 1], n),
    )
    # The within-pattern score and the common-mass summary use different estimands.
    return dict(**row, status="usable", **values, **levels), [
        dict(region=key, **r) for r in states
    ]


def select(rows):
    singles = [r for r in rows if r["changes"] == 1 and r["status"] == "usable"]
    if len(singles) < 2:
        return []

    def best(metric):
        return min(singles, key=lambda r: (-r[metric], r["version"]))

    output = []
    for name in ("pattern", "within"):
        pick = best("screen_" + name)
        simple = best("screen_profile")
        outcome = "check_" + name
        repeat = best(outcome)
        output.append(
            dict(
                window=pick["window"],
                choices=len(singles),
                target=name,
                selected=pick["version"],
                profile_choice=simple["version"],
                later_choice=repeat["version"],
                selected_score=pick[outcome],
                profile_score=simple[outcome],
                average=np.mean([r[outcome] for r in singles]),
            )
        )
    return output


def summarize(choices):
    totals = []
    rng = np.random.default_rng(16754)
    for group in "RW":
        for target in ("pattern", "within"):
            chosen = [
                r
                for r in choices
                if r["window"].startswith(group) and r["target"] == target
            ]
            if len(chosen) < 2:
                continue
            n = len(chosen)
            boot = rng.integers(n, size=(10000, n))
            for k in ("average", "profile_score"):
                z = np.array([float(r["selected_score"]) - float(r[k]) for r in chosen])
                lo, hi = np.quantile(z[boot].mean(axis=1), [0.025, 0.975])
                omit = (z.sum() - z) / (n - 1)
                totals.append(
                    dict(
                        panel=group,
                        target=target,
                        reference=k,
                        windows=n,
                        same=sum(r["selected"] == r["profile_choice"] for r in chosen),
                        repeats=sum(r["selected"] == r["later_choice"] for r in chosen),
                        wins=int((z > 0).sum()),
                        mean=z.mean(),
                        lower=lo,
                        upper=hi,
                        omit_low=omit.min(),
                        omit_high=omit.max(),
                    )
                )
    return totals


def panels(windows, radius=192, threshold=50, guard=5):
    require(
        1 <= threshold <= 100 and 1 <= radius <= 1024 and -1 <= guard <= 1024,
        "Invalid controls",
    )
    for k, (p, samples) in windows.items():
        meta, masks = grid(p, samples, radius, guard)
        yield [
            compare(k, t, samples["WT"], y, meta, masks, threshold)
            for t, y in samples.items()
            if t != "WT"
        ]


def output(dest, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with dest.open("w", newline="") as f:
        writer = csv.DictWriter(f, keys, lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow(
                {
                    k: f"{v:.12g}" if isinstance(v, (float, np.floating)) else v
                    for k, v in r.items()
                }
            )


def run(windows, dest, radius=192, threshold=50, guard=5, maps=None):
    all_rows, states, choices = [], [], []
    if maps:
        (dest / "maps").mkdir()
    for group in panels(windows, radius, threshold, guard):
        choices.extend(select([r for r, _ in group]))
        for meta, details in group:
            all_rows.append(meta)
            states.extend(details)
            if maps in ("all", meta["region"]):
                for ext, render in (("svg", graphic), ("graphml", graphml)):
                    (dest / "maps" / (meta["region"] + "." + ext)).write_text(
                        render(meta, details), encoding="utf-8"
                    )
    output(dest / "edits.csv", all_rows)
    output(dest / "patterns.csv", states)
    output(dest / "choices.csv", choices)
    output(dest / "ranking.csv", summarize(choices))
    print(
        f"Guard {guard}    {len(all_rows)} edits    {sum(r['status'] == 'usable' for r in all_rows)} interpretable on this grid"
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--radius", type=int, default=192)
    ap.add_argument("--threshold", type=int, default=50)
    ap.add_argument(
        "--guard",
        type=int,
        default=5,
        help="Distance masked around each edited position in the window. -1 retains every site.",
    )
    ap.add_argument("--maps", help="all or one edit code such as R01-G922T")
    ap.add_argument(
        "--out",
        type=Path,
        help="Create a new directory for this analysis. Without this option, check the default and no-guard results.",
    )
    args = ap.parse_args()
    data = load()
    if args.out:
        if (
            args.maps
            and args.maps != "all"
            and args.maps
            not in {k + "-" + t for k, (_, s) in data.items() for t in s if t != "WT"}
        ):
            ap.error("Unknown edit code")
        if not (
            1 <= args.threshold <= 100
            and 1 <= args.radius <= 1024
            and -1 <= args.guard <= 1024
        ):
            ap.error(
                "Choose threshold 1 to 100, radius 1 to 1024 and guard -1 to 1024."
            )
        args.out.mkdir(parents=True, exist_ok=False)
        run(data, args.out, args.radius, args.threshold, args.guard, args.maps)
        return
    if (args.radius, args.threshold, args.guard) != (192, 50, 5) or args.maps:
        ap.error("Use --out with adjustable settings or map export")
    for guard, folder in [(5, "default"), (-1, "full")]:
        with TemporaryDirectory() as d:
            run(data, Path(d), guard=guard)
            for path in Path(d).glob("*.csv"):
                source = HERE / "results" / folder / path.name
                if path.read_bytes() != source.read_bytes():
                    raise ValueError(f"Different result in {path.name} for {folder}")
    print("All archived draws and saved scores checked.")


if __name__ == "__main__":
    main()
