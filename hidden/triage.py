"""Prioritize from just 64 draws. Export the full decision list and a random audit."""

import argparse
from collections import Counter
import csv
import math
from pathlib import Path
import random
import sys

import numpy as np

from pairs import scan

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "variants"))
import eligibility  # noqa: E402
from predictions import load  # noqa: E402


def scores(x, y, p, stats=None):
    """Use only 64 paired simulation rows per version, never the later draws."""
    if (
        x.shape != y.shape
        or x.shape != (64, len(p))
        or len(p) < 2
        or not np.all(np.diff(p) > 0)
    ):
        raise ValueError(
            "Need 64 ordered draws per version at two or more aligned sites"
        )
    if not (np.isin(x, (0, 1)).all() and np.isin(y, (0, 1)).all()):
        raise ValueError("Only complete pilot predictions can be scored")
    if stats is None:
        stats = scan(x, y, np.triu_indices(len(p), 1))
    delta = stats.profile
    peak = int(np.argmax(abs(delta)))
    at = int(np.argmax(abs(stats.same)))
    ia, ib = stats.ij[0][at], stats.ij[1][at]
    half = y[:32].sum(0, dtype=int) - x[:32].sum(0, dtype=int)
    return dict(
        peak=max(abs(delta)) / 64,
        site=int(p[peak]),
        site_change=delta[peak] / 64,
        mean=abs(delta.sum()) / (64 * len(p)),
        mae=abs(delta).mean() / 64,
        rms=np.sqrt((delta * delta).mean()) / 64,
        cross=(half * (delta - half)).mean() / 32**2,
        pair=abs(stats.same[at]) / 64,
        left=int(p[ia]),
        right=int(p[ib]),
        agreement=stats.same[at] / 64,
        surplus=max(stats.surplus) / 64,
    )


def reason(r, site_points=5, pair_points=10):
    if 100 * r["peak"] > site_points:
        return "site"
    if 100 * r["pair"] >= pair_points:
        return "pair"
    return "defer"


def evaluate(w, version, guard=5, site_points=5, pair_points=10):
    p = w.positions["WT"]
    other = w.positions[version]
    x, y = w.draws["WT"][:64], w.draws[version][:64]
    row = dict(
        window=w.name,
        version=version,
        edit=w.name + "-" + version,
        source=w.source,
        original_sites=len(p),
        edited_sites=len(other),
        guard=guard,
        site_points=site_points,
        pair_points=pair_points,
        ref_n=len(x),
        alt_n=len(y),
    )
    if not np.array_equal(p, other):
        return dict(**row, decision="unresolved", reason="grid_changed")
    if len(x) < 64 or len(y) < 64:
        return dict(**row, decision="unresolved", reason="few_draws")
    edits = sorted(w.edited[version])
    keep = eligibility.distance(p, edits) > guard
    row["retained"] = int(keep.sum())
    if keep.sum() < 2:
        return dict(**row, decision="unresolved", reason="few_sites")
    if (x[:, keep] < 0).any() or (y[:, keep] < 0).any():
        return dict(**row, decision="unresolved", reason="missing_pilot_calls")
    row.update(scores(x[:, keep], y[:, keep], p[keep]))
    label = reason(row, site_points, pair_points)
    return dict(**row, decision=label, reason="")


def decide(windows, guard=5, site_points=5, pair_points=10, audit=0.10, seed=8129):
    if not (
        guard >= -1
        and 0 <= site_points <= 100
        and 0 < pair_points <= 100
        and 0 <= audit <= 1
    ):
        raise ValueError("Check the guard, point thresholds and audit fraction")
    rows = [
        evaluate(w, t, guard, site_points, pair_points)
        for w in windows
        for t in sorted(w.edited)
    ]
    if not rows:
        raise ValueError("No edits to screen")
    options = sorted(r["edit"] for r in rows if r["decision"] == "defer")
    if len(set(r["edit"] for r in rows)) != len(rows):
        raise ValueError("Repeated edit key")
    chosen = set(random.Random(seed).sample(options, math.ceil(len(options) * audit)))
    for row in rows:
        if row["edit"] in chosen:
            row["decision"] = "audit"
        row.update(audit_fraction=audit, audit_seed=seed)
    return sorted(rows, key=lambda r: r["edit"])


def save(rows, path):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: (format(x, ".10g") if isinstance(x, (float, np.floating)) else x)
                    for k, x in row.items()
                }
            )


def overview(rows):
    counts = Counter(r["decision"] for r in rows)
    print("PILOT  First 64 draws only. These decisions prioritize model follow-up.")
    print(
        "  ".join(
            f"{name} {counts[name]}"
            for name in ("site", "pair", "audit", "defer", "unresolved")
        )
    )
    keep = [r for r in rows if r["decision"] in ("site", "pair", "audit")]
    if not counts["unresolved"]:
        n = len(rows) + len({r["window"] for r in rows})
        total = 64 * n + 128 * (len(keep) + len({r["window"] for r in keep}))
        print(
            f"With WT reuse, {total:,} draws would be needed versus {192 * n:,} for all edits."
        )
    else:
        print(
            "Review unresolved comparisons separately. No negative call was assigned."
        )
    print("A deferred edit can still change patterns. No predictions were generated.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--archive", action="store_true", help="Use the 790 archived edits"
    )
    mode.add_argument(
        "--input", type=Path, help="Prediction JSON accepted by variants/scan.py"
    )
    mode.add_argument(
        "--demo", action="store_true", help="Use the synthetic pattern reversal"
    )
    parser.add_argument(
        "--guard",
        type=int,
        default=5,
        help="Bases to exclude around this edit. -1 keeps all",
    )
    parser.add_argument("--site-points", type=float, default=5)
    parser.add_argument("--pair-points", type=float, default=10)
    parser.add_argument(
        "--audit",
        type=float,
        default=0.10,
        help="Fraction of the remaining eligible edits to inspect",
    )
    parser.add_argument("--seed", type=int, default=8129)
    parser.add_argument(
        "--out", type=Path, help="Write a new CSV. Existing files are protected"
    )
    args = parser.parse_args()
    try:
        windows = (
            eligibility.archived(load())
            if args.archive
            else eligibility.supplied(args.input)
        )
        rows = decide(
            windows,
            args.guard,
            args.site_points,
            args.pair_points,
            args.audit,
            args.seed,
        )
        if args.out:
            save(rows, args.out)
        overview(rows)
        if not args.out and not args.archive:
            for row in rows:
                print(row["edit"], row["decision"], row["reason"])
    except (OSError, KeyError, TypeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
