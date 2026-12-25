"""Sensitivity to the original measured missing calls, with no resampling."""

import argparse
from collections import defaultdict
from statistics import median
from run import SETTINGS, FOLDER, encode
from reference.flow import unmatched
from footprint_atlas import data, reference
from footprint_atlas.core import check
import numpy as np


def bracketed(w, width):
    p = w.positions["WT"]
    x = w.measured["WT"]
    known = x >= 0
    starts = np.arange(w.start, w.stop - width + 1)
    first = np.where(known, p[None, :], w.stop).min(1)
    last = np.where(known, p[None, :], w.start - 1).max(1)
    inside = (starts[None, :] > first[:, None]) & (
        starts[None, :] + width <= last[:, None]
    )
    cumulative = np.column_stack([np.zeros(len(x), int), np.cumsum(known, axis=1)])
    a, b = np.searchsorted(p, starts), np.searchsorted(p, starts + width)
    missing = cumulative[:, b] == cumulative[:, a]
    eligible = a < b
    no_target = int((~eligible).sum()) * len(x)
    internal = int((missing & inside & eligible).sum())
    other = int((missing & ~inside & eligible).sum())
    empty = int(missing.sum())
    check(no_target + internal + other == empty, "Empty-span decomposition")
    return dict(
        window=w.name,
        width=width,
        total=int(missing.size),
        empty=empty,
        no_target=no_target,
        internal=internal,
        unbracketed=other,
        inside=int(inside.sum()),
        inside_empty=int((inside & missing).sum()),
        inside_no_target=int((inside & ~eligible).sum()),
    )


def coverage(records, width):
    subset = [r for r in records if r["width"] == width]
    out = dict(width=width)
    for key in subset[0]:
        if key not in ("window", "width"):
            out[key] = sum(r[key] for r in subset)
    for key in ("empty", "no_target", "internal", "unbracketed"):
        out[key + "_rate"] = out[key] / out["total"]
    out["empty_among_bracketed"] = out["inside_empty"] / out["inside"]
    return out


def stress_case(w, tag, name, cfg):
    result = reference.stress(w, tag, cfg)
    row = dict(setting=name, window=w.name, edit=w.key(tag), status="unresolved")
    if result:
        check(
            result["numerator"] == unmatched(result["alt"], result["wt"]),
            "Flow disagreement",
        )
        # The unpaired comparison is counted separately from these histograms.
        row.update(
            {k: v for k, v in result.items() if k != "flanks"}, status="available"
        )
        for key in ("wt", "alt"):
            row[key] = "|".join(map(str, result[key][1:]))
    return row


def summarize(name, rows):
    available = [r for r in rows if r["setting"] == name and r["status"] == "available"]
    by_window = defaultdict(list)
    for r in available:
        by_window[r["window"]].append(r)
    ample = [r for r in available if r["complete"] >= 0.10]
    potential = [r for r in available if r["numerator"] > 0]
    retained = [r for r in available if 10 * r["numerator"] >= r["denominator"]]

    def count(kept):
        return len({r["window"] for r in kept})

    def per_window(rows):
        return sum(
            sum(r["window"] == k for r in rows) / len(by_window[k]) for k in by_window
        ) / len(by_window)

    out = dict(
        setting=name,
        available=len(available),
        windows=len(by_window),
        initial=len(ample),
        initial_windows=count(ample),
        positive=len(potential),
        positive_windows=count(potential),
        retained=len(retained),
        retained_windows=count(retained),
        initial_window_rate=per_window(ample),
        positive_window_rate=per_window(potential),
        retained_window_rate=per_window(retained),
    )
    for key in ("complete", "low", "high"):
        out[key + "_median"] = median(r[key] for r in available)
        out[key + "_window_median"] = median(
            median(r[key] for r in part) for part in by_window.values()
        )
    return out


def calculate():
    blocks = data.checked(data.files("archive"), "predicted")
    spans = [bracketed(w, width) for w in blocks for width in (15, 30, 50, 147)]
    summary = [coverage(spans, width) for width in (15, 30, 50, 147)]
    rows = []
    for name, cfg in SETTINGS.items():
        rows.extend(
            stress_case(w, tag, name, cfg) for w in blocks for tag in sorted(w.edits)
        )
    metrics = [summarize(name, rows) for name in SETTINGS]
    check(metrics[0]["available"] == 719, "Inconsistent eligible edits")
    return dict(spans=spans, brackets=summary, masks=rows, mask_summary=metrics)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    results = calculate()
    for name, rows in results.items():
        expected = encode(rows)
        f = FOLDER / (name + ".csv")
        if a.write:
            f.write_bytes(expected)
        check(
            expected == f.read_bytes(), "Different missing-mask diagnostic at " + name
        )
    q = results["mask_summary"][0]
    print(
        "Group difference at least 10 points",
        q["initial"],
        "of",
        q["available"],
        "before hiding calls,",
        q["retained"],
        "unavoidable afterward.",
    )
    print("Verified by exact matching for each available edit and setting.")


if __name__ == "__main__":
    main()
