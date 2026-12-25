"""Measure coverage and compatibility in the original mouse molecules."""

import argparse
import csv
from dataclasses import replace
import io
from pathlib import Path
from statistics import median
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from footprint_atlas import data, reference  # noqa: E402
from footprint_atlas.design import Settings  # noqa: E402
from footprint_atlas.core import check  # noqa: E402
from reference.flow import unmatched  # noqa: E402

FOLDER = ROOT / "reference/results"
DEFAULT = Settings()
SETTINGS = {
    "default": DEFAULT,
    "unbuffered": replace(DEFAULT, guard=-1),
    "guard10": replace(DEFAULT, guard=10),
    "radius64": replace(DEFAULT, radius=64),
    "radius128": replace(DEFAULT, radius=128),
    "threshold35": replace(DEFAULT, threshold=35),
    "threshold65": replace(DEFAULT, threshold=65),
}


def encode(rows):
    out = io.StringIO(newline="")
    columns = list(dict.fromkeys(k for row in rows for k in row))
    writer = csv.DictWriter(out, fieldnames=columns, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow(
            {
                k: format(v, ".12g") if isinstance(v, float) else v
                for k, v in row.items()
            }
        )
    return out.getvalue().encode()


def direct(p, x, start, stop, widths):
    """Count spans analytically from gaps before/after each readable mark."""
    counts = np.zeros((len(widths), 2), np.int64)
    widths = np.asarray(widths)[:, None]
    for known in x:
        pos = np.r_[start - 1, p[known >= 0], stop]
        counts[:, 0] += np.maximum(0, np.diff(pos) - widths).sum(1)
        # To include this mark alone a start must both cover it and avoid
        # the nearest other known call on either side.
        a = np.maximum(pos[:-2] + 1, pos[1:-1] - widths + 1)
        b = np.minimum(pos[1:-1], pos[2:] - widths)
        counts[:, 1] += np.maximum(0, b - a + 1).sum(1)
    return counts


def observe(win):
    ref = reference.ref_record(win, DEFAULT)
    covers = ref["coverage"]
    p = win.positions["WT"]
    x = win.measured["WT"]
    widths = [c["width"] for c in covers]
    by_row = direct(p, x, win.start, win.stop, widths)
    eligible = direct(p, np.ones((1, len(p))), win.start, win.stop, widths)
    for c, (u, v), (a, b) in zip(covers, by_row, eligible, strict=True):
        check(
            (u, v, a, b) == (c["unread"], c["single"], c["zero"], c["one"]),
            "Coverage recount",
        )
        yield dict(window=win.name, **{k: z for k, z in c.items() if k != "runs"})


def record(win, name, cfg):
    s = reference.labels(win, cfg)
    n = len(win.measured["WT"])
    row = dict(setting=name, window=win.name, rows=n, status=s["status"])
    if s["status"] != "complete":
        return row
    for tag, first, second in (
        ("later_gap", "later", "observed"),
        ("pilot_gap", "pilot", "observed"),
        ("between", "pilot", "later"),
    ):
        g = s[tag]
        check(
            g["numerator"] == unmatched(s[first], s[second]),
            "Flow and membership calculation disagree",
        )
        check(
            g["denominator"] == sum(s[first]) * sum(s[second]),
            "Invalid count denominator",
        )
        row.update({tag + "_" + k: v for k, v in g.items()})
    row.update(
        resolved=s["resolved"], ambiguous=n - s["resolved"], fraction=s["resolved"] / n
    )
    for group in s["groups"]:
        row[group["state"] + "_definite"] = group["definite"]
        row[group["state"] + "_possible"] = group["possible"]
    for key in ("observed", "later", "pilot"):
        row[key] = "|".join(map(str, s[key][1:]))
    return row


def summarize(name, scores, base):
    rows = [r for r in scores if r["setting"] == name and r["status"] == "complete"]
    common = [r for r in rows if r["window"] in base]
    n = sum(r["rows"] for r in rows)
    resolved = sum(r["resolved"] for r in rows)
    out = dict(
        setting=name,
        windows=len(rows),
        rows=n,
        resolved=resolved,
        pooled=resolved / n,
        median_resolved=median(r["fraction"] for r in rows),
    )
    for key in ("later_gap", "pilot_gap", "between"):
        out[key + "_median"] = median(r[key + "_distance"] for r in rows)
        out[key + "_zero"] = sum(r[key + "_numerator"] == 0 for r in rows)
    out.update(
        joint_only=sum(
            r["later_gap_single"] == 0 < r["later_gap_numerator"] for r in rows
        ),
        sharper=sum(r["later_gap_distance"] > r["later_gap_single"] for r in rows),
        common=len(common),
        median_resolution_change=median(
            r["fraction"] - base[r["window"]]["fraction"] for r in common
        ),
        median_gap_change=median(
            r["later_gap_distance"] - base[r["window"]]["later_gap_distance"]
            for r in common
        ),
    )
    return out


def cover_stats(width, coverage):
    rows = [z for z in coverage if z["width"] == width]
    starts = sum(z["placements"] for z in rows)
    cells = sum(z["rows"] * z["placements"] for z in rows)
    result = dict(width=width, windows=len(rows), starts=starts, possibilities=cells)
    for key in ("zero", "one", "multiple", "unread", "single", "several"):
        sequence = key in ("zero", "one", "multiple")
        result[key] = sum(z[key] for z in rows)
        result[key + "_pooled"] = result[key] / (starts if sequence else cells)
        result[key + "_median"] = median(
            z[key] / (z["placements"] * (1 if sequence else z["rows"])) for z in rows
        )
    return result


def calculate():
    blocks = data.checked(data.files("archive"), "predicted")
    coverage = [item for win in blocks for item in observe(win)]
    totals = [cover_stats(width, coverage) for width in (15, 30, 50, 147)]
    metrics = [
        record(win, name, cfg) for name, cfg in SETTINGS.items() for win in blocks
    ]
    base = {
        r["window"]: r
        for r in metrics
        if r["setting"] == "default" and r["status"] == "complete"
    }
    summary = [summarize(name, metrics, base) for name in SETTINGS]
    check(len(base) == 105 and len(blocks) == 110, "Different window inventory")
    return dict(
        observability=coverage, coverage=totals, windows=metrics, summary=summary
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    results = calculate()
    if args.write:
        FOLDER.mkdir(exist_ok=True)
    for name, rows in results.items():
        expected = encode(rows)
        f = FOLDER / (name + ".csv")
        if args.write:
            f.write_bytes(expected)
        check(expected == f.read_bytes(), "Recalculation differs at " + name)
    r = results["summary"][0]
    print(
        f"Original mouse groups   {r['resolved']:,}/{r['rows']:,} unique labels on {r['windows']} windows."
    )
    print(
        f"Minimum frequency discrepancy   median {r['later_gap_median']:.2%}   {r['later_gap_zero']} exact zeros   {r['joint_only']} visible only jointly."
    )
    print(
        "Rechecked every placement count and every distance by independent calculations."
    )


if __name__ == "__main__":
    main()
