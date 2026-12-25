"""Check existing selected links on the same grid after withholding edit-adjacent values."""

from __future__ import annotations

import re
import sys
from collections import Counter
from itertools import product
import numpy as np

from records_io import check, INPUT, OUTPUT, ROOT, read_csv, write_csv

sys.path.insert(0, str(ROOT.parent / "reliability"))
from branches import Panel, analyze as compare, saved, direction  # noqa: E402
from project import pinned, published  # noqa: E402

MODES = ("recorded", "eligibility", "triplet", "eleven")
METRICS = ("overall", "within")


def parse_edit(version):
    changes = {}
    for token in version.split("+"):
        check(
            bool(re.fullmatch("[ACGT][0-9]+[ACGT]", token)), "Expected a substitution"
        )
        x = int(token[1:-1])
        check(
            x not in changes and 0 <= x < 2048 and token[0] != token[-1],
            "Bad sequence change",
        )
        changes[x] = (token[0], token[-1])
    return changes


def targets(sequence):
    return {
        i + 510: (sequence[i - 1] == "G", sequence[i + 1] == "G")
        for i in range(2, len(sequence) - 2)
        if sequence[i] == "C" and (sequence[i - 1] == "G" or sequence[i + 1] == "G")
    }


def screen(inputs):
    seqs = {r["region"]: r["context"] for r in read_csv(inputs / "contexts.csv.gz")}
    results = {}
    for item in read_csv(inputs / "screen.csv.gz"):
        key = item["window"], item["version"]
        check(key not in results, "Repeated screen entry")
        s = seqs[item["region"]]
        t = list(s)
        edits = parse_edit(item["version"])
        for p, (old, new) in edits.items():
            if not 510 <= p < 1538:
                # Four screen edits lie outside even the two flanks, and cannot
                # change the readout coordinates. No calls are imputed there.
                continue
            check(t[p - 510] == old, "Mismatched reference base")
            t[p - 510] = new
        a, b = targets(s), targets(t)
        check(
            a.keys() == b.keys(), "Unexpected coordinate change in the original screen"
        )
        masks = {
            "recorded": [],
            "eligibility": [p for p in a if a[p] != b[p]],
            "triplet": [p for p in a if min(abs(p - i) for i in edits) <= 1],
            "eleven": [p for p in a if min(abs(p - i) for i in edits) <= 5],
        }
        results[key] = (tuple(a), masks)
    return results


def direct(x, p, pair, where):
    """Independent check for one or two flagged sites using the published classifier."""
    i, j = (int(np.where(p == coord)[0][0]) for coord in pair)
    check(np.all(x >= 0), "Expected complete draws")
    check(len(where) <= 2, "Only use exhaustive checks for small masks")
    values = []
    for bits in product((0, 1), repeat=len(where)):
        y = x.copy()
        y[:, where] = bits
        labels = published(y, p)
        positive = (labels[:, i] == 3) & (labels[:, j] == 3)
        joined = positive & (y[:, i : j + 1] == 1).all(axis=1)
        values.append([joined, positive & ~joined, positive])
    stack = np.array(values)
    # Different rows can independently take different completions.
    return {
        metric + "_" + tag: int(v)
        for tag, reducer in (("min", np.all), ("max", np.any))
        for metric, v in zip(
            ("same", "split", "both"), reducer(stack, axis=0).sum(axis=1), strict=True
        )
    }


def evaluate(case, mode, positions, side="both"):
    p, x, y = case.grid
    where = np.flatnonzero(np.isin(p, positions))
    check(len(where) == len(positions), "Mask outside grid")
    left, right = x.copy(), y.copy()
    check(
        side in ("both", "original", "edited", "delete"),
        "Unrecognized withholding rule",
    )
    if side in ("both", "original"):
        left[:, where] = -1
    if side in ("both", "edited"):
        right[:, where] = -1
    if side == "delete":
        check(
            not set(case.focus).intersection(positions),
            "Cannot remove a selected endpoint",
        )
        keep = ~np.isin(p, positions)
        p, left, right = p[keep], left[:, keep], right[:, keep]
    modified = Panel(case.info, (p, left, right), case.focus)
    (result,) = compare(modified, pair=case.focus)
    if mode == "eligibility" and side == "both" and len(where):
        for sample, raw in (("wt", x), ("alt", y)):
            gold = direct(raw, p, case.focus, where)
            check(
                all(result[sample + "_" + k] == v for k, v in gold.items()),
                "Direct enumeration failed",
            )
    return result


def analyze(out, inputs=INPUT):
    pinned()
    index = screen(inputs)
    summary, rows, selected = Counter(), [], set()
    details = []
    previous = {
        (r["window"], r["version"]): r
        for r in read_csv(ROOT.parent / "reliability" / "results" / "edit_links.csv")
    }
    for case in saved():
        key = case.info["window"], case.info["version"]
        selected.add(key)
        grid, masks = index[key]
        p, x, y = case.grid
        check(
            tuple(p) == grid and len(x) == len(y) == 128,
            "Wrong selected grid or number of draws",
        )
        for mode in MODES:
            r = evaluate(case, mode, masks[mode])
            if mode == "eligibility" and masks[mode]:
                for side in ("original", "edited", "both", "delete"):
                    record = (
                        r if side == "both" else evaluate(case, mode, masks[mode], side)
                    )
                    details.append(
                        (
                            *key,
                            *case.focus,
                            "|".join(map(str, masks[mode])),
                            side,
                            *(
                                record[m + "_" + bound]
                                for m in METRICS
                                for bound in ("low", "high")
                            ),
                        )
                    )
            signs = {m: direction(r[m + "_low"], r[m + "_high"]) for m in METRICS}
            if mode == "recorded":
                base = signs
                check(
                    abs(r["within_low"] - float(previous[key]["delta"])) < 1e-9
                    and r["within_low"] == r["within_high"],
                    "Published effect changed",
                )
            for metric in METRICS:
                summary[mode, metric, "resolved"] += int(
                    signs[metric] in ("up", "down")
                )
                summary[mode, metric, "kept"] += int(
                    signs[metric] == base[metric] and base[metric] in ("up", "down")
                )
                check(
                    signs[metric] == base[metric]
                    or signs[metric] in ("unresolved", "undefined"),
                    "Removing information cannot force a new direction",
                )
            summary[mode, "changed"] += int(bool(masks[mode]))
            rows.append(
                (
                    *key,
                    *case.focus,
                    mode,
                    "|".join(map(str, masks[mode])),
                    *(
                        v
                        for m in METRICS
                        for v in (r[m + "_low"], r[m + "_high"], signs[m])
                    ),
                    r["wt_both_min"],
                    r["wt_both_max"],
                    r["alt_both_min"],
                    r["alt_both_max"],
                )
            )
    check(
        len(index) == 790 and len(selected) == len(previous) == 32,
        "Archive membership changed",
    )
    write_csv(
        out / "sides.csv",
        "window version left right sites side overall_min overall_max within_min within_max",
        details,
    )
    write_csv(
        out / "screen.csv.gz",
        "window version selected sites eligibility triplet eleven",
        (
            (
                *key,
                int(key in selected),
                len(p),
                *("|".join(map(str, masks[m])) for m in MODES[1:]),
            )
            for key, (p, masks) in index.items()
        ),
    )
    write_csv(
        out / "selected.csv",
        "window version left right mode withheld overall_min overall_max overall_sign "
        "within_min within_max within_sign wt_min wt_max alt_min alt_max",
        rows,
    )
    write_csv(
        out / "prediction_summary.csv",
        "mode affected overall_resolved overall_kept within_resolved within_kept",
        (
            (
                m,
                summary[m, "changed"],
                *(
                    summary[m, metric, k]
                    for metric in METRICS
                    for k in ("resolved", "kept")
                ),
            )
            for m in MODES
        ),
    )


if __name__ == "__main__":
    analyze(OUTPUT)
