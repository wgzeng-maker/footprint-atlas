"""Compare the number of joined runs in all draws and among double-long draws.

Reads stored calls only. Uses the existing Atlas comparison adapter and pair scan.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from archived import LINKS, TAIL, decode
from project import Rules, panel, pinned
from readout import scan

LABELS = (
    "opposite",
    "within_only",
    "overall_only",
    "same_direction",
    "both_flat",
    "unresolved",
    "may_be_empty",
    "no_group",
)


@dataclass(frozen=True)
class Panel:
    info: dict
    grid: tuple | None
    focus: tuple | None


def saved(additional=False):
    for r in panel.read(TAIL if additional else LINKS):
        p = np.asarray(panel.unpack(r["positions"]), int)
        n = int(r["n"]) if additional else 128
        wt, alt = (decode(r[key], len(p), n) for key in ("original", "edited"))
        info = dict(
            window=r["window"],
            version=r["version"],
            source="additional_predictions" if additional else "archived_predictions",
            wt_id="WT",
            alt_id=r["version"],
            status="archived_matched",
            wt_rows=len(wt),
            alt_rows=len(alt),
            wt_sites=len(p),
            alt_sites=len(p),
            common_sites=len(p),
        )
        focus = None if additional else (int(r["left"]), int(r["right"]))
        yield Panel(info, (p, wt, alt), focus)


def supplied(path, source, mapping=None, project=False):
    from compare import align, series

    for a, b in series(path, source, mapping):
        info, grid = align(a, b, project)
        yield Panel(info, grid, None)


def direction(lo, hi):
    if lo is None or hi is None:
        return "undefined"
    if lo > 0:
        return "up"
    if hi < 0:
        return "down"
    if lo == hi == 0:
        return "flat"
    return "unresolved"


def classify(a, b):
    """Tight intervals for each marginal question. No comparison of point estimates
    across different definitions or assumption of joint attainability of extrema."""
    if not a["both_max"] or not b["both_max"]:
        return "no_group"
    if not a["both_min"] or not b["both_min"]:
        return "may_be_empty"
    overall = direction(
        b["same_min"] * a["rows"] - a["same_max"] * b["rows"],
        b["same_max"] * a["rows"] - a["same_min"] * b["rows"],
    )
    # Compare exact integers. If the two-long group is forced to be
    # nonempty, both endpoint expressions have a positive denominator.
    within = direction(
        b["same_min"] * a["split_min"] - a["same_max"] * b["split_max"],
        b["same_max"] * a["split_max"] - a["same_min"] * b["split_min"],
    )
    if "unresolved" in (overall, within):
        return "unresolved"
    if overall == within:
        return "both_flat" if overall == "flat" else "same_direction"
    if overall == "flat":
        return "within_only"
    if within == "flat":
        return "overall_only"
    return "opposite"


def difference(a, b, c, d):
    """Return a/b - c/d. Subtract before rounding so exact ties stay tied."""
    return (a * d - c * b) / (b * d)


def link(info, a, b, focus=None):
    pair = a["left"], a["right"]
    if pair != (b["left"], b["right"]):
        raise AssertionError("Different anchors")
    record = {k: info[k] for k in ("window", "version", "source", "status", "cutoff", "border")}
    record.update(
        left=pair[0],
        right=pair[1],
        interior=a["interior"],
        gap_bp=a["longest_gap_bp"],
        previous_selection=(pair == focus) if focus is not None else None,
        result=classify(a, b),
    )
    for tag, z in (("wt", a), ("alt", b)):
        for field in (
            "rows",
            "endpoints_recorded",
            "continuous_coverage",
            "same_min",
            "same_max",
            "split_min",
            "split_max",
            "both_min",
            "both_max",
            "low",
            "high",
        ):
            record[tag + "_" + field] = z[field]
    for name, num, den in (
        ("overall", "same", "rows"),
        ("group", "both", "rows"),
        ("within", None, None),
    ):
        if num is None and a["both_min"] and b["both_min"]:
            low = difference(
                b["same_min"],
                b["same_min"] + b["split_max"],
                a["same_max"],
                a["same_max"] + a["split_min"],
            )
            high = difference(
                b["same_max"],
                b["same_max"] + b["split_min"],
                a["same_min"],
                a["same_min"] + a["split_max"],
            )
        elif num is None:
            low = b["low"] - a["high"] if b["low"] is not None and a["high"] is not None else None
            high = b["high"] - a["low"] if b["high"] is not None and a["low"] is not None else None
        else:
            low = difference(b[num + "_min"], b[den], a[num + "_max"], a[den])
            high = difference(b[num + "_max"], b[den], a[num + "_min"], a[den])
        record[name + "_low"] = low
        record[name + "_high"] = high
    record["opposing_margin"] = (
        min(abs(record[k]) for k in ("within_low", "within_high", "overall_low", "overall_high"))
        if record["result"] == "opposite"
        else None
    )
    return record


def analyze(item, rules=Rules(), pair=None):
    if item.grid is None:
        return
    p, wt, alt = item.grid
    info = item.info | dict(cutoff=rules.cutoff, border=rules.border)
    if pair is not None and not np.isin(pair, p).all():
        return
    for a, b in zip(scan(wt, p, rules, pair=pair), scan(alt, p, rules, pair=pair), strict=True):
        yield link(info, a, b, item.focus)


def counts(z, tag, kind):
    if kind == "rows":
        return str(z[tag + "_rows"])
    start = z[tag + "_" + kind + "_min"]
    stop = z[tag + "_" + kind + "_max"]
    return str(start) if start == stop else f"{start}..{stop}"


def percent(a, b):
    if a is None:
        return "--"
    return f"{a:.1%}" if a == b else f"{a:.1%}..{b:.1%}"


def display(z):
    source = (
        "saved predictions"
        if z["source"] == "archived_predictions"
        else z["source"] + ", " + z["status"]
    )
    print(f"\n{z['window']}  {z['version']}     [{z['left']}]----[{z['right']}]    {source}")
    print(f"{'':<32}{'Original':>17}  {'Edited':>17}")
    for name, title in [
        ("rows", "All rows"),
        ("both", "+-- Both labels long"),
        ("same", "|   +-- One joined run"),
        ("split", "|   +-- Separate runs"),
    ]:
        print(f"{title:<32}{counts(z, 'wt', name):>17}  {counts(z, 'alt', name):>17}")
    for k, title in (("overall", "Joined / all rows"), ("within", "Joined / both long")):
        sides = []
        for tag in ("wt", "alt"):
            if k == "overall":
                sides.append(
                    percent(
                        z[tag + "_same_min"] / z[tag + "_rows"],
                        z[tag + "_same_max"] / z[tag + "_rows"],
                    )
                )
            else:
                sides.append(percent(z[tag + "_low"], z[tag + "_high"]))
        print(f"{title:<32}{sides[0]:>17}  {sides[1]:>17}")
    explain = {
        "opposite": "The two percentages move in opposite directions.",
        "within_only": "The overall share stays fixed. The within-group share changes.",
        "overall_only": "The overall share changes. The within-group share stays fixed.",
        "same_direction": "Both percentages move in the same direction.",
        "both_flat": "Neither percentage changes.",
        "no_group": "At least one group cannot exist. Its percentage is undefined.",
        "may_be_empty": "At least one group can be empty. Ranges apply only if it exists.",
        "unresolved": "Missing readings leave at least one comparison unresolved.",
    }
    print(explain[z["result"]])
    print(f"Longest gap inside the pair without a listed site = {z['gap_bp']} bases.")


def run(cases, args, path=None):
    rules = Rules(cutoff=args.cutoff, border=args.border)
    if rules.cutoff < rules.border:
        raise ValueError("Long cutoff must be at least the edge threshold")
    summaries = []
    detail = args.pair or args.selected
    if detail:
        print("Counts on the listed grid. Two dots separate possible limits.")
    else:
        print("Window   Edit                Pairs   Opposite   Within only   Uncertain   Max pp")

    def rows():
        for w in cases:
            r = w.info
            if (args.window and args.window != r["window"]) or (
                args.edit and args.edit != r["version"]
            ):
                continue
            pair = w.focus if args.selected else args.pair
            tally = Counter()
            strongest = None
            for z in analyze(w, rules, pair=pair):
                tally[z["result"]] += 1
                if z["opposing_margin"] is not None and (
                    strongest is None or strongest["opposing_margin"] < z["opposing_margin"]
                ):
                    strongest = z
                if detail:
                    display(z)
                yield z
            total = sum(tally.values())
            status = r["status"] if w.grid is None or total else "pair_unavailable"
            if not total:
                print(r["window"], r["version"], status, "   skipped")
            elif not detail:
                unavailable = sum(tally[k] for k in ("unresolved", "may_be_empty", "no_group"))
                margin = f"{100 * strongest['opposing_margin']:.1f}" if strongest else "--"
                print(
                    f"{r['window']:<8} {r['version']:<18} {total:>6} {tally['opposite']:>10} {tally['within_only']:>13} {unavailable:>11} {margin:>8}"
                )
            summaries.append(
                r
                | dict(
                    status=status,
                    cutoff=rules.cutoff,
                    border=rules.border,
                    request="selected" if args.selected else "pair" if args.pair else "all",
                    requested_left=pair[0] if pair is not None else None,
                    requested_right=pair[1] if pair is not None else None,
                    strongest_left=strongest["left"] if strongest else None,
                    strongest_right=strongest["right"] if strongest else None,
                    strongest_margin=strongest["opposing_margin"] if strongest else None,
                    pairs=total,
                )
                | {k: tally[k] for k in LABELS}
            )
        if not summaries:
            raise ValueError("No matching comparisons")

    if path is None:
        for _ in rows():
            pass
    else:
        # Output runs in a new temporary directory, then moves into place as a unit.
        target = path.resolve()
        if path.is_symlink() or target.exists() or not target.parent.is_dir():
            raise FileExistsError("Choose a new directory in an existing folder")
        with TemporaryDirectory(dir=target.parent) as work:
            stage = Path(work) / "output"
            stage.mkdir()
            panel.save(stage / "links.csv.gz", rows())
            if not sum(r["pairs"] for r in summaries):
                # No invented edge rows when all records were skipped.
                print("No comparable pairs. See summary.csv for exclusion reasons.")
            panel.save(stage / "summary.csv", summaries)
            stage.rename(target)
    if not detail:
        print("\nOpposite = the overall and within-group shares change in opposite directions.")
        print("Within only = the overall share stays fixed, the conditional share changes.")
        print("Uncertain includes unresolved comparisons and missing or empty groups.")
        print("Max pp = largest change guaranteed in both directions, in percentage points.")
        print("Even tiny differences count. These are descriptive comparisons of the rows.")
    print(
        f"\nPairs checked = {sum(r['pairs'] for r in summaries):,}. Comparisons = {len(summaries)}."
    )
    if path is not None:
        print(f"Full output saved in {path}")
    if any(r["status"] == "projected" for r in summaries):
        print("Projected to common sites. The shorter grid changes the definition of a run.")
    if any(r["source"] != "observed" for r in summaries):
        print("Model predictions only. No edited DNA measured here.")
    print("Descriptive counts. Pairs overlap. No significance testing.")
    return summaries


def parse(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--window")
    p.add_argument("--edit")
    modes = p.add_mutually_exclusive_group()
    modes.add_argument(
        "--selected", action="store_true", help="One earlier selected pair per archived edit"
    )
    modes.add_argument("--pair", type=int, nargs=2, metavar=("LEFT", "RIGHT"))
    inputs = p.add_mutually_exclusive_group()
    inputs.add_argument(
        "--input", type=Path, help="Atlas JSON or two-enzyme SMFNet samples v2 HDF5"
    )
    inputs.add_argument(
        "--additional", action="store_true", help="Later model draws for five R01 edits"
    )
    p.add_argument("--source", choices=("predicted", "observed"))
    p.add_argument("--map", type=Path)
    p.add_argument(
        "--project", action="store_true", help="Explicitly restrict to shared listed sites"
    )
    p.add_argument("--out", type=Path, help="New directory for summaries and all pair rows")
    p.add_argument("--cutoff", type=float, default=70)
    p.add_argument("--border", type=float, default=50)
    args = p.parse_args(argv)
    if args.pair and args.pair[0] >= args.pair[1]:
        p.error("Choose increasing coordinates")
    if args.additional and args.selected:
        p.error("Select a --pair for additional draws, or scan every pair")
    if args.input:
        if args.source is None or args.selected:
            p.error("Choose --source for external inputs. --selected requires the supplied archive")
        if args.input.suffix.lower() not in (".json", ".h5", ".hdf5"):
            p.error("Choose Atlas JSON or a two-enzyme v2 HDF5 file")
    elif args.map or args.project or args.source:
        p.error("The source, map and projection options require --input")
    return args


def main(argv=None):
    a = parse(argv)
    pinned()
    cases = supplied(a.input, a.source, a.map, a.project) if a.input else saved(a.additional)
    run(cases, a, a.out)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, ImportError, OSError) as exc:
        raise SystemExit(str(exc))
