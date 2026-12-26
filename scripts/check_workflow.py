"""Cross-check a default archive run against the historical studies and the saved draws."""

import argparse
import csv
import gzip
import math
from pathlib import Path
import sys
from xml.etree import ElementTree as ET

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from footprint_atlas.store import read_report, verify  # noqa: E402
from footprint_atlas.pair_evidence import EVENTS, compare  # noqa: E402
from variants.predictions import load  # noqa: E402


def check(condition, message):
    if not condition:
        raise ValueError(message)


def index(path, key="edit"):
    with (ROOT / path).open(encoding="utf-8", newline="") as stream:
        return {row[key]: row for row in csv.DictReader(stream)}


def check_pairs(path, record, inputs):
    """One independent integer matrix reduction, directly from both raw batches."""
    p, z = inputs[record["window"]]
    positions = [site["position"] for site in record["sites"] if site["pair_grid"]]
    keep = np.searchsorted(p, positions)
    x, y = [z[key][:, keep].astype(np.int32) for key in ("WT", record["version"])]
    n = len(positions)
    i, j = np.triu_indices(n, 1)
    table = np.loadtxt(
        path / record["counts"], delimiter=",", skiprows=1, dtype=np.int32, ndmin=2
    )
    check(table.shape == (len(i), 16), "Missing pairs")
    check(
        np.array_equal(table[:, :2], np.array(positions)[np.c_[i, j]]),
        "Coordinates changed",
    )
    for k, v in enumerate((x[64:], y[64:])):
        both = (v.T @ v)[i, j]
        single = v.sum(0)
        left = single[i] - both
        right = single[j] - both
        neither = len(v) - left - right - both
        check(
            np.array_equal(
                table[:, 2 + 4 * k : 6 + 4 * k],
                np.column_stack((neither, right, left, both)),
            ),
            "Pair table disagrees",
        )
    for h in range(3):

        def change(v):
            part = v[64 * h : 64 * (h + 1)]
            single = part.sum(0)
            return 2 * (part.T @ part)[i, j] - single[i] - single[j]

        check(
            np.array_equal(table[:, 10 + h], change(y) - change(x)),
            "Block difference changed",
        )
    check(int(table[:, 13].sum()) == record["pairs"]["large"], "Flag count")
    check(int(table[:, 14].sum()) == record["pairs"]["quiet"], "Quiet count")
    expected = int((table[:, 13:15] > 0).any(1).sum())
    graph = ET.parse(path / record["graph"]).getroot().find("{*}graph")
    nodes = {node.attrib["id"] for node in graph.findall("{*}node")}
    edges = graph.findall("{*}edge")
    check(
        all(e.attrib["source"] in nodes and e.attrib["target"] in nodes for e in edges),
        "Network endpoint",
    )
    states = record["map"]["groups"]
    links = {}
    examples = {
        r["metric"]: (r["left"], r["right"])
        for r in record["pairs"]["information"]
        if r["left"] is not None
    }
    found = set()
    repeated = {
        z["metric"]: z
        for z in record["pairs"]["repeat"]
        if z["outcome"] in ("repeated", "linked")
    }
    included = set()
    for e in edges:
        values = {k.attrib["key"]: k.text for k in e.findall("{*}data")}
        if values["relation"] == "repeated_example":
            name = values["pair_measure"]
            item = repeated[name]
            check(
                name not in included and item["outcome"] == values["repeat_status"],
                "Invalid repetition",
            )
            included.add(name)
            p1, p2 = item["left"], item["right"]
            check(
                e.get("source") == f"p{p1}" and e.get("target") == f"p{p2}",
                "Wrong check positions",
            )
            at = positions.index(p1), positions.index(p2)
            stages = []
            for block, key in enumerate(("pilot", "second", "third")):

                def at_pair(data):
                    h = data[block * 64 : (block + 1) * 64]
                    return [
                        *np.bincount(
                            h[:, at[0]] * 2 + h[:, at[1]], minlength=4
                        ).tolist(),
                        *([0] * 5),
                    ]

                bounds = compare(at_pair(x), at_pair(y))[EVENTS.index(name)]
                delta = float(bounds[2][0])
                check(
                    abs(delta - float(values[key + "_shift"])) < 1e-13
                    and delta * item["pilot_delta"] > 0
                    and abs(delta) + 1e-13 >= 0.10,
                    "Incorrect check shift",
                )
                stages.append(
                    next(
                        n for n, (a, b) in enumerate(bounds, 1) if 10 * max(a, -b) >= 1
                    )
                )
            check(
                stages[0] >= 2
                and (min(stages[1:]) >= 2) == (item["outcome"] == "linked"),
                "Incorrect link requirement",
            )
        if values["relation"] == "pair_example":
            metric = values["pair_measure"]
            lo, hi = examples[metric]
            check(
                metric not in found
                and e.get("source") == f"p{lo}"
                and e.get("target") == f"p{hi}",
                "Duplicate or misdirected pair example",
            )
            found.add(metric)
            if metric in ("within", "reverse"):
                check(
                    int(values["given_position"]) == (lo if metric == "within" else hi),
                    "Wrong conditioning group",
                )
            (row,) = table[(table[:, 0] == lo) & (table[:, 1] == hi)]
            stages = compare([*row[2:6], *([0] * 5)], [*row[6:10], *([0] * 5)])[
                EVENTS.index(metric)
            ]
            for interval, columns in zip(
                stages,
                (
                    ("sites_min", "sites_max"),
                    ("original_links_min", "original_links_max"),
                    ("minimum_change", "maximum_change"),
                ),
                strict=True,
            ):
                check(
                    interval is not None
                    and all(
                        float(values[name]) == float(v)
                        for name, v in zip(columns, interval, strict=True)
                    ),
                    "Different network evidence",
                )
            check(
                10 * min(map(abs, stages[2])) >= 1
                and stages[2][0] * stages[2][1] > 0
                and 10 * max(stages[0][0], -stages[0][1]) < 1,
                "Example does not need pairing",
            )
        if e.attrib["source"] in {"LL", "LH", "HL", "HH"}:
            check(values["relation"] == "within_group", "Unexpected site relation")
            links[e.attrib["source"], int(e.attrib["target"][1:])] = values
    check(found == examples.keys(), "Missing network explanation")
    check(included == repeated.keys(), "Missing network repetition")
    check(
        len(edges)
        == expected + 2 * len(states) + len(links) + len(found) + len(included),
        "Network edge count",
    )
    if not states:
        check(not links, "Unresolved groups cannot have profiles")
        return
    # Reconstruct memberships from raw draws and the whole-window list of edits.
    changes = np.array(record["window_changes"])
    center = (changes.min() + changes.max()) // 2
    used = np.flatnonzero(np.min(abs(p[:, None] - changes), axis=1) > 5)
    sites = p[used]
    left = (sites >= center - 192) & (sites < center)
    right = (sites >= center) & (sites < center + 192)
    outer = ~(left | right)
    check(
        sites.tolist() == [v["position"] for v in record["sites"] if v["group_grid"]],
        "Wrong group mask",
    )
    for state in states:
        name = state["state"]
        wt_alt = []
        for col, tag in (("wt", "WT"), ("alt", record["version"])):
            raw = z[tag][64:192, used]
            selected = ((raw[:, left].mean(1) >= 0.50) == (name[0] == "H")) & (
                (raw[:, right].mean(1) >= 0.50) == (name[1] == "H")
            )
            m = int(selected.sum())
            cnt = raw[selected].sum(0)
            actual = np.array(state[col]["profile"])
            check(
                np.array_equal(cnt, actual[:, 0])
                and (actual[:, 1] == m).all()
                and not actual[:, 2:].any(),
                "Group profile counts",
            )
            if m >= 5:
                wt_alt.append(cnt / m)
        if len(wt_alt) == 2:
            for pos, change in zip(
                sites[outer], (wt_alt[1] - wt_alt[0])[outer], strict=True
            ):
                attr = links.pop((name, int(pos)))
                for k in ("minimum_change", "maximum_change"):
                    check(
                        abs(float(attr[k]) - change) < 1e-12,
                        "Conditional network value changed",
                    )
    check(not links, "Unexpected group links")


def check_tracks(base, report, inputs):
    """Verify every footprint start using unsmoothed DNA-coordinate histograms."""
    import gzip
    from itertools import groupby

    with gzip.open(base / "placements.csv.gz", "rt") as f:
        reader = csv.reader(f)
        next(reader)
        groups = groupby(reader, key=lambda v: tuple(v[:4]))
        for r in report["records"]:
            positions = inputs[r["window"]][0]
            indicator = np.zeros(r["stop"] - r["start"], int)
            indicator[positions - r["start"]] = 1
            cumulative = np.r_[0, indicator.cumsum()]
            for c in r["coverage"]:
                width = c["width"]
                key, it = next(groups)
                check(
                    key == (r["edit"], r["source"], c["version"], str(width)),
                    "Wrong coverage block",
                )
                values = np.array([row[4:] for row in it], int)
                a, b, t, n, none, one, many = values.T
                reference = cumulative[width:] - cumulative[:-width]
                check(
                    a[0] == r["start"]
                    and b[-1] == r["stop"] - width + 1
                    and np.array_equal(a[1:], b[:-1])
                    and np.all(b > a),
                    "Overlapping or missing placement",
                )
                check(np.array_equal(reference, np.repeat(t, b - a)), "Target density")
                check(
                    (n == 128).all()
                    and (none == (t == 0) * 128).all()
                    and (one == (t == 1) * 128).all()
                    and (many == (t >= 2) * 128).all(),
                    "Wrong call opportunity",
                )
                check(int(none @ (b - a)) == c["unread"], "Coverage total changed")
        check(next(groups, None) is None, "Extra placement block")


def check_combined(base, report):
    graph = ET.parse(base / "groups.graphml").getroot().find("{*}graph")
    nodes = graph.findall("{*}node")
    ids = {node.attrib["id"] for node in nodes}
    check(len(ids) == len(nodes), "Repeated combined node")
    supported = {r["window"] for r in report["records"] if r["map"]["groups"]}
    check(len(ids) == 790 + 110 + 4 * len(supported), "Incorrect combined network size")
    edges = graph.findall("{*}edge")
    check(len(edges) == 4 * (719 + len(supported)), "Incorrect combined edge count")
    check(
        all(e.attrib["source"] in ids and e.attrib["target"] in ids for e in edges),
        "Combined edge source missing",
    )
    check(len(graph.findall("{*}data")) >= 1, "No network interpretation")


def check_local(record, inputs):
    p, calls = inputs[record["window"]]
    a = calls["WT"].astype(np.int16)
    b = calls[record["version"]].astype(np.int16)
    grid = np.min(abs(p[:, None] - np.array(record["changes"])), axis=1) > 5
    check(
        np.array_equal(
            p[grid], [s["position"] for s in record["sites"] if s["pair_grid"]]
        ),
        "Wrong pair mask",
    )
    initial = abs(a[:64].sum(0) - b[:64].sum(0))
    focus = p[grid][initial[grid].argmax()]
    d = abs(p - focus)
    context = record["context"]
    for key, mask in zip(
        context,
        [d == 0, (d >= 1) & (d <= 15), (d > 15) & (d <= 64), d > 64],
        strict=True,
    ):
        keep = grid & mask
        check(
            key["focus"] == focus and key["sites"] == int(keep.sum()),
            "Incorrect context",
        )
        if keep.any():
            delta = float((b[64:, keep] - a[64:, keep]).mean())
            check(
                math.isclose(delta, key["low"], abs_tol=1e-12)
                and math.isclose(delta, key["high"], abs_tol=1e-12),
                "Wrong local direction",
            )
        else:
            check(key["low"] is None and key["high"] is None, "Empty neighborhood")
    if record["map"]["groups"]:
        cols = [s["group_grid"] and s["zone"] == "outside" for s in record["sites"]]
        mean = (b[64:, cols] - a[64:, cols]).mean()
        parts = record["map"]["breakdown"]
        check(
            abs(parts["total"] - mean) < 1e-12
            and abs(parts["within"] + parts["remainder"] - mean) < 1e-12,
            "Wrong within-group sign",
        )


def check_reference(path, report):
    """Recount original joint calls on every pair, including excluded sites."""
    import gzip
    from footprint_atlas import data

    observations = index("reference/results/selection.csv", "window")
    assignments = [
        q for q in cards("reference/results/windows.csv") if q["setting"] == "default"
    ]
    expected = {q["window"]: q for q in assignments}
    bridges = index("reference/results/spanning.csv")
    separated = {
        (q["edit"], q["scope"]): q for q in cards("reference/results/flanks.csv")
    }
    scores = index(path / "scores.csv")
    ranges = {
        (q["window"], int(q["width"])): q
        for q in cards("reference/results/observability.csv")
    }
    origins = report["originals"]
    check(origins.keys() == expected.keys(), "Missing original")
    count = 0
    for w in data.files("archive"):
        orig = origins[w.name]
        p = w.positions["WT"]
        x = w.measured["WT"]
        check(
            orig["sites"]
            == np.column_stack((p, (x == 1).sum(0), (x >= 0).sum(0))).tolist(),
            "Original position counts",
        )
        t = orig["assignment"]
        if t["status"] == "complete":
            check(
                t["resolved"] == int(expected[w.name]["resolved"])
                and t["selection"]["bracketed"]["rows"]
                == int(observations[w.name]["bracketed_rows"]),
                "Original group assignments",
            )
        for cov in orig["coverage"]:
            row = ranges[w.name, cov["width"]]
            check(
                all(
                    cov[k] == int(row[k])
                    for k in ("zero", "one", "unread", "single", "several", "rows")
                ),
                "Original coverage",
            )
        with gzip.open(path / orig["counts"], "rt") as f:
            values = np.loadtxt(f, skiprows=1, delimiter=",", dtype=int, ndmin=2)
        i, j = np.triu_indices(len(p), 1)
        check(
            np.array_equal(values[:, :2], np.column_stack((p[i], p[j]))),
            "Original pair positions",
        )
        # Direct simultaneous observation of the two endpoints on the same row.
        for a, b in ((0, 0), (0, 1), (1, 0), (1, 1)):
            actual = ((x[:, i] == a) & (x[:, j] == b)).sum(0)
            check(
                np.array_equal(values[:, 2 + 2 * a + b], actual), "Original pair cells"
            )
        count += len(values)
    for r in report["records"]:
        k = r["edit"]
        avail = r.get("stress", {})
        check((k in bridges) == bool(avail), "Unsupported stress row")
        for scope, tag, bound in (
            ("complete", "group", r["map"].get("distance")),
            ("all", "mask", avail.get("all")),
            ("bracketed", "bracketed", avail.get("bracketed")),
        ):
            ref = separated.pop((k, scope), None)
            check(bool(bound) == bool(ref), "Mismatched flank eligibility")
            for field, column in (
                ("left", "left_min"),
                ("right", "right_min"),
                ("gain", "pairing_gain"),
            ):
                value = scores[k][tag + "_" + column]
                if ref:
                    calculated = int(ref[field]) / int(ref["units"])
                    check(
                        calculated == bound["flanks"][field] == float(value),
                        "Incorrect separate flank baseline",
                    )
                else:
                    check(value == "", "Missing comparison became zero")
            decision = scores[k][tag + "_pairing_crosses_10"]
            if ref:
                check(
                    decision == ref["crosses_10"] == str(bound["flanks"]["crosses"]),
                    "Incorrect pairing decision",
                )
            else:
                check(decision == "", "Decision on unavailable groups")
        if avail:
            old = bridges[k]
            check(
                ("bracketed" in avail) == (old["status"] == "available"),
                "Subset eligibility",
            )
            check(
                abs(float(old["complete"]) - r["map"]["distance"]["low"]) < 1e-10,
                "Different complete distance",
            )
            for part, s in avail.items():
                for side in ("low", "high"):
                    check(
                        abs(float(old[part + "_" + side]) - s[side]) < 1e-10,
                        "Different masked bounds",
                    )
    check(not separated, "Unaccounted flank comparisons")
    print(
        f"Verified {count:,} original mouse pair tables across {len(origins)} windows and both mask scenarios."
    )


def cards(path):
    with (ROOT / path).open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def check_selected(path, records):
    """Match the separate exact recheck, including unsuccessful reports."""
    with gzip.open(ROOT / "recheck/results/edits.csv.gz", "rt", newline="") as stream:
        ledger = {
            (q["edit"], q["metric"], q["selection"]): q
            for q in csv.DictReader(stream)
            if q["minimum"] == "5"
        }
    with (path / "pair_repeat.csv").open(newline="") as stream:
        outputs = list(csv.DictReader(stream))
    export = {(q["edit"], q["metric"]): q for q in outputs}
    check(len(export) == len(outputs) == 3160, "Missing fixed pairs")
    for z in records:
        edit = z["edit"]
        for m in z["pairs"]["information"]:
            a = ledger[edit, m["metric"], "pooled"]
            check(
                m["original"] + m["both"] == int(a["candidates"])
                and str(m["left"] or "") == a["left"]
                and str(m["right"] or "") == a["right"],
                "Pooled pair changed",
            )
        for m in z["pairs"]["repeat"]:
            a = ledger[edit, m["metric"], "pilot"]
            x = export.pop((edit, m["metric"]))
            for k, v in m.items():
                check(x[k] == ("" if v is None else str(v)), "Export differs")
                expected = f"{v:.10f}" if isinstance(v, float) else x[k]
                check(expected == a[k], "Pilot check changed")
    check(not export, "Unexpected fixed pairs")
    print(
        "All pilot choices, outcomes and pooled examples agree with the separate study."
    )


def audit(path, full=False):
    verify(path)
    report = read_report(path)
    previous = index("variants/results/default/edits.csv", "region")
    flags = index("hidden/results/gates.csv")
    quiet = index("hidden/networks/edits.csv")
    with (ROOT / "variants/results/default/patterns.csv").open(newline="") as f:
        groups = {(row["region"], row["state"]): row for row in csv.DictReader(f)}
    inputs = load()
    check_selected(path, report["records"])
    supported = links = hits = total = 0
    check(
        len(report["records"]) == 790
        and set(previous) == {r["edit"] for r in report["records"]},
        "Incomplete archive",
    )
    short = {r["edit"] for r in report["decisions"] if r["decision"] == "priority"}
    for r in report["records"]:
        key = r["edit"]
        s = r["pairs"]
        h = r["map"]
        check(
            int(flags[key]["pairs_10"]) == s["large"],
            "Different count of repeated links",
        )
        check(int(quiet[key]["links"]) == s["quiet"], "Different quiet endpoint result")
        check(
            (previous[key]["status"] == "usable") == bool(h["groups"]),
            "Different group eligibility",
        )
        hits += bool(s["large"])
        check(not s["large"] or key in short, "Lost a later flag")
        links += s["quiet"]
        total += s["pairs"]
        supported += bool(h["groups"])
        for state in h["groups"]:
            old = groups[key, state["state"]]
            for version, col in (("wt", "ref"), ("alt", "alt")):
                values = state[version]
                check(
                    int(old[col]) == values["definite"] == values["possible"],
                    "Group totals",
                )
                for field, metric in (
                    ("outside_low", "outer_"),
                    ("outside_high", "outer_"),
                    ("sd", "sd_"),
                ):
                    x = old[metric + col]
                    got = values[field]
                    check(
                        (not x and got is None)
                        or (x and math.isclose(float(x), got, abs_tol=1e-11)),
                        "Within-group mismatch",
                    )
        if full:
            check_pairs(path, r, inputs)
            check_local(r, inputs)
    check(
        (len(short), supported, links, hits, total) == (287, 719, 6, 118, 2766818),
        "Wrong summary",
    )
    print(
        f"Verified 790 edits, {supported} group maps, {total:,} pair comparisons and {hits} later flags."
    )
    if full:
        from scripts.profile_counts import verify as verify_profiles

        total_profiles = verify_profiles(path, report["records"])
        print(
            f"Recounted {total_profiles:,} within-group positions directly from packed calls."
        )
        check_reference(path, report)
        check_combined(path, report)
        check_tracks(path, report, inputs)
        if report.get("check_annotations"):
            from example import check_full

            check_full(report)
        print(
            "Every pair table, footprint placement, context, within-group profile and graph checked."
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    if args.directory:
        audit(args.directory, args.full)
    else:
        import tempfile
        from footprint_atlas.cli import main

        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "archive"
            main(["run", "--archive", "--sensitivity", "--out", str(out)])
            audit(out, args.full)
