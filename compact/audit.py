"""Verify the embedded map against individual saved calls with integer bitsets."""

import argparse
import base64
from itertools import combinations
from math import comb
from xml.etree import ElementTree as ET
import zlib

from footprint_atlas import compact, compact_report, store, web
from triage.direct import agree, counts, extras
from triage.flags import coordinates, data, require, unpack, OUT as TRIAGE
from .study import OUT
from .terminal import PATH, read


def verify_frame(frame, rows, zeros, ones):
    """Count all overlaps by bit intersection, without using the matrix exporter."""
    missing = [
        rows - a.bit_count() - b.bit_count() for a, b in zip(zeros, ones, strict=True)
    ]
    require(
        frame["missing"] == missing and frame["ones"] == [x.bit_count() for x in ones],
        "Site counts differ",
    )
    m = frame["width"]
    require(
        frame["n"] == rows and (1 if rows < 256 else 2) == m, "Depth or width differs"
    )
    if any(missing):
        raw = b"".join(
            (x & y).bit_count().to_bytes(m, "little")
            for a, b in combinations(zip(zeros, ones, strict=True), 2)
            for x in a
            for y in b
        )
    else:
        raw = (
            bytes((a & b).bit_count() for a, b in combinations(ones, 2))
            if m == 1
            else b"".join(
                (a & b).bit_count().to_bytes(m, "little")
                for a, b in combinations(ones, 2)
            )
        )
    require(
        zlib.decompress(base64.b64decode(frame["cells"], validate=True)) == raw,
        "Pair cells differ",
    )


def original(w, source):
    require(w["sites"] == list(map(int, source["sites"].split("|"))), "Original grid")
    m = len(w["sites"])
    raw = bytes.fromhex(source["calls"])
    bits = [
        [int.from_bytes(bytes(x == v for x in raw[j::m]), "little") for j in range(m)]
        for v in (1, 2)
    ]
    require(w["measured"] == int(source["rows"]), "Original depth")
    verify_frame(w["observed"], w["measured"], *bits)
    observed = [x | y for x, y in zip(*bits, strict=True)]
    lft, rgt = observed.copy(), observed.copy()
    for i in range(1, m):
        lft[i] |= lft[i - 1]
        rgt[-i - 1] |= rgt[-i]
    require(
        w["spans"]
        == [
            [(left & right).bit_count() for right in rgt[j + 1 :]]
            for j, left in enumerate(lft)
        ],
        "Span differs",
    )


def model(block, source):
    for f, offset in zip(block["blocks"], (64, 128), strict=True):
        mask = (1 << 64) - 1
        xs = [(source[p] >> offset) & mask for p in block["sites"]]
        verify_frame(f, 64, [mask ^ x for x in xs], xs)


def verify_halves(frames, sites, source, n):
    require(n % 2 == 0 and len(frames) == 2, "Incomplete halves")
    h = n // 2
    mask = (1 << h) - 1
    for f, offset in zip(frames, (0, h), strict=True):
        xs = [(source[p] >> offset) & mask for p in sites]
        verify_frame(f, h, [mask ^ x for x in xs], xs)


def later(pool, w, t, i, j):
    if (w, "WT") not in pool or (w, t) not in pool:
        return []
    n = min(pool[w, z][0] for z in ("WT", t))
    h = n // 2
    a, b = (pool[w, z][1] for z in ("WT", t))
    return [
        [
            *counts(a, i, j, 0, n),
            *counts(b, i, j, 0, n),
            *(agree(b, i, j, k, h) - agree(a, i, j, k, h) for k in (0, h)),
        ]
    ]


def verify(doc):
    require(
        (doc["size"], doc["points"], doc["guard"], doc["skip"]) == (64, 10, 5, 64),
        "Wrong primary settings",
    )
    raw = unpack()
    pool = extras(raw)
    refs = {
        r["window"]: r for r in data(OUT.parents[1] / "footprint_atlas/mouse.csv.gz")
    }
    verdicts = {r["edit"]: r for r in data(TRIAGE / "flags.csv.gz")}
    shortcuts = {
        (r["edit"], int(r["sign"])): [
            int(r[k]) for k in ("full_i", "full_j", "sign", "full", "chosen")
        ]
        for r in data(OUT / "readable_pairs.csv")
        if int(r["full"]) > int(r["chosen"])
    }
    require(len(shortcuts) == 60, "Expected 60 better-covered pairs")
    pairs = {
        (r["edit"], int(r["left"]), int(r["right"])): (int(r["b"]), int(r["c"]))
        for r in data(TRIAGE / "pairs.csv.gz")
    }
    windows = {
        r["window"]: r
        for r in data(OUT / "windows.csv")
        if r["signed"] == "1" and r["cutoff"] == "10"
    }
    tally = [0] * 5
    misses = set()
    lists = {}
    for row in data(OUT / "nominees.csv"):
        if row["method"] in ("display", "totals"):
            lists.setdefault((row["window"], row["method"]), []).append(
                [int(row["left"]), int(row["right"])]
            )
    comparisons = {
        (r["edit"], r["method"], int(r["left"]), int(r["right"])): r
        for r in data(OUT / "list_extras.csv.gz")
        if r["method"] in ("display", "totals")
    }
    more_count = 0
    for w in doc["windows"]:
        k = w["name"]
        q = windows.pop(k)
        z = compact.totals(w)
        require(w["exact"] and not z["unresolved_pairs"], "Unexpected status")
        for col, other in (
            ("links", "incidences"),
            ("targets", "targets"),
            ("flagged", "edits"),
            ("readouts", "readouts"),
            ("required", "required"),
            ("shown", "minimum"),
        ):
            require(z[col] == int(q[other]), k + " " + col)
        require(
            z["shown"] + z["extra_options"] == int(q["possible"]),
            k + " possible readouts",
        )
        original(w, refs.pop(k))
        for method, key in (("display", "selected"), ("totals", "by_sites")):
            require(w[key] == lists.pop((k, method), []), k + " " + method + " list")
        halves = set()
        ones = [raw[k]["WT"][p] & ((1 << 64) - 1) for p in w["sites"]]
        verify_frame(w["prefix"], 64, [(1 << 64) - 1 - x for x in ones], ones)
        model(w, raw[k]["WT"])
        for r in w["edits"]:
            edit = r["edit"]
            tag = r["version"]
            v = verdicts.pop(edit)
            for tip in r.get("readable", ()):
                require(
                    tip == shortcuts.pop((edit, tip[2])), edit + " coverage shortcut"
                )
            require(
                r["sites"] == coordinates(raw[k], tag)
                and r["pairs"] == comb(len(r["sites"]), 2) == int(v["pairs"]),
                edit + " pairs",
            )
            require(
                r["status"] == ("flag" if int(v["pair10"]) else "below"),
                edit + " status",
            )
            model(r, raw[k][tag])
            if (k, tag) in pool and (k, "WT") in pool:
                n = min(pool[k, z][0] for z in (tag, "WT"))
                more_count += 1
                verify_halves(r["extra"], r["sites"], pool[k, tag][1], n)
                if n not in halves:
                    verify_halves(
                        w["extra"][str(n // 2)], w["sites"], pool[k, "WT"][1], n
                    )
                    halves.add(n)
                for item in compact.comparison(w, r, 10):
                    key = (edit, item["method"], item["left"], item["right"])
                    v = comparisons.pop(key)
                    require(
                        int(v["n"]) == 2 * item["size"] and item["source"] == "extra",
                        "Comparison depth",
                    )
                    require(
                        (v["eligible"] == "1") == (item["outcome"] != "excluded"),
                        "Comparison exclusions",
                    )
                    if v["eligible"] == "1":
                        for h in ("1", "2"):
                            require(
                                int(v["half" + h])
                                == item["low" + h]
                                == item["high" + h],
                                edit + " half",
                            )
                        require(
                            (v["both"] == "1")
                            == (item["outcome"] in ("increase", "decrease")),
                            "List threshold",
                        )
            else:
                require("extra" not in r, "Unexpected extra predictions")
            tally[0] += r["pairs"]
            seen = set()
            off = set()
            for i, j, sign, *more in r["links"]:
                b, c = pairs.pop((edit, i, j))
                require(sign * b >= 7 and sign * c >= 7, edit + " cutoff")
                stages, _ = compact.read(w, r, [i, j])
                for batch, d in zip(stages, (b, c), strict=True):
                    x, y = batch
                    require(y[0] + y[3] - x[0] - x[3] == d, edit + " agreement")
                require(more == later(pool, k, tag, i, j), edit + " extra rows")
                shown = [i, j] in w["selected"]
                if shown:
                    seen.add(sign)
                if more and 10 * sign * sum(more[0][-2:]) >= sum(more[0][:4]):
                    if shown:
                        tally[4] += 1
                    else:
                        off.add(sign)
                tally[1] += 1
                tally[2] += int(shown)
                tally[3] += int(bool(more) and shown)
            require(seen == {z[2] for z in r["links"]}, edit + " missing direction")
            outside = {q[2] for q in compact.outside(w, r, 10)}
            supported = {
                link[2]
                for link in r["links"]
                if link[:2] in w["selected"] and compact.later(link, 10)
            }
            require(outside == off - supported, edit + " hidden signs")
            misses.update((edit, s) for s in outside)
        require(
            set(w.get("extra", {})) == {str(n // 2) for n in halves},
            "Unexpected additional batches",
        )
    require(
        more_count == 101 and not comparisons and not lists,
        "Missing predictions or list comparisons",
    )
    require(
        not any((pairs, verdicts, windows, refs, shortcuts)), "Rows missing from map"
    )
    require(
        tally == [2610262, 13357, 214, 122, 67] and len(misses) == 14,
        "Unexpected archive counts",
    )
    print(
        f"{tally[0]:,} comparisons, all count arrays and {tally[1]:,} links agree. {len(misses)} directions have extra support only off display."
    )


def ledger(doc):
    results = {
        (v["edit"], int(v["left"]), int(v["right"]), v["stage"]): v
        for v in data(OUT / "info_links.csv.gz")
    }
    shown = {
        (v["edit"], int(v["left"]), int(v["right"])): v
        for v in data(OUT / "selected.csv.gz")
        if v["signed"] == "1" and v["cutoff"] == "10"
    }
    for r in compact_report.ledgers(doc):
        key = (r["edit"], r["left"], r["right"])
        if r["shown"]:
            item = shown.pop(key)
            require(
                int(item["both"]) == r["original_both"]
                and int(item["original"]) == r["original_total"]
                and int(item["required"]) == int(r["status"] == "required"),
                "Original coverage or tie changed",
            )
        for stage, need in (
            ("checks", r["need"]),
            ("extra", r.get("extra_need", "none")),
        ):
            item = results.pop((*key, stage), None)
            if need == "none":
                require(item is None, "Extra classification")
            else:
                require(
                    item["threshold"] == need
                    and int(item["shown"]) == r["shown"]
                    and int(item["sign"]) == r["direction"],
                    "Information comparison",
                )
    require(not results and not shown, "Missing ledger rows")
    print(
        "Every agreement range classification and selected link matches the saved analysis."
    )
    records = {
        (r["edit"], r["method"], r["stage"], r["version"]): r
        for r in data(OUT / "side_counts.csv.gz")
    }
    measures = {(r["edit"], r["method"]): r for r in data(OUT / "side_originals.csv")}
    for z in compact_report.trios(doc):
        ix = (z["edit"], z["method"])
        v = records.pop((*ix, z["stage"].replace(" ", ""), z["version"]))
        for source, target in (
            ("all", "equal"),
            ("left", "left_only"),
            ("right", "right_only"),
            ("neither", "neither"),
            ("lead", "lead"),
            ("share", "left_share"),
            ("under_product", "independent_lead"),
        ):
            require(
                v[source] == ("" if z[target] is None else str(z[target])),
                "Trio ledger",
            )
        if z["stage"] == "First" and z["version"] == "original":
            obs = measures.pop(ix)
            require(
                int(obs["complete"]) == z["complete"]
                and int(obs["match_left"]) == z["matches_left"]
                and int(obs["match_right"]) == z["matches_right"],
                "Trio measurement",
            )
    require(not records and not measures, "Missing trio ledger records")
    print("Trio counts, original availability and independent estimates agree.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--rebuild",
        action="store_true",
        help="Also regenerate the entire map with NumPy",
    )
    args = p.parse_args()
    doc = read()
    require(
        PATH.read_text(encoding="utf-8") == web.render(store.encode(doc), "compact"),
        "HTML differs",
    )
    graph = PATH.with_suffix(".graphml").read_text(encoding="utf-8")
    require(graph == compact_report.graph(doc), "Graph export differs")
    parsed = ET.fromstring(graph)
    require(
        len(parsed.findall(".//{*}edge")) == 214
        and len(parsed.findall(".//{*}node")) == 820,
        "Graph size differs",
    )
    if args.rebuild:
        from footprint_atlas import data as files, compact_scan

        other = compact_scan.screen(files.checked(files.files("archive"), "predicted"))
        require(doc == other, "Rebuild differs")
        print(
            "Rebuilt all 110 maps, including invisible comparisons and original observations."
        )
    else:
        verify(doc)
        ledger(doc)


if __name__ == "__main__":
    main()
