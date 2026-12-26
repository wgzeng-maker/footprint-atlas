"""Terminal and file outputs for association checks on measured tables."""

from fractions import Fraction
from pathlib import Path
from collections import Counter
from xml.etree import ElementTree as ET
import csv
import gzip
import json
import re

from . import coupling, store


def add(commands):
    p = commands.add_parser(
        "coupling",
        allow_abbrev=False,
        help="Check whether two marks changed their association on measured reads.",
        description="Exact conditional checks with arbitrary missing calls. Assumes independent reads within each comparison. No simulated predictions.",
    )
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--table",
        type=Path,
        help="CSV of measured paired counts, one row per edit, sample and position pair",
    )
    source.add_argument(
        "--reports",
        nargs="+",
        type=Path,
        help="One measured run directory per replicate, with matching edit and position IDs",
    )
    p.add_argument(
        "--error-rate",
        default="0",
        help="Fraction of rows in each version allowed to be wrong, e.g. 0.01",
    )
    p.add_argument(
        "--family-size",
        type=int,
        help="At least the number of edit and pair comparisons supplied",
    )
    p.add_argument("--edit", help="Limit the terminal listing after scoring")
    p.add_argument(
        "--pair",
        nargs=2,
        type=int,
        metavar=("LEFT", "RIGHT"),
        help="Inspect the counts for one pair with --edit",
    )
    p.add_argument(
        "--out",
        type=Path,
        help="Create a checked directory with tables, a network and an offline viewer",
    )
    p.add_argument("--json", action="store_true", help="Print the full panel as JSON")


def graph(doc):
    """Individual changes have separate positions. Edges are undirected tests."""
    root = ET.Element("graphml", xmlns="http://graphml.graphdrawing.org/xmlns")
    for scope, fields in [
        ("graph", [("family", "long"), ("assumption", "string"), ("rate", "string")]),
        ("node", [("edit", "string"), ("position", "long")]),
        (
            "edge",
            [
                ("status", "string"),
                ("sign", "int"),
                ("p_adjusted", "string"),
                ("break_rate", "string"),
                ("weakest", "string"),
            ],
        ),
    ]:
        for name, kind in fields:
            ET.SubElement(
                root,
                "key",
                {"id": name, "for": scope, "attr.name": name, "attr.type": kind},
            )

    def meta(item, values):
        for k, v in values.items():
            if v is not None:
                ET.SubElement(item, "data", key=k).text = str(v)

    g = ET.SubElement(root, "graph", id="links", edgedefault="undirected")
    meta(g, {k: doc[k] for k in ("family", "assumption", "rate")})
    nodes = {}
    for r in doc["rows"]:
        for pos in (r["left"], r["right"]):
            key = r["edit"], pos
            if key not in nodes:
                nodes[key] = f"n{len(nodes)}"
                node = ET.SubElement(g, "node", id=nodes[key])
                meta(node, dict(edit=r["edit"], position=pos))
    for r in doc["rows"]:
        e = ET.SubElement(
            g,
            "edge",
            source=nodes[r["edit"], r["left"]],
            target=nodes[r["edit"], r["right"]],
        )
        meta(
            e,
            {
                k: r[k]
                for k in ("status", "sign", "p_adjusted", "break_rate", "weakest")
            },
        )
    ET.indent(root)
    return ET.tostring(root, encoding="unicode", xml_declaration=True) + "\n"


def without(r, *omit):
    return {k: v for k, v in r.items() if k not in omit}


def save(base, doc):
    from .web import render

    with store.transaction(base) as stage:
        body = store.encode(doc)
        with store.text_output(stage / "coupling.json.gz") as f:
            f.write(body + "\n")
        store.save_rows(
            stage / "links.csv", [without(r, "samples") for r in doc["rows"]]
        )
        details = []
        for r in doc["rows"]:
            for row in r["samples"]:
                values = {
                    k: "|".join(map(str, v)) if isinstance(v, (list, tuple)) else v
                    for k, v in row.items()
                }
                details.append(
                    dict(edit=r["edit"], left=r["left"], right=r["right"], **values)
                )
        store.save_rows(stage / "samples.csv.gz", details)
        store.save_rows(stage / "omitted.csv", doc["omitted"])
        (stage / "network.graphml").write_text(graph(doc), encoding="utf-8")
        (stage / "index.html").write_text(render(body, "coupling"), encoding="utf-8")


def show_one(r):
    print(f"{r['edit']}   {r['left']} / {r['right']}   {r['status']}")
    print(
        "Sample             Both read      Left      Right     Both   R given L  Log OR"
    )
    for v in r["samples"]:
        if v["status"] != "recorded":
            print(f"{v['sample']:<17}  {v['status']}")
            continue

        def pp(k):
            return f"{100 * v[k]:+8.2f}" if v[k] is not None else "      --"

        print(
            f"{v['sample']:<16} {v['wt_n']:>5}/{v['alt_n']:<5} {pp('left_shift')} {pp('right_shift')} {pp('joint')} {pp('within')}  {v['log_odds']:+6.2f}"
        )
    print("Counts are original / alternative. Changes use jointly readable rows.")
    print("Site and group changes are in points. Log OR uses a half count per cell.")
    if r["p_adjusted"]:
        print(f"Adjusted p allowing gaps and errors   {r['p_adjusted']}")
    if r["break_rate"]:
        print(
            f"First failing error allowance   {float(Fraction(r['break_rate'])):.3%} in {r['weakest']}"
        )
    print("Order   00 01 10 11 0x 1x x0 x1 xx    x means missing")
    for z in r["samples"]:
        if "wt" in z:
            print(z["sample"], "  original", *z["wt"])
            print(z["sample"], "  alternative", *z["alt"])


def display(doc, edit=None, pair=None):
    if pair is not None and edit is None:
        raise ValueError("Choose an edit to inspect one pair")
    omit = [q for q in doc["omitted"] if not edit or q["edit"] == edit]
    rows = [
        r
        for r in doc["rows"]
        if (not edit or r["edit"] == edit)
        and (pair is None or sorted(pair) == [r["left"], r["right"]])
    ]
    if not rows and (not omit or pair is not None):
        raise ValueError("No matching measured pair or edit")
    n = Counter(r["status"] for r in rows)
    print(
        f"ASSOCIATION   {len(doc['labels'])} samples   {len(rows)} comparisons shown   family {doc['family']}"
    )
    print(
        f"All missing calls allowed plus errors in {float(Fraction(doc['rate'])):.3%} of rows per version."
    )
    print(
        f"{n['passed']} passed    {n['inconclusive']} inconclusive    {n['unresolved']} unresolved"
    )
    if omit:
        print(f"{len(omit)} edit/sample entries have no pair ledger.")
        for v in omit[:20]:
            print(f"{v['edit']}  {v['sample']}  {v['reason']}")
    if len(rows) == 1:
        show_one(rows[0])
    else:
        picked = [r for r in rows if r["status"] == "passed" or edit]
        for r in picked[:20]:
            status = {1: "ratio rose", -1: "ratio fell"}.get(r["sign"], r["status"])
            print(
                f"{r['edit']:<18} {r['left']:>5} / {r['right']:<5} {status:<13} {r['p_adjusted'] or '--'}"
            )
        if len(picked) > 20:
            print(f"Showing 20 of {len(picked)}. See --json for every result.")
    print(doc["assumption"])
    print(
        "This checks a change in the odds ratio. It cannot identify a protein or a transition."
    )


def read(base):
    store.verify(base)
    with gzip.open(base / "coupling.json.gz", "rt", encoding="utf-8") as f:
        doc = json.load(f)
    if doc.get("format") != store.FORMAT or doc.get("kind") != "coupling":
        raise ValueError("Unexpected association report")
    return doc


def run(args):
    try:
        if len(args.error_rate) > 50 or not re.fullmatch(
            r"(?:\d+(?:\.\d*)?|\.\d+|\d+/\d+)", args.error_rate
        ):
            raise ValueError()
        rate = Fraction(args.error_rate)
    except (ValueError, ZeroDivisionError):
        raise ValueError("Supply an error fraction such as 0.01") from None
    if args.json and (args.pair or args.edit):
        raise ValueError("JSON returns all pairs. Omit the terminal filters.")
    try:
        src = (
            coupling.table(args.table) if args.table else coupling.reports(args.reports)
        )
    except csv.Error as e:
        raise ValueError("Invalid CSV") from e
    doc = coupling.run(src, rate, args.family_size)
    if not args.json:
        display(doc, args.edit, args.pair)
    if args.out:
        save(args.out, doc)
    if args.json:
        print(store.encode(doc))
