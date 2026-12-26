"""Write a reviewable association network and a lossless ledger of integer products."""

from contextlib import nullcontext
import csv
from dataclasses import asdict
import gzip
import json
import re

import numpy as np
from . import __version__, association as a, data, effects, network, store
from .core import check
from .association_view import display

LABEL = "footprint-atlas/association/1"
FILE = "association.json.gz"


def pair(ledger, coords):
    left, right = sorted(coords)
    match = (ledger[:, 0] == left) & (ledger[:, 1] == right)
    check(
        match.sum() == 1,
        "No such pair on the retained grid. Check guard, shared sites and coordinates.",
    )
    return a.detail(ledger[np.flatnonzero(match)[0]])


def write_graph(path, record, sites, ledger, full):
    meaning = "Predicted changes of association. Rank uses the first 64 predictions. No time direction or binding call."
    with store.text_output(path) as f:
        f.write(
            '<?xml version="1.0" encoding="UTF-8"?>\n<graphml xmlns="http://graphml.graphdrawing.org/xmlns">\n'
        )
        attributes = {
            "graph": dict(
                edit="string",
                meaning="string",
                comparison="string",
                tested="long",
                original_rows="long",
                alternative_rows="long",
            ),
            "node": dict(
                label="string",
                position="long",
                status="string",
                observed="long",
                original_protected="long",
                **{
                    k: "long"
                    for k in sites[0]
                    if k.endswith(("_called", "_protected"))
                    and k != "original_protected"
                }
                if sites
                else {},
            ),
            "edge": dict(
                rank="long",
                pilot="double",
                second="double",
                third="double",
                later="double",
                direction="string",
                pilot_status="string",
                second_status="string",
                third_status="string",
                original_total="long",
                original_called="long",
                original_status="string",
                original_fraction="double",
                low="double",
                high="double",
                guaranteed="boolean",
            ),
        }
        for scope, decls in attributes.items():
            for k, t in decls.items():
                f.write(
                    f'<key id="{k}" for="{scope}" attr.name="{k}" attr.type="{t}"/>\n'
                )
        f.write('<graph id="association" edgedefault="undirected">\n')
        f.write(
            network.entries(
                dict(
                    edit=record["edit"],
                    meaning=meaning,
                    comparison=record["comparison"],
                    tested=record["pairs"],
                    original_rows=record["original_rows"],
                    alternative_rows=record["alternative_rows"],
                )
            )
            + "\n"
        )
        for node in sites:
            f.write(
                '<node id="p'
                + str(node["position"])
                + '">'
                + network.entries(dict(label=str(node["position"]), **node))
                + "</node>\n"
            )
        probes = map(a.detail, ledger) if full else record["probes"]
        for e in probes:
            fields = {
                k: v for k, v in e.items() if k not in ("left", "right", "observed")
            }
            fields["original_fraction"] = e["observed"]
            f.write(
                '<edge source="p'
                + str(e["left"])
                + '" target="p'
                + str(e["right"])
                + '">'
                + network.entries(fields)
                + "</edge>\n"
            )
        f.write("</graph>\n</graphml>\n")


def dump(stage, record, nodes, ledger, full):
    key = record["edit"]
    with store.text_output(stage / "pairs" / (key + ".csv.gz")) as f:
        f.write(",".join(a.FIELDS) + "\n")
        np.savetxt(f, ledger, fmt="%d", delimiter=",")
    write_graph(stage / "networks" / (key + ".graphml"), record, nodes, ledger, full)


def document(records, options, all_links):
    return dict(
        format=LABEL,
        version=__version__,
        options=asdict(options),
        all_links=all_links,
        records=records,
        ordered_draws=dict(
            pilot=[1, 64], second=[65, 128], third=[129, 192], block=effects.BLOCK
        ),
        integer_scales=dict(section=effects.DENOMINATOR, validation=a.SCALE),
        notes=[
            "The predictions must be exchangeable across independent blocks of 16 in corresponding order.",
            "Only original measurements are summarized, where present. Edited measurements are outside this prediction check.",
            "The three sections index model draws. The network contains no biological time or causal edges.",
            "An absent measurement or unsupported comparison cannot show absence of binding.",
            "Each graph is a pilot shortlist unless all_links is true. Each integer ledger contains all retained site pairs.",
            "Negative estimates of squared signal can occur with finite samples.",
        ],
    )


def save(stage, doc, sites):
    rows = doc["records"]
    store.save_rows(
        stage / "changes.csv",
        [{k: v for k, v in r.items() if k != "probes"} for r in rows],
    )
    store.save_rows(stage / "sites.csv", sites)
    store.save_rows(
        stage / "links.csv",
        [dict(edit=r["edit"], **p) for r in rows for p in r["probes"]],
    )
    with store.text_output(stage / FILE) as f:
        f.write(store.encode(doc) + "\n")


def show(base, edit=None, window=None, coords=None):
    store.verify(base)
    with gzip.open(base / FILE, "rt", encoding="utf8") as f:
        doc = json.load(f)
    check(doc.get("format") == LABEL, "Wrong association report")
    picked = None
    if coords:
        check(
            edit and any(r["edit"] == edit for r in doc["records"]),
            "Use a single edit in this report with --pair",
        )
        left, right = sorted(coords)
        check(
            re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.+-]*", edit) is not None,
            "Missing edit ledger",
        )
        with gzip.open(
            base / "pairs" / (edit + ".csv.gz"), "rt", encoding="ascii"
        ) as f:
            rows = csv.reader(f)
            check(tuple(next(rows, ())) == a.FIELDS, "Unexpected ledger fields")
            for row in rows:
                if row[:2] == [str(left), str(right)]:
                    picked = a.detail(np.array(row, dtype=np.int64))
                    break
        check(picked is not None, "Pair missing from retained grid")
    display(doc, edit, picked, window)


def run(args):
    check(not args.pair or args.edit, "Use --edit with --pair")
    check(not args.all_links or args.out, "--all-links requires --out")
    source = (
        "archive"
        if args.archive
        else "demo"
        if args.demo
        else "native"
        if args.input.suffix.lower() in (".h5", ".hdf5")
        else "json"
    )
    check(not args.map or source == "native", "--map requires a native HDF5 input")
    blocks = data.checked(data.files(source, args.input, args.map), "predicted")
    opt = a.Options(args.guard, args.separation, args.links, args.common, args.shared)
    with store.transaction(args.out) if args.out else nullcontext() as stage:
        if stage:
            for folder in ("networks", "pairs"):
                (stage / folder).mkdir()
        records = []
        sites = []
        picked = None
        for w in blocks:
            if args.window and w.name != args.window:
                continue
            for tag in sorted(w.edits):
                if args.edit and w.key(tag) != args.edit:
                    continue
                r, nodes, ledger = a.compute(w, tag, opt)
                if args.pair:
                    picked = pair(ledger, args.pair)
                records.append(r)
                if stage:
                    sites.extend(dict(edit=r["edit"], **s) for s in nodes)
                    dump(stage, r, nodes, ledger, args.all_links)
        check(records, "Unknown edit or window")
        doc = document(records, opt, args.all_links)
        if stage:
            save(stage, doc, sites)
    display(doc, args.edit, picked, args.window)
    if args.out:
        print("Saved  " + str(args.out))
