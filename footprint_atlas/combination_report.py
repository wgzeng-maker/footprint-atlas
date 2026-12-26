"""Portable all-combination results. One undirected network per window."""

import base64
import gzip
from pathlib import Path
from xml.etree import ElementTree as ET

from . import combination_view as view, store, web
from .combination_summary import records


def compact(doc):
    """Keep every combination, plus the counts for selected warnings and double checks."""
    windows = []
    for w in doc["windows"]:
        cases = []
        for c in w["combinations"]:
            rules = []
            for row in c["rules"]:
                # A feasible pilot selects no event. Its arbitrary first
                # location is useful for the comparison if a double exists.
                if not row["event"] and "check" not in c:
                    rules.append(dict(status=row["status"], eligible=row["eligible"]))
                    continue
                s = {
                    k: v for k, v in row.items() if k not in ("family", "m", "searched")
                }
                if "p" in s:
                    s["adjusted"] = float(f"{min(1, doc['tests'] * s.pop('p')):.5g}")
                    s["positive"] = sum(n > 0 for n in s.pop("blocks"))
                rules.append(s)
            item = {
                k: v
                for k, v in c.items()
                if k not in ("check", "extra", "rules", "changes")
            }
            cases.append(dict(**item, rules=rules))
        group = {
            k: w[k]
            for k in ("window", "retained", "recorded", "singles", "motifs")
            if k in w
        }
        windows.append(dict(**group, combinations=cases))
    return dict(doc, windows=windows)


def payload(doc):
    content = store.encode(compact(doc)).encode("utf-8")
    return base64.b64encode(gzip.compress(content, mtime=0, compresslevel=9)).decode(
        "ascii"
    )


def html(doc):
    return web.render(payload(doc), "combinations")


def network(path, w, tests):
    # A node is a substitution. Every edge is an opportunity, including weak
    # and unresolved results. Keep one edge with separate family attributes.
    xml = ET.Element("graphml", xmlns="http://graphml.graphdrawing.org/xmlns")
    keys = dict(
        graph=dict(meaning="string", tests="long"),
        node=dict(label="string", position="long"),
        edge=dict(key="string", double="string", ctcf="boolean"),
    )
    for f in view.LABELS:
        for field, kind in (
            ("status", "string"),
            ("readouts", "string"),
            ("event", "string"),
            ("check_1", "long"),
            ("check_2", "long"),
            ("adjusted", "double"),
            ("unknown", "long"),
        ):
            keys["edge"][f + "_" + field] = kind
    for scope, items in keys.items():
        for name, kind in items.items():
            ET.SubElement(
                xml,
                "key",
                {"id": name, "for": scope, "attr.name": name, "attr.type": kind},
            )

    def prop(element, k, v):
        if v is not None:
            ET.SubElement(element, "data", key=k).text = (
                str(v).lower() if isinstance(v, bool) else str(v)
            )

    root = ET.SubElement(xml, "graph", id="atlas", edgedefault="undirected")
    prop(
        root,
        "meaning",
        "Two substitutions screened together. Edges are predictions. Status and coordinates are family specific. No physical interaction implied.",
    )
    prop(root, "tests", tests)
    ids = {}
    for i, (tag, p) in enumerate(sorted(w["singles"].items())):
        ids[tag] = f"v{i}"
        node = ET.SubElement(root, "node", id=ids[tag])
        prop(node, "label", tag)
        prop(node, "position", p)
    for i, c in enumerate(w["combinations"]):
        e = ET.SubElement(
            root, "edge", id=f"e{i}", source=ids[c["first"]], target=ids[c["second"]]
        )
        prop(e, "key", c["key"])
        prop(e, "double", c.get("double"))
        prop(e, "ctcf", c.get("motif"))
        for r in c["rules"]:
            f = r["family"] + "_"
            prop(e, f + "status", r["status"])
            if not r["event"]:
                continue
            prop(e, f + "readouts", " ".join(map(str, r["sites"])))
            prop(e, f + "event", view.label(r))
            prop(e, f + "check_1", r["change"][1])
            prop(e, f + "check_2", r["change"][2])
            prop(e, f + "adjusted", min(1, tests * r["p"]))
            if r["coverage"]:
                prop(e, f + "unknown", r["coverage"]["unknown"])
    ET.ElementTree(xml).write(Path(path), encoding="utf-8", xml_declaration=True)


def flat(doc):
    for w, c in records(doc):
        for r in c["rules"]:
            cov = r["coverage"] or {}
            change = r.get("change", [None] * 3)
            yield dict(
                window=w,
                combination=c["key"],
                first=c["first"],
                second=c["second"],
                double=c.get("double"),
                check="available" if "check" in c else c.get("unavailable", "absent"),
                same_ctcf=c.get("motif"),
                family=r["family"],
                status=r["status"],
                searched=r["searched"],
                eligible=r["eligible"],
                tied=r["tied"],
                readouts=" ".join(map(str, r["sites"])),
                span=" ".join(map(str, r["span"])),
                event=view.label(r),
                pilot=change[0],
                check_one=change[1],
                check_two=change[2],
                nonzero=r.get("m"),
                adjusted=min(1, doc["tests"] * r["p"]) if "p" in r else None,
                blocks=" ".join(map(str, r.get("blocks", []))),
                original=cov.get("n"),
                complete=cov.get("complete"),
                blank=cov.get("blank"),
                inside=cov.get("inside"),
                outside=cov.get("outside"),
                unknown=cov.get("unknown"),
                tables=store.encode(r["tables"]) if "tables" in r else "",
                double_tables=store.encode(r["double_tables"])
                if "double_tables" in r
                else "",
            )


def dump(base, doc):
    with store.text_output(base / view.FILE) as f:
        f.write(store.encode(doc) + "\n")
    (base / "index.html").write_text(html(doc), encoding="utf-8", newline="")
    with store.csv_table(base / "screen.csv.gz", list(next(flat(doc)))) as f:
        f.writerows(flat(doc))
    store.save_rows(
        base / "positions.csv",
        [dict(window=w["window"], **p) for w in doc["windows"] for p in w["positions"]],
    )
    graphs = base / "graphs"
    graphs.mkdir()
    for w in doc["windows"]:
        network(graphs / (w["window"] + ".graphml"), w, doc["tests"])
