"""Reconcile the application, public study files, condensed viewer and networks."""

import argparse
import base64
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from combinations import tables  # noqa: E402
from footprint_atlas import (  # noqa: E402
    store,
    web,
    combination_view as view,
    combination_report as rep,
)
from footprint_atlas.combination_summary import records, inventory  # noqa: E402

NS = "{http://graphml.graphdrawing.org/xmlns}"


def require(v):
    if not v:
        raise ValueError("Combination export and study results differ")


def graph(path, w):
    root = ET.parse(path).getroot()
    declarations = {n.get("id") for n in root.findall(NS + "key")}

    def attrs(e):
        result = {n.get("key"): n.text for n in e.findall(NS + "data")}
        require(result.keys() <= declarations)
        return result

    g = root.find(NS + "graph")
    ids = {node.get("id"): attrs(node)["label"] for node in g.findall(NS + "node")}
    require(len(ids) == len(w["singles"]) and set(ids.values()) == set(w["singles"]))
    found = {}
    for edge in g.findall(NS + "edge"):
        a, b = ids[edge.get("source")], ids[edge.get("target")]
        require(a < b and (a, b) not in found)
        found[a, b] = attrs(edge)
    require(len(found) == len(w["combinations"]))
    for c in w["combinations"]:
        z = found[c["first"], c["second"]]
        require(z["key"] == c["key"] and z.get("double") == c.get("double"))
        for r in c["rules"]:
            key = r["family"] + "_"
            require(z[key + "status"] == r["status"])
            if r["event"]:
                require(list(map(int, z[key + "readouts"].split())) == r["sites"])
                require(z[key + "event"] == view.label(r))
                require(int(z[key + "unknown"]) == r["coverage"]["unknown"])
                require(
                    [int(z[key + s]) for s in ("check_1", "check_2")] == r["change"][1:]
                )


def viewer(path, expected):
    html = path.read_text(encoding="utf-8")
    s = re.search(
        r'<script type="application/octet-stream" id="saved">([a-zA-Z0-9+/=]+)</script>',
        html,
    )
    require(s is not None)
    z = json.loads(gzip.decompress(base64.b64decode(s[1], validate=True)))
    require(z == rep.compact(expected))
    require(html == web.render(s[1], "combinations"))
    require(len(z["windows"]) == 110)
    linked = 0
    for (w, c), (ww, look) in zip(records(expected), records(z), strict=True):
        require((w, c["key"]) == (ww, look["key"]))
        for r, simple in zip(c["rules"], look["rules"], strict=True):
            require(r["status"] == simple["status"])
            if r["event"]:
                linked += 1
                for k in ("tables", "event", "coverage", "sites", "tied", "change"):
                    require(r[k] == simple[k])
                require(simple["positive"] == sum(v > 0 for v in r["blocks"]))
                require(abs(min(1, r["p"] * 48725) - simple["adjusted"]) <= 5e-6)
            if "double_tables" in r:
                require(r["double_tables"] == simple["double_tables"])
    require(linked == 14669)


def directory(base, doc):
    store.verify(base)
    with gzip.open(base / view.FILE, "rt", encoding="utf-8") as raw:
        tables.compare(doc, json.load(raw))
    viewer(base / "index.html", doc)
    for w in doc["windows"]:
        graph(base / "graphs" / (w["window"] + ".graphml"), w)
    positions = (
        dict(window=w["window"], **p) for w in doc["windows"] for p in w["positions"]
    )
    with (base / "positions.csv").open(encoding="utf-8", newline="") as f:
        for found, expected in zip(csv.DictReader(f), positions, strict=True):
            require(
                found
                == {k: str(v) if v is not None else "" for k, v in expected.items()}
            )
    with gzip.open(base / "screen.csv.gz", "rt", encoding="utf-8", newline="") as f:
        for found, expected in zip(csv.DictReader(f), rep.flat(doc), strict=True):
            require(
                found
                == {k: str(v) if v is not None else "" for k, v in expected.items()}
            )
    print("All 110 graphs, positions, screen entries and the full summary agree.")


def check():
    d = tables.read()
    require(d["tests"] == 48725 and len(d["windows"]) == 110)
    p = [c for _, c in records(d) if "check" in c]
    require(len(p) == 48 and sum(c["check"]["pair_count"] for c in p) == 151145)
    require(sum("extra" in c for c in p) == 1)
    require(
        Counter(c["motif"] for w, c in records(d))
        == Counter({True: 263, False: 9470, None: 12})
    )
    require(inventory(d)["triangle"]["searched"] == 939608589)
    require(inventory(d)["pair"]["searched"] == 30138872)
    repeated = [
        (w, c)
        for w, c in records(d)
        if c["rules"][1]["status"] in ("passed", "repeated")
    ]
    require(len(repeated) == 39 and all(c["motif"] for w, c in repeated))
    flags = [c for w, c in repeated if c["rules"][1]["status"] == "passed"]
    require(
        len(flags) == 5
        and all("check" in c and min(c["rules"][0]["change"]) >= 4 for c in flags)
    )
    require(all(min(c["rules"][1]["blocks"]) > 0 for c in flags))
    e = next(c for c in flags if c["key"].startswith("W04-"))
    require(
        view.pooled(e["rules"][1])
        == [[84, 21, 10, 13], [0, 54, 12, 62], [1, 55, 13, 59]]
    )
    require(list(map(sum, zip(*e["rules"][1]["double_tables"]))) == [0, 54, 14, 60])
    viewer(tables.HERE / "explore.html", d)
    graph(
        tables.HERE / "W04.graphml",
        next(w for w in d["windows"] if w["window"] == "W04"),
    )
    print(
        "All 48,725 decisions and 48 saved double checks reconcile with the offline viewer."
    )
    return d


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, nargs="?")
    arg = p.parse_args()
    doc = check()
    if arg.directory:
        directory(arg.directory, doc)
