"""Check the embedded viewer, pilot-selected rules, reserve estimates and network edges."""

import argparse
import base64
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from footprint_atlas import web, store, label_view as view, link_evidence as le  # noqa:E402

OUT = ROOT / "ordering"
NS = "{http://graphml.graphdrawing.org/xmlns}"


def require(x):
    if not x:
        raise ValueError("Mismatch in the protection report")


def load(path):
    page = path.read_text(encoding="utf-8")
    match = re.search(
        r'<script id="payload" type="application/octet-stream">([A-Za-z0-9+/=]+)</script>',
        page,
    )
    require(match and page == web.render(match[1], view="labels"))
    return json.loads(gzip.decompress(base64.b64decode(match[1], validate=True)))


def rows(name):
    p = OUT / "results" / name
    f = gzip.open if p.suffix == ".gz" else open
    with f(p, "rt", encoding="ascii", newline="") as stream:
        return list(csv.DictReader(stream))


def matches(x, y):
    require(isclose(float(x), float(y), rel_tol=2e-10, abs_tol=1e-10))


def graph(path, items, inventory):
    root = ET.parse(path).getroot()
    g = root.find(NS + "graph")

    def attributes(elem):
        return {v.get("key"): v.text for v in elem.findall(NS + "data")}

    nodes = {n.get("id"): attributes(n) for n in g.findall(NS + "node")}
    require(len(nodes) == len(g.findall(NS + "node")))
    available = {p["site"] for p in inventory["positions"] if p["why"] == "retained"}
    sites = sorted(available)
    by_id = {r["edit"]: r for r in items}
    require({k["edit"] for k in nodes.values() if k["kind"] == "edit"} == set(by_id))
    require(
        {
            int(k["position"])
            for k in nodes.values()
            if k["kind"] == "site" and k["usage"] == "retained"
        }
        == available
    )
    rules = {
        (r["edit"], a["direction"], a["family"]): a for r in items for a in r["rules"]
    }

    def name(node):
        return node["edit"], node["direction"], node["family"]

    selected = defaultdict(set)
    patterns = defaultdict(dict)
    checked = set()
    n = 0
    for edge in g.findall(NS + "edge"):
        u, v = nodes[edge.get("source")], nodes[edge.get("target")]
        a = attributes(edge)
        if a["role"] == "prediction":
            key = name(v)
            require(u["kind"] == "edit" and u["edit"] == key[0] and key not in checked)
            expected = rules[key]
            matches(a["change"], expected["later"] * (1 if key[1] == "more" else -1))
            require((v["passed"] == "true") == bool(expected["passed"]))
            checked.add(key)
        elif a["role"] == "uses":
            require(u["kind"] == "event" and v["kind"] == "site")
            selected[name(u)].add(int(v["position"]))
        else:
            require(a["role"] == "pair pattern" and v["kind"] == "state")
            patterns[name(u)][int(v["label"], 2)] = (
                int(a["ref_count"]),
                int(a["alt_count"]),
            )
        n += 1
    require(checked == rules.keys())
    for k, r in rules.items():
        masks = [int(m, 16) for m in r["masks"]]
        expect = (
            available
            if r["threshold"]
            else {
                p
                for i, p in enumerate(sites)
                if any(y >> (len(sites) - 1 - i) & 1 for y in masks)
            }
        )
        require(expect == selected[k])
        if r["pair"]:
            require(len(patterns[k]) == 4)
            for i, t in patterns[k].items():
                require(
                    t
                    == tuple(
                        sum(z[i] for z in r["pair"][f][1:]) for f in ("ref", "alt")
                    )
                )
        else:
            require(not patterns[k])
    return n


def audit(doc):
    require(
        doc["format"] == view.FORMAT
        and len(doc["edits"]) == doc["tests"] == 742
        and len(doc["inventory"]) == 110
    )
    data = {(r["edit"], r["family"], r["direction"]): r for r in rows("labels.csv.gz")}
    controls = {
        (r["edit"], r["direction"], r["source"]): r for r in rows("pair_effects.csv")
    }
    require(len(data) == 5936 and len(controls) == 1686)
    count = 0
    for case in doc["edits"]:
        require(len(case["rules"]) == 8)
        for r in case["rules"]:
            row = data.pop((case["edit"], r["family"], r["direction"]))
            masks = [int(j, 16) for j in r["masks"]]
            raw = (
                "t" + str(r["threshold"])
                if r["threshold"]
                else "c" + ".".join(map(str, masks))
            )
            require(
                sha256(raw.encode("ascii")).hexdigest() == row["fingerprint"]
                and int(row["positions"]) == case["positions"]
            )
            for key in (set(r) & set(row)) - {"family", "direction", "fingerprint"}:
                matches(row[key], r[key])
            if r["family"] != "pair":
                continue
            pair = r["pair"]
            for source in ("first", "reserve"):
                identifier = (case["edit"], r["direction"], source)
                if identifier not in controls:
                    require(source == "reserve" and not (pair and pair["reserve"]))
                    continue
                q = controls.pop(identifier)
                if not pair:
                    require(q["kind"] in ("site", "never"))
                    continue
                source_data = pair if source == "first" else pair["reserve"]
                require(
                    q["kind"] == pair["kind"]
                    and q["sites"] == "|".join(map(str, pair["sites"]))
                )
                for key, name in (("ref", "reference"), ("alt", "alternative")):
                    require(
                        [v for h in source_data[key][-2:] for v in h]
                        == list(map(int, q[name].split("|")))
                    )
                require(list(map(int, q["original"].split("|"))) == pair["recorded"])
                matches(source_data["adjusted"], min(1, 1484 * float(q["tail"])))
                if source == "reserve":
                    values = le.crossed(source_data["ref"], source_data["alt"])
                    require(source_data["family"] == 397028)
                    matches(source_data["all_pairs"], min(1, 794056 * values.tail()))
                count += 1
    require(not data and not controls and count == 1549)
    return count


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "report", nargs="?", type=Path, help="Optional full labels --archive export"
    )
    folder = p.parse_args().report
    doc = load(OUT / "explore.html")
    count = audit(doc)
    chosen = [r for r in doc["edits"] if r["edit"] == "R01-G922C"]
    sample = next(r for r in doc["inventory"] if r["window"] == "R01")
    n = graph(OUT / "R01-G922C.graphml", chosen, sample)
    print(
        f"{count} comparisons in the offline gallery and {n} edges in the example match."
    )
    if folder:
        store.verify(folder)
        check = load(folder / "index.html")
        require(check == doc)
        with gzip.open(folder / view.FILE, "rt", encoding="utf-8") as f:
            saved = json.load(f)
        require(
            json.loads(gzip.decompress(base64.b64decode(view.payload(saved)))) == doc
        )
        n = sum(
            graph(
                folder / "graphs" / (r["window"] + ".graphml"),
                [x for x in doc["edits"] if x["window"] == r["window"]],
                r,
            )
            for r in doc["inventory"]
        )
        print("Verified all", n, "edges on 110 regional graphs.")


if __name__ == "__main__":
    main()
