"""Save selected comparisons, a complete pair ledger and an offline explorer."""

from xml.etree import ElementTree as ET

from . import letters as v, store, web


def positions(doc):
    for r in doc["rows"]:
        a, b = r.get("contrast", ["", ""])
        left, right = r.get("lead", ["", ""])
        rl, rr = r.get("rank_lead") or ["", ""]
        item = dict(
            window=r["window"],
            site=r["site"],
            start=r["start"],
            stop=r["stop"],
            source=doc["source"],
            versions="|".join(r["versions"]),
            depths="|".join(map(str, r["depths"])),
            grid_changed=int(r["changed"]),
            sites=len(r["sites"]),
            excluded=len(r["excluded"]),
            pairs=r["pairs"],
            status=r["status"],
            first=a,
            other=b,
            left=left,
            right=right,
            rank_left=rl,
            rank_right=rr,
        )
        for name, stats in r.get("rank", {}).items():
            item.update({name + "_" + k: n for k, n in stats.items()})
        if "reserve" in r:
            item.update(
                extra_first=r["reserve"]["available"][1],
                extra_other=r["reserve"]["available"][2],
                matched=r["reserve"]["n"],
            )
        yield item


def sites(doc):
    for r in doc["rows"]:

        def record(p, status, present):
            return dict(
                window=r["window"],
                site=r["site"],
                position=p,
                reason=status,
                versions="|".join(r["versions"]),
                present="p" + present,
            )

        for p in r["sites"]:
            yield record(p, "shared", "1" * len(r["versions"]))
        for x in r["excluded"]:
            yield record(*x)


def ledgers(doc, r):
    if not r.get("blocks"):
        return
    ix = v.locate(r, r["lead"])
    for name in doc["batches"]:
        for t, f in zip(r["versions"], r["blocks"][name], strict=True):
            yield name, t, v.table(f, *ix)
    more = r.get("reserve")
    if more and more["n"]:
        for k, hs in enumerate(more["halves"], 1):
            for t, h in zip(more["versions"], hs, strict=True):
                yield f"extra{k}", t, (*h, 0, 0, 0, 0, 0)
    ref = doc["reference"].get(r["window"])
    if ref:
        yield (
            "measured_original",
            "WT",
            v.table(ref["frame"], *(ref["sites"].index(x) for x in r["lead"])),
        )


def calls(doc):
    for r in doc["rows"]:
        for batch, t, cells in ledgers(doc, r):
            lo, hi = v.agreement(cells)
            yield dict(
                window=r["window"],
                site=r["site"],
                version=t,
                left=r["lead"][0],
                right=r["lead"][1],
                source="measured" if batch == "measured_original" else doc["source"],
                batch=batch,
                n=sum(cells),
                **dict(zip(("n" + k for k in v.KEYS), cells, strict=True)),
                agree_min=int(lo * sum(cells)),
                agree_max=int(hi * sum(cells)),
            )


def graph(doc):
    """A base connects to alternatives. Pattern nodes are shared only at the same pair."""
    tree = ET.Element("graphml", xmlns="http://graphml.graphdrawing.org/xmlns")
    for scope, keys in [
        ("node", ("kind", "name", "window", "status")),
        ("edge", ("batch", "source_kind", "count", "total")),
    ]:
        for key in keys:
            ET.SubElement(
                tree,
                "key",
                {
                    "id": key,
                    "for": scope,
                    "attr.name": key,
                    "attr.type": "long" if key in ("count", "total") else "string",
                },
            )
    g = ET.SubElement(tree, "graph", id="letters", edgedefault="undirected")
    ids = {}

    def node(kind, name, window, status=""):
        key = (kind, name, window, status)
        if key not in ids:
            ids[key] = "n" + str(len(ids))
            z = ET.SubElement(g, "node", id=ids[key])
            for attr, val in zip(
                ("kind", "name", "window", "status"), key, strict=True
            ):
                ET.SubElement(z, "data", key=attr).text = val
        return ids[key]

    for r in doc["rows"]:
        w, p = r["window"], r["site"]
        base = node("base", str(p), w, r["status"])
        versions = {}
        for t in r["versions"]:
            versions[t] = node("version", f"{p} / {t}", w)
            ET.SubElement(g, "edge", source=base, target=versions[t])
        for batch, t, h in ledgers(doc, r):
            for k, c in zip(v.KEYS, h, strict=True):
                if not c:
                    continue
                dest = node("outcome", f"{r['lead'][0]} / {r['lead'][1]} / {k}", w)
                e = ET.SubElement(g, "edge", source=versions[t], target=dest)
                for attr, val in dict(
                    batch=batch,
                    source_kind="measured"
                    if batch == "measured_original"
                    else doc["source"],
                    count=c,
                    total=sum(h),
                ).items():
                    ET.SubElement(e, "data", key=attr).text = str(val)
    ET.indent(tree)
    return ET.tostring(tree, encoding="unicode", xml_declaration=True) + "\n"


def dump(stage, doc):
    raw = store.encode(doc)
    with store.text_output(stage / "letters.json.gz") as stream:
        stream.write(raw + "\n")
    with store.text_output(stage / "explore.html") as stream:
        stream.write(web.render(raw, "letters"))
    store.save_rows(stage / "positions.csv", list(positions(doc)))
    with store.csv_table(
        stage / "sites.csv.gz",
        ["window", "site", "position", "reason", "versions", "present"],
    ) as f:
        f.writerows(sites(doc))
    keys = [
        "window",
        "site",
        "version",
        "left",
        "right",
        "source",
        "batch",
        "n",
        *("n" + k for k in v.KEYS),
        "agree_min",
        "agree_max",
    ]
    with store.csv_table(stage / "calls.csv", keys) as f:
        f.writerows(calls(doc))
    with store.text_output(stage / "outcomes.graphml") as stream:
        stream.write(graph(doc))
